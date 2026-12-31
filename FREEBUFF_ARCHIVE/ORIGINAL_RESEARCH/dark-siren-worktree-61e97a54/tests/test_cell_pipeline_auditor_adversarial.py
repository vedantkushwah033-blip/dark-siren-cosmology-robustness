"""P2: the aggregate auditor against an adversary who can edit every file in the run directory.

The adversary here is strong: it rewrites the plan *and* the ledger together, refreshes the plan hash, the
provenance, the aggregate manifest and the input manifests, and replaces whole runs. The auditor must reject each
attack because it reconstructs the design from the frozen trust anchor (an external hash or file) and from the
design itself, never because a hash happened to be left stale. Every assertion names the gate that fired.
"""
from __future__ import annotations

import json
import os
import shutil
import signal
import subprocess
import time
from collections import Counter
from pathlib import Path

import pytest

import cell_pipeline_helpers as h
from dark_siren_robustness import cell_execution as ce

ARMS = h.ARMS
A, B, E = ARMS[0], ARMS[1], ARMS[4]
VICTIM = h.cell_id(1, 1.0, 60, ARMS[3])          # arm D, replicate 1
ALL_MINI = [h.cell_id(r, 1.0, 60, a) for r in (0, 1) for a in ARMS]
ANCHORED_FRAGMENT = "checkpoint plan does not match the externally supplied plan hash"


def anchor_args(run: Path) -> list:
    """The trust anchor as an operator would have recorded it OUTSIDE the run, before any attack."""
    plan = h.checkpoint(run)["plan_sha256"]
    design = json.loads((run / "run_provenance.json").read_text())["design_sha256"]
    return ["--expected-plan-sha256", plan, "--expected-design-sha256", design, "--require-external-anchor"]


@pytest.fixture(scope="module")
def anchor(mini_run):
    return anchor_args(mini_run)


def rejected(proc, fragment: str):
    assert proc.returncode != 0, "the attack was NOT detected"
    assert fragment in proc.stderr, f"rejected, but not by the intended gate:\n{proc.stderr[-900:]}"


def coordinated_rewrite(out: Path, mutate) -> None:
    """Edit plan + ledger together, then refresh every hash an insider can refresh."""
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", mutate)
    h.refresh_checkpoint_plan_hash(out)
    plan_sha = h.checkpoint(out)["plan_sha256"]
    h.rewrite_json(out / "run_provenance.json", lambda p: p.__setitem__("plan_sha256", plan_sha))
    h.refresh_aggregate_manifest(out)


def edit_rows(checkpoint: dict, predicate, **changes) -> None:
    for key in ("planned_cells", "cell_ledger"):
        for row in checkpoint[key]:
            if predicate(row):
                row.update(changes)


def refresh_inputs_manifest(directory: Path) -> str:
    manifest = json.loads((directory / "inputs_manifest.json").read_text())
    hashes = {}
    for relative in manifest["files"]:
        path = directory / relative
        manifest["files"][relative] = {"bytes": path.stat().st_size, "sha256": h.sha256_bytes(path.read_bytes())}
        hashes[relative] = manifest["files"][relative]["sha256"]
    manifest["inputs_sha256"] = ce._inputs_digest(hashes)
    (directory / "inputs_manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    return manifest["inputs_sha256"]


# --------------------------------------------------------------------------------------------------
# The plan and ledger identities (all hashes refreshed by the adversary)
# --------------------------------------------------------------------------------------------------
def _drop_last(cp):
    cp["planned_cells"].pop(); cp["cell_ledger"].pop()


def _duplicate_first(cp):
    cp["planned_cells"].append(dict(cp["planned_cells"][0])); cp["cell_ledger"].append(dict(cp["cell_ledger"][0]))


MUTATIONS = {
    "missing_planned_key": (_drop_last, "missing, extra or duplicate cells relative to the frozen design"),
    "duplicate_planned_key": (_duplicate_first, "missing, extra or duplicate cells relative to the frozen design"),
    "altered_replicate_identity": (
        lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, replicate=0),
        "differs from the plan reconstructed from the frozen design"),
    "altered_arm_identity": (
        lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, arm=B),
        "differs from the plan reconstructed from the frozen design"),
    "altered_policy_nev_protocol": (
        lambda cp: edit_rows(cp, lambda r: True, non_evaluable_protocol_json=json.dumps(
            {"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"}, sort_keys=True, separators=(",", ":"))),
        "differs from the plan reconstructed from the frozen design"),
    "altered_policy_inclusion_degree": (
        lambda cp: edit_rows(cp, lambda r: True, inclusion_model_degree=2),
        "differs from the plan reconstructed from the frozen design"),
    "altered_policy_bandwidth": (
        lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, scott_multiplier=0.5),
        "differs from the plan reconstructed from the frozen design"),
    "altered_policy_h0_prior": (
        lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, h0_prior_max=100.0),
        "differs from the plan reconstructed from the frozen design"),
    "altered_seed": (
        lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, validation_seed=7),
        "differs from the plan reconstructed from the frozen design"),
}


@pytest.mark.parametrize("name", sorted(MUTATIONS))
def test_a_coordinated_plan_rewrite_is_caught_by_reconstructing_the_design_without_any_anchor(name, mini_run, tmp_path):
    mutate, fragment = MUTATIONS[name]
    out = h.copy_run(mini_run, tmp_path / name)
    coordinated_rewrite(out, mutate)
    # Every hash is consistent again: the checkpoint's own plan is not what is being trusted.
    rejected(h.run_audit(out), fragment)


@pytest.mark.parametrize("name", sorted(MUTATIONS))
def test_a_coordinated_plan_rewrite_is_caught_by_the_external_anchor(name, mini_run, anchor, tmp_path):
    out = h.copy_run(mini_run, tmp_path / name)
    coordinated_rewrite(out, MUTATIONS[name][0])
    rejected(h.run_audit(out, *anchor), ANCHORED_FRAGMENT)


def test_the_pristine_run_passes_the_same_anchored_audit(mini_run, anchor):
    report = h.audit_json(h.run_audit(mini_run, *anchor))
    assert report["status"] == "PASS" and report["confirmatory_audit_conditions_met"] is True


def test_an_unrefreshed_plan_edit_breaks_the_plan_hash(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "stale_hash")
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, arm=B))
    rejected(h.run_audit(out), "immutable cell lifecycle plan hash mismatch")


# --------------------------------------------------------------------------------------------------
# Whole-run substitution and rewritten designs: only an external anchor can know the difference
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def other_seed_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("other_seed") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, master_seed=424242)
    assert proc.returncode == 0, proc.stderr[-2000:]
    return out


def test_a_whole_different_but_internally_valid_run_passes_unanchored_and_fails_against_the_anchor(
        other_seed_run, anchor):
    unanchored = h.audit_json(h.run_audit(other_seed_run))
    assert unanchored["status"] == "PASS", "it is a genuine run, internally consistent"
    assert unanchored["confirmatory_audit_conditions_met"] is False
    assert any("no external trust anchor" in w for w in unanchored["warnings"])
    rejected(h.run_audit(other_seed_run, *anchor), "frozen design does not match the externally supplied design hash")
    plan_only = ["--expected-plan-sha256", h.checkpoint(other_seed_run)["plan_sha256"][::-1]]
    rejected(h.run_audit(other_seed_run, *plan_only), "checkpoint plan does not match the externally supplied plan hash")


def test_swapping_a_cell_bundle_from_another_run_is_rejected(mini_run, other_seed_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "swapped")
    donor = other_seed_run / "cells" / VICTIM
    shutil.rmtree(out / "cells" / VICTIM)
    shutil.copytree(donor, out / "cells" / VICTIM)
    h.refresh_aggregate_manifest(out)
    # The donor's artifacts belong to another plan row: the independent re-audit rejects the swapped cell.
    rejected(h.run_audit(out), f"{VICTIM}: independent re-audit rejected the committed cell: plan row hash mismatch")


def test_a_self_consistent_rewrite_of_the_design_is_caught_only_because_of_the_anchor(mini_run, anchor, tmp_path):
    """The adversary relabels the frozen design (more h0 grid points) and rewrites plan, ledger, config and
    provenance consistently. Without an anchor the lifecycle layer cannot tell; the cell re-audit and the
    external design hash both can."""
    out = h.copy_run(mini_run, tmp_path / "design_rewrite")

    def design(value):
        value["design"]["h0_points"] = 81
        value["design_sha256"] = h.canonical_sha(value["design"])
    h.rewrite_json(out / "run_provenance.json", design)
    h.rewrite_json(out / "config.json", lambda c: c.__setitem__("h0_points", 81))
    coordinated_rewrite(out, lambda cp: edit_rows(cp, lambda r: True, h0_points=81))
    rejected(h.run_audit(out, *anchor), "frozen design does not match the externally supplied design hash")
    unanchored = h.run_audit(out)
    assert unanchored.returncode != 0, "the per-cell independent re-audit still rejects the relabelled cells"


# --------------------------------------------------------------------------------------------------
# Undeclared NON_EVALUABLE classification
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("reason", ["SUPPORT_BOUNDARY_MODE", "PREDECLARED_WEIGHT_INSTABILITY", "NONFINITE_LIKELIHOOD"])
def test_an_undeclared_non_evaluable_classification_is_rejected(reason, mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / reason)

    def reclassify(cp):
        row = next(r for r in cp["cell_ledger"] if r["cell_id"] == VICTIM)
        row.update(status="NON_EVALUABLE", reason_code=reason)
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", reclassify)
    h.refresh_aggregate_manifest(out)
    rejected(h.run_audit(out), "NON_EVALUABLE reasons must be declared in the frozen run configuration")


def test_declaring_the_rule_after_the_fact_does_not_launder_a_reclassification(mini_run, anchor, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "late_declaration")
    protocol = json.dumps({"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"},
                          sort_keys=True, separators=(",", ":"))

    def design(value):
        value["design"]["non_evaluable_protocol"] = {"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"}
        value["design_sha256"] = h.canonical_sha(value["design"])
    h.rewrite_json(out / "run_provenance.json", design)
    h.rewrite_json(out / "config.json", lambda c: c.__setitem__(
        "non_evaluable_protocol", {"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"}))

    def reclassify(cp):
        edit_rows(cp, lambda r: True, non_evaluable_protocol_json=protocol)
        row = next(r for r in cp["cell_ledger"] if r["cell_id"] == VICTIM)
        row.update(status="NON_EVALUABLE", reason_code="SUPPORT_BOUNDARY_MODE")
    coordinated_rewrite(out, reclassify)
    rejected(h.run_audit(out, *anchor), "frozen design does not match the externally supplied design hash")
    unanchored = h.run_audit(out)
    assert unanchored.returncode != 0, "the cell artifact still says SUCCESS and its independent re-audit disagrees"


# --------------------------------------------------------------------------------------------------
# Forged outcomes and refreshed hashes on the scientific artifacts and the shared inputs
# --------------------------------------------------------------------------------------------------
def test_a_forged_result_with_every_hash_refreshed_fails_the_independent_reconstruction(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "forged_result")
    path = out / "cells" / VICTIM / "cell_result.json"
    h.rewrite_json(path, lambda r: r["summary"].update(posterior_median=r["summary"]["posterior_median"] + 0.7))
    new_sha = h.sha256_bytes(path.read_bytes())
    h.rewrite_json(out / "cells" / VICTIM / "audit_report.json", lambda r: r.update(cell_result_sha256=new_sha))
    h.refresh_aggregate_manifest(out)
    # The stored report was re-bound to the forged result, so only the independent reconstruction can catch it.
    rejected(h.run_audit(out), f"{VICTIM}: independent re-audit rejected the committed cell: "
                               "posterior summary posterior_median mismatch")


def test_forged_inputs_with_refreshed_manifests_are_caught_by_regeneration_from_the_seeds(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "forged_inputs")
    block = out / "inputs" / "rep001_gp1"
    target = block / "truth" / "parent_truth.csv"
    lines = target.read_text().splitlines()
    target.write_text("\n".join(lines[:-1]) + "\n")  # silently drop one parent object
    new_digest = refresh_inputs_manifest(block)
    coordinated_rewrite(out, lambda cp: edit_rows(
        cp, lambda r: r["replicate"] == 1, shared_inputs_sha256=new_digest))
    proc = h.run_audit(out)
    assert proc.returncode != 0, "forged shared inputs were accepted"
    assert "regenerate" in proc.stderr or "reconstruct" in proc.stderr or "parent" in proc.stderr, proc.stderr[-700:]
    skipped = h.run_audit(out, "--skip-input-regeneration")
    assert skipped.returncode != 0, "the independent data-generating-process reconstruction must catch it as well"


# --------------------------------------------------------------------------------------------------
# Symlinks and path traversal
# --------------------------------------------------------------------------------------------------
def _symlink(link: Path, target: Path) -> None:
    link.parent.mkdir(parents=True, exist_ok=True)
    os.symlink(target, link)


@pytest.mark.parametrize("what", ["cell_directory", "input_directory", "attempt_log", "checkpoint", "bundle_file",
                                  "aggregate_csv"])
def test_a_symlink_anywhere_inside_the_run_is_rejected(what, mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / what)
    outside = tmp_path / f"outside_{what}"
    if what == "cell_directory":
        shutil.copytree(out / "cells" / VICTIM, outside)
        shutil.rmtree(out / "cells" / VICTIM)
    elif what == "input_directory":
        shutil.copytree(out / "inputs" / "rep001_gp1", outside)
        shutil.rmtree(out / "inputs" / "rep001_gp1")
    else:
        relative = {"attempt_log": "attempt_log.jsonl", "checkpoint": "cell_lifecycle_checkpoint.json",
                    "bundle_file": f"cells/{VICTIM}/log_likelihood.npz", "aggregate_csv": "paired_contrasts.csv"}[what]
        shutil.copy2(out / relative, outside)
        (out / relative).unlink()
    link = {"cell_directory": out / "cells" / VICTIM, "input_directory": out / "inputs" / "rep001_gp1",
            "attempt_log": out / "attempt_log.jsonl", "checkpoint": out / "cell_lifecycle_checkpoint.json",
            "bundle_file": out / "cells" / VICTIM / "log_likelihood.npz",
            "aggregate_csv": out / "paired_contrasts.csv"}[what]
    _symlink(link, outside)
    h.refresh_aggregate_manifest(out)  # the manifest happily hashes what the link points at
    rejected(h.run_audit(out), "symbolic link")


def test_a_manifest_that_lists_a_path_outside_the_run_is_rejected(mini_run, tmp_path):
    outside = tmp_path / "outside.txt"
    outside.write_text("not part of the run\n")
    for index, hostile in enumerate(("../outside.txt", str(outside), "cells/../../outside.txt")):
        out = h.copy_run(mini_run, tmp_path / f"manifest_{index}")
        manifest = json.loads((out / "manifest.json").read_text())
        manifest["files"][hostile] = {"bytes": outside.stat().st_size, "sha256": h.sha256_bytes(outside.read_bytes())}
        manifest["file_count"] += 1
        (out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
        rejected(h.run_audit(out), "outside the run directory")


def test_an_audit_report_path_that_escapes_the_cell_is_rejected(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "report_path")

    def redirect(cp):  # the ledger only: the plan has no such field, so the plan hash stays valid
        next(r for r in cp["cell_ledger"] if r["cell_id"] == VICTIM)["audit_report_path"] = "../../outside/report.json"
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", redirect)
    h.refresh_aggregate_manifest(out)
    rejected(h.run_audit(out), "audit_report_path does not point at the cell's own report")


def test_a_path_traversing_cell_identity_cannot_reach_outside_the_run(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "cell_id")
    hostile = "../../escaped_cell"
    coordinated_rewrite(out, lambda cp: edit_rows(cp, lambda r: r["cell_id"] == VICTIM, cell_id=hostile))
    rejected(h.run_audit(out), "differs from the plan reconstructed from the frozen design")
    assert not (tmp_path.parent / "escaped_cell").exists()


# --------------------------------------------------------------------------------------------------
# The external anchor file
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def anchored_run(tmp_path_factory):
    base = tmp_path_factory.mktemp("anchored")
    out, anchor_file = base / "run", base / "anchor.json"
    proc = h.run_runner(out, h.DESIGN_MINI, extra=["--anchor-file", str(anchor_file)])
    assert proc.returncode == 0, proc.stderr[-2000:]
    return out, anchor_file


def test_the_runner_records_the_anchor_outside_the_run_and_the_auditor_accepts_it(anchored_run):
    out, anchor_file = anchored_run
    record = json.loads(anchor_file.read_text())
    assert record["plan_sha256"] == h.checkpoint(out)["plan_sha256"] and anchor_file.parent != out
    report = h.audit_json(h.run_audit(out, "--anchor-file", str(anchor_file), "--require-external-anchor"))
    assert report["status"] == "PASS" and report["confirmatory_audit_conditions_met"] is True


def test_a_missing_external_anchor_is_a_hard_failure_when_one_is_required(mini_run, tmp_path):
    rejected(h.run_audit(mini_run, "--require-external-anchor"), "an external trust anchor")
    rejected(h.run_audit(mini_run, "--anchor-file", str(tmp_path / "nope.json"), "--require-external-anchor"),
             "anchor file is missing")


@pytest.mark.parametrize("damage,fragment", [
    ("plan_hash", "externally supplied plan hash"),
    ("design_hash", "externally supplied design hash"),
    ("truncated_json", "anchor file is not valid"),
    ("missing_field", "anchor file lacks"),
    ("bad_hash_format", "anchor file lacks"),
])
def test_a_modified_or_malformed_anchor_file_is_rejected(damage, fragment, anchored_run, tmp_path):
    out, anchor_file = anchored_run
    record = json.loads(anchor_file.read_text())
    bad = tmp_path / "anchor.json"
    if damage == "plan_hash":
        record["plan_sha256"] = "0" * 64
    elif damage == "design_hash":
        record["design_sha256"] = "f" * 64
    elif damage == "missing_field":
        del record["plan_sha256"]
    elif damage == "bad_hash_format":
        record["plan_sha256"] = "not-a-hash"
    text = json.dumps(record)
    bad.write_text(text[: len(text) // 2] if damage == "truncated_json" else text)
    rejected(h.run_audit(out, "--anchor-file", str(bad)), fragment)


def test_an_anchor_stored_inside_the_run_is_not_external(anchored_run, tmp_path):
    out, anchor_file = anchored_run
    inside = h.copy_run(out, tmp_path / "copy")
    shutil.copy2(anchor_file, inside / "anchor.json")
    rejected(h.run_audit(inside, "--anchor-file", str(inside / "anchor.json")), "lies inside the audited run")


def test_an_anchor_file_that_contradicts_explicit_hashes_is_rejected(anchored_run):
    out, anchor_file = anchored_run
    rejected(h.run_audit(out, "--anchor-file", str(anchor_file), "--expected-plan-sha256", "1" * 64),
             "contradicts")


def test_the_runner_refuses_to_resume_after_the_anchor_was_deleted_edited_or_moved_inside(anchored_run, tmp_path):
    out, anchor_file = anchored_run
    work = h.copy_run(out, tmp_path / "resume")
    lost = tmp_path / "lost_anchor.json"
    missing = h.run_runner(work, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(lost)])
    assert missing.returncode != 0 and "--anchor-file does not exist" in missing.stderr
    edited = tmp_path / "edited_anchor.json"
    record = json.loads(anchor_file.read_text()); record["plan_sha256"] = "9" * 64
    edited.write_text(json.dumps(record))
    wrong = h.run_runner(work, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(edited)])
    assert wrong.returncode != 0 and "no longer matches the external anchor" in wrong.stderr
    inside = h.run_runner(work, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(work / "anchor.json")])
    assert inside.returncode != 0 and "outside the run directory" in inside.stderr
    again = h.run_runner(tmp_path / "second_fresh", h.DESIGN_MINI, extra=["--anchor-file", str(anchor_file)])
    assert again.returncode != 0 and not (tmp_path / "second_fresh" / "cells").exists(), \
        "a fresh run must never overwrite an existing anchor"
    assert json.loads(anchor_file.read_text())["plan_sha256"] == h.checkpoint(out)["plan_sha256"]


# --------------------------------------------------------------------------------------------------
# Incomplete snapshots must never pass for complete runs
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def interrupted_run(tmp_path_factory):
    """A genuine interruption (SIGINT mid-run) with no fault injection anywhere, so it can be anchored."""
    out = tmp_path_factory.mktemp("interrupted") / "run"
    proc = subprocess.Popen(h.runner_args(out, h.DESIGN_MINI, workers=1), stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, env=h.make_env(), preexec_fn=h.default_signals)
    deadline = time.time() + 300

    def committed():
        try:
            return sum(e["event"] == "committed" for e in h.attempt_events(out))
        except ValueError:  # torn tail while the writer is appending
            return 0
    while committed() < 3 and proc.poll() is None and time.time() < deadline:
        time.sleep(0.1)
    proc.send_signal(signal.SIGINT)
    proc.communicate(timeout=180)
    counts = Counter(h.statuses(out).values())
    assert counts["SUCCESS"] >= 3 and counts["NOT_RUN"] > 0, f"the run was not interrupted mid-way: {dict(counts)}"
    return out


@pytest.mark.parametrize("anchored", [False, True])
def test_an_incomplete_snapshot_is_reported_incomplete_in_every_field(anchored, interrupted_run, anchor):
    report = h.audit_json(h.run_audit(interrupted_run, "--mode", "snapshot", *(anchor if anchored else [])))
    assert report["status"] == "PASS", "an honest snapshot of an interrupted run is acceptable as a snapshot"
    assert report["lifecycle_complete"] is False and report["scientifically_complete"] is False
    assert report["confirmatory_audit_conditions_met"] is False
    assert report["status_counts"].get("NOT_RUN", 0) > 0
    assert not (interrupted_run / "manifest.json").exists(), "an interrupted run has no completion manifest"
    assert not report["exports_verified"]


def test_the_final_audit_rejects_an_incomplete_run_at_every_gate(interrupted_run, mini_run, tmp_path):
    rejected(h.run_audit(interrupted_run, "--mode", "final"), "lacks config.json")
    out = h.copy_run(interrupted_run, tmp_path / "with_config")
    shutil.copy2(mini_run / "config.json", out / "config.json")  # defeat the config gate on purpose
    rejected(h.run_audit(out, "--mode", "final"), "never terminally accounted")


def test_a_forged_manifest_cannot_present_an_interrupted_run_as_complete(interrupted_run, mini_run, tmp_path):
    out = h.copy_run(interrupted_run, tmp_path / "forged_complete")
    shutil.copy2(mini_run / "config.json", out / "config.json")
    shutil.copy2(mini_run / "manifest.json", out / "manifest.json")
    h.refresh_aggregate_manifest(out)  # every hash and the file count are made to agree with the directory
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["status"] == "PASS" and manifest["lifecycle_complete"] is True, "the forgery claims completeness"
    rejected(h.run_audit(out, "--mode", "snapshot"), "aggregate manifest lifecycle status mismatch")
    assert h.run_audit(out, "--mode", "final").returncode != 0
