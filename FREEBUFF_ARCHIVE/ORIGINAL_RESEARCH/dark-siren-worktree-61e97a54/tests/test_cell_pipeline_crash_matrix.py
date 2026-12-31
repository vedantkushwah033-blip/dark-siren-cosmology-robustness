"""P1: crash-recovery matrix. Every scenario drives real subprocesses and then proves three things:

* the interrupted run recovers to the *same bytes* as a never-interrupted run,
* nothing that was already committed is rewritten (same inode, same mtime, same hash),
* damaged or forged state is refused or quarantined as evidence, never adopted and never silently deleted.

Synthetic runs only: nothing here is, or touches, the original experiment.
"""
from __future__ import annotations

import hashlib
import json
import os
import shutil
import signal
import subprocess
import sys
import time
from collections import Counter
from pathlib import Path

import pytest

import cell_pipeline_helpers as h

ARMS = h.ARMS
A, B, C, D, E = ARMS
ALL_MINI = [h.cell_id(r, 1.0, 60, a) for r in (0, 1) for a in ARMS]
FLAG = "--allow-fault-injection"


def snapshot_tree(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in sorted(Path(root).rglob("*"))
            if p.is_file() and not p.name.endswith(".lock")}


def file_identity(out, cell_ids):
    """(inode, mtime_ns, sha256) of every committed artifact file: proof that a file was not rewritten."""
    identity = {}
    for cid in cell_ids:
        for path in sorted((Path(out) / "cells" / cid).iterdir()):
            stat = path.stat()
            identity[f"{cid}/{path.name}"] = (stat.st_ino, stat.st_mtime_ns, hashlib.sha256(path.read_bytes()).hexdigest())
    return identity


def committed_cells(out):
    return sorted(c for c, s in h.statuses(out).items() if s in {"SUCCESS", "NON_EVALUABLE"})


def journal(out):
    try:
        return h.attempt_events(out)
    except ValueError:  # torn tail while a writer is appending
        return []


# --------------------------------------------------------------------------------------------------
# A genuinely interrupted run (SIGINT mid-run, no fault injection anywhere)
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def interrupted(tmp_path_factory):
    out = tmp_path_factory.mktemp("matrix_interrupted") / "run"
    proc = subprocess.Popen(h.runner_args(out, h.DESIGN_MINI, workers=1), stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, env=h.make_env(), preexec_fn=h.default_signals)
    deadline = time.time() + 300
    while time.time() < deadline and proc.poll() is None:
        if sum(e["event"] == "committed" for e in journal(out)) >= 3:
            break
        time.sleep(0.1)
    proc.send_signal(signal.SIGINT)
    proc.communicate(timeout=180)
    counts = Counter(h.statuses(out).values())
    assert counts["SUCCESS"] >= 3 and counts["NOT_RUN"] > 0, f"not interrupted mid-run: {dict(counts)}"
    return out


def unfinished(out):
    return sorted(c for c, s in h.statuses(out).items() if s == "NOT_RUN")


# --------------------------------------------------------------------------------------------------
# Worker termination at every computation stage, including after the artifacts were written
# --------------------------------------------------------------------------------------------------
STAGE_CELLS = {
    "start": (0, A), "after_inputs": (0, B), "after_weights": (0, C), "after_likelihood": (0, D),
    "after_posterior": (0, E), "after_write": (1, E),
}


def test_a_worker_sigkilled_at_every_stage_is_retried_with_no_loss_duplication_or_orphan(mini_run, tmp_path):
    out = tmp_path / "stage_kills"
    specs = [h.fault(stage, "kill", max_attempt=1, replicate=rep, gamma=1.0, validation_size=60, arm=arm)
             for stage, (rep, arm) in STAGE_CELLS.items()]
    proc = h.run_runner(out, h.DESIGN_MINI, faults=specs)
    assert proc.returncode == 0, proc.stderr[-2500:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    for stage, (rep, arm) in STAGE_CELLS.items():
        cid = h.cell_id(rep, 1.0, 60, arm)
        failures = h.events_for(out, cid, "attempt_failed")
        assert len(failures) == 1 and failures[0]["detail"]["retryable"] is True, stage
        assert "-9" in failures[0]["detail"]["detail"], f"{stage}: the worker did not die from SIGKILL"
        assert len(h.events_for(out, cid, "attempt_started")) == 2, stage
        assert len(h.events_for(out, cid, "committed")) == 1, f"{stage}: committed twice or never"
    others = [c for c in ALL_MINI if c not in {h.cell_id(r, 1.0, 60, a) for r, a in STAGE_CELLS.values()}]
    assert all(len(h.events_for(out, c, "committed")) == 1 for c in others)
    assert not any((out / ".staging").iterdir()), "killed attempts leave no staging debris after the run"
    assert not list(out.glob(".cell_lifecycle_checkpoint.json.*.tmp"))
    h.assert_cells_identical(out, mini_run, ALL_MINI, ignore_fault_flag=True)  # bit-identical to an unkilled run
    report = h.audit_json(h.run_audit(out, FLAG))
    assert report["status"] == "PASS" and report["scientifically_complete"] is True
    assert report["fault_injection"]["run_is_fault_injected"] is True


# --------------------------------------------------------------------------------------------------
# Orphans, partial renames and forged bundles next to an unfinished run
# --------------------------------------------------------------------------------------------------
def test_orphan_staging_and_temp_files_are_never_trusted_and_committed_cells_are_never_rewritten(
        interrupted, mini_run, tmp_path):
    out = h.copy_run(interrupted, tmp_path / "orphans")
    done, todo = committed_cells(out), unfinished(out)
    victim = todo[0]
    before = file_identity(out, done)
    quarantine_before = sorted(p.name for p in (out / "quarantine").glob("*")) if (out / "quarantine").exists() else []
    staging = out / ".staging"
    staging.mkdir(exist_ok=True)
    # (a) a complete-looking bundle of ANOTHER cell staged under the victim's name, (b) a half-written
    # bundle, (c) a stray file, (d) a stale checkpoint temp file from a killed writer.
    forged = staging / f"{victim}.a1.deadbeef0000"
    shutil.copytree(out / "cells" / done[0], forged)
    half = staging / f"{victim}.a2.cafe00000000"
    half.mkdir()
    (half / "cell_result.json").write_text('{"status": "SUCC')
    (staging / "stray.bin").write_bytes(b"\x00" * 64)
    (out / ".cell_lifecycle_checkpoint.json.424242.tmp").write_text("{ not json")
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert resumed.returncode == 0, resumed.stderr[-2500:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    assert before == file_identity(out, done), "a committed artifact was rewritten (inode/mtime/hash changed)"
    h.assert_cells_identical(out, mini_run, ALL_MINI)  # the victim was recomputed, not taken from staging
    assert not any(staging.iterdir()) and not list(out.glob(".cell_lifecycle_checkpoint.json.*.tmp"))
    recovered = [e for e in journal(out) if e["event"] == "run_recovered"][-1]["detail"]
    assert recovered["stale_temp_files"] == 1 and recovered["adopted"] == []
    assert sorted(p.name for p in (out / "quarantine").glob("*")) == quarantine_before
    assert h.audit_json(h.run_audit(out))["status"] == "PASS"


@pytest.mark.parametrize("damage", ["foreign_bundle", "missing_npz", "empty_directory", "truncated_npz"])
def test_a_forged_or_partial_bundle_in_cells_is_quarantined_as_evidence_and_the_cell_is_recomputed(
        damage, interrupted, mini_run, tmp_path):
    out = h.copy_run(interrupted, tmp_path / damage)
    done, todo = committed_cells(out), unfinished(out)
    victim = todo[0]
    before = file_identity(out, done)
    target = out / "cells" / victim
    if damage == "foreign_bundle":
        shutil.copytree(out / "cells" / done[0], target)
    elif damage == "missing_npz":
        shutil.copytree(mini_run / "cells" / victim, target)
        (target / "log_likelihood.npz").unlink()
    elif damage == "empty_directory":
        target.mkdir()
    else:
        shutil.copytree(mini_run / "cells" / victim, target)
        blob = (target / "log_likelihood.npz").read_bytes()
        (target / "log_likelihood.npz").write_bytes(blob[: len(blob) // 2])
    evidence = {p.name: p.read_bytes() for p in target.iterdir()}
    assert h.statuses(out)[victim] == "NOT_RUN"
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert resumed.returncode == 0, resumed.stderr[-2500:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    h.assert_cells_identical(out, mini_run, ALL_MINI)
    assert before == file_identity(out, done)
    kept = [p for p in (out / "quarantine").glob(f"{victim}.*")]
    assert len(kept) == 1, "the rejected bundle must be preserved, not deleted"
    assert {p.name: p.read_bytes() for p in kept[0].iterdir()} == evidence
    assert [e["cell_id"] for e in journal(out) if e["event"] == "quarantined"].count(victim) == 1
    assert h.audit_json(h.run_audit(out))["status"] == "PASS"


# --------------------------------------------------------------------------------------------------
# Locks
# --------------------------------------------------------------------------------------------------
def test_stale_lock_files_from_dead_processes_never_block_recovery(interrupted, mini_run, tmp_path):
    out = h.copy_run(interrupted, tmp_path / "stale_locks")
    (out / ".run.lock").write_text("pid 999999 (long dead)\n")
    (out / "cell_lifecycle_checkpoint.json.lock").write_text("pid 999998 (long dead)\n")
    old = time.time() - 30 * 86400
    for name in (".run.lock", "cell_lifecycle_checkpoint.json.lock"):
        os.utime(out / name, (old, old))
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert resumed.returncode == 0, resumed.stderr[-2500:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    h.assert_cells_identical(out, mini_run, ALL_MINI)


HOLDER = """
import fcntl, sys, time
stream = open(sys.argv[1], "a+b")
fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
print("locked", flush=True)
time.sleep(600)
"""


def test_a_live_lock_holder_makes_a_second_runner_refuse_without_modifying_anything(interrupted, mini_run, tmp_path):
    out = h.copy_run(interrupted, tmp_path / "live_lock")
    holder = subprocess.Popen([sys.executable, "-c", HOLDER, str(out / ".run.lock")], stdout=subprocess.PIPE, text=True)
    try:
        assert holder.stdout.readline().strip() == "locked"
        before, listing = snapshot_tree(out), sorted(str(p.relative_to(out)) for p in out.rglob("*"))
        refused = h.run_runner(out, h.DESIGN_MINI, resume=True)
        assert refused.returncode != 0 and "another runner owns" in refused.stderr, refused.stderr[-800:]
        replay = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--replay-failed"])
        assert replay.returncode != 0 and "another runner owns" in replay.stderr
        assert snapshot_tree(out) == before and sorted(str(p.relative_to(out)) for p in out.rglob("*")) == listing
    finally:
        holder.kill()
        holder.wait(timeout=30)
    ok = h.run_runner(out, h.DESIGN_MINI, resume=True)  # the lease died with its holder
    assert ok.returncode == 0, ok.stderr[-2000:]
    h.assert_cells_identical(out, mini_run, ALL_MINI)


# --------------------------------------------------------------------------------------------------
# Concurrent recovery
# --------------------------------------------------------------------------------------------------
def test_two_simultaneous_recoveries_never_double_execute_or_overwrite(interrupted, mini_run, tmp_path):
    out = h.copy_run(interrupted, tmp_path / "concurrent")
    done = committed_cells(out)
    before = file_identity(out, done)
    args = h.runner_args(out, h.DESIGN_MINI, resume=True)
    procs = [subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=h.make_env())
             for _ in range(2)]
    results = [(p.communicate(timeout=600), p.returncode) for p in procs]
    codes = sorted(code for _, code in results)
    assert codes[0] == 0, [r[0][1][-800:] for r in results]
    for (_, stderr), code in results:
        if code != 0:
            assert "another runner owns" in stderr, stderr[-800:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    assert before == file_identity(out, done), "a recovery race rewrote a committed artifact"
    h.assert_cells_identical(out, mini_run, ALL_MINI)
    assert all(len(h.events_for(out, c, "committed")) == 1 for c in ALL_MINI), "a cell was executed twice"
    report = h.audit_json(h.run_audit(out))
    assert report["status"] == "PASS" and report["scientifically_complete"] is True
    assert not any((out / ".staging").iterdir())


# --------------------------------------------------------------------------------------------------
# Repeated replay is idempotent and never touches a success, even if the fault is switched on again
# --------------------------------------------------------------------------------------------------
AUDITOR_DIED = [h.cell_id(0, 1.0, 60, B), h.cell_id(1, 1.0, 60, E)]


def test_repeated_replay_is_idempotent_and_a_re_enabled_fault_cannot_touch_a_recovered_success(mini_run, tmp_path):
    out = tmp_path / "replay_repeat"
    hook = {"DSR_TEST_AUDITOR_TRANSIENT_CELLS": ",".join(AUDITOR_DIED)}
    first = h.run_runner(out, h.DESIGN_MINI, extra=["--max-attempts", "2"], env_extra=hook)
    assert first.returncode == 0, first.stderr[-2000:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 8, "FAILED": 2}
    replay1 = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--replay-failed"])
    assert replay1.returncode == 0, replay1.stderr[-2000:]
    assert json.loads(replay1.stdout)["execution"]["replay"] == {"recovered": sorted(AUDITOR_DIED), "still_failed": []}
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    stable_ledger = {c: r for c, r in h.ledger(out).items()}
    identity = file_identity(out, ALL_MINI)
    quarantine = {p.name: {f.name: f.read_bytes() for f in p.iterdir()} for p in (out / "quarantine").iterdir()}
    started = {c: len(h.events_for(out, c, "attempt_started")) for c in ALL_MINI}
    recovered_events = {c: len(h.events_for(out, c, "recovered_after_failure")) for c in AUDITOR_DIED}
    assert set(recovered_events.values()) == {1}
    for _ in range(2):  # second replay with a clean environment, third with the hook switched back ON
        for extra_env in (None, hook):
            replay = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--replay-failed", "--max-attempts", "2"],
                                  env_extra=extra_env)
            assert replay.returncode == 0, replay.stderr[-2000:]
            assert json.loads(replay.stdout)["execution"]["replay"] == {"recovered": [], "still_failed": []}
            assert h.ledger(out) == stable_ledger, "a repeated replay changed the ledger"
            assert file_identity(out, ALL_MINI) == identity, "a repeated replay rewrote a committed artifact"
            assert {p.name: {f.name: f.read_bytes() for f in p.iterdir()}
                    for p in (out / "quarantine").iterdir()} == quarantine
            assert {c: len(h.events_for(out, c, "attempt_started")) for c in ALL_MINI} == started
            assert {c: len(h.events_for(out, c, "recovered_after_failure")) for c in AUDITOR_DIED} == recovered_events
    for cid in AUDITOR_DIED:
        assert len(h.ledger(out)[cid]["history"]) == 1, "history is appended once per genuine supersession"
    h.assert_cells_identical(out, mini_run, ALL_MINI)
    report = h.audit_json(h.run_audit(out, FLAG))
    assert report["status"] == "PASS" and report["recovered_after_failure"] == sorted(AUDITOR_DIED)


# --------------------------------------------------------------------------------------------------
# Corrupted shared-input bundles and changed input hashes
# --------------------------------------------------------------------------------------------------
BLOCK = "rep000_gp1"


def _truncate_manifest(root):
    path = root / "inputs" / BLOCK / "inputs_manifest.json"
    path.write_text(path.read_text()[:40])


def _delete_listed_file(root):
    manifest = json.loads((root / "inputs" / BLOCK / "inputs_manifest.json").read_text())
    (root / "inputs" / BLOCK / sorted(manifest["files"])[0]).unlink()


def _add_unlisted_file(root):
    (root / "inputs" / BLOCK / "extra_unlisted.csv").write_text("a,b\n1,2\n")


def _flip_a_byte(root):
    manifest = json.loads((root / "inputs" / BLOCK / "inputs_manifest.json").read_text())
    path = root / "inputs" / BLOCK / sorted(manifest["files"])[0]
    blob = bytearray(path.read_bytes())
    blob[len(blob) // 2] ^= 0x01
    path.write_bytes(bytes(blob))


def _wrong_manifest_digest(root):
    h.rewrite_json(root / "inputs" / BLOCK / "inputs_manifest.json", lambda m: m.__setitem__("inputs_sha256", "0" * 64))


@pytest.mark.parametrize("damage", [_truncate_manifest, _delete_listed_file, _add_unlisted_file, _flip_a_byte,
                                    _wrong_manifest_digest], ids=lambda f: f.__name__.strip("_"))
def test_a_corrupted_shared_input_bundle_blocks_resume_and_nothing_is_modified(damage, mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "bad_inputs")
    damage(out)
    before, listing = snapshot_tree(out), sorted(str(p.relative_to(out)) for p in out.rglob("*"))
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode != 0, "a damaged input bundle was accepted"
    assert "DataIntegrityError" in proc.stderr or "inputs" in proc.stderr, proc.stderr[-600:]
    assert snapshot_tree(out) == before and sorted(str(p.relative_to(out)) for p in out.rglob("*")) == listing, \
        "a refused resume must leave the run byte-for-byte untouched"
    assert h.run_audit(out).returncode != 0, "the independent audit must also reject the damaged inputs"


def test_a_changed_input_hash_in_a_refreshed_plan_is_refused_by_resume_and_by_the_audit(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "changed_hash")

    def mutate(checkpoint):
        for key in ("planned_cells", "cell_ledger"):
            for row in checkpoint[key]:
                if row["replicate"] == 0 and "shared_inputs_sha256" in row:
                    row["shared_inputs_sha256"] = "0" * 64
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", mutate)
    h.refresh_checkpoint_plan_hash(out)
    plan_sha = h.checkpoint(out)["plan_sha256"]
    h.rewrite_json(out / "run_provenance.json", lambda p: p.__setitem__("plan_sha256", plan_sha))
    h.refresh_aggregate_manifest(out)
    before = snapshot_tree(out)
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode != 0, "resume accepted a plan whose input hash no longer matches the inputs"
    assert snapshot_tree(out) == before
    assert h.run_audit(out).returncode != 0
