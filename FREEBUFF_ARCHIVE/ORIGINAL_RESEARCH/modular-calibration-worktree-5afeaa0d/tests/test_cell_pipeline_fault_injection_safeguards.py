"""P3: fault injection is default-off, explicit, journaled, distinguishable and never confirmatory.

Every use of ``--allow-fault-injection`` (runner, scheduler, worker, per-cell auditor, aggregate auditor) is
exercised here. The synthetic runs are separate from, and never touch, any real experiment output.
"""
from __future__ import annotations

import json
import subprocess
import sys

import pytest

import cell_pipeline_helpers as h

from dark_siren_robustness import cell_execution as ce
from dark_siren_robustness.cell_scheduler import CellScheduler, SchedulerConfig

FLAG = "--allow-fault-injection"
NEVER_MATCHES = {"replicate": 99}  # a configured fault that can never fire in a 2-replicate design


def stray(name=ce.FAULT_ENV, value=None):
    return {name: value or json.dumps([h.fault("after_write", **NEVER_MATCHES)])}


def run_raw(out, design, env, extra=()):
    """The runner exactly as a production shell would start it: no helper-added opt-in flag."""
    return subprocess.run(h.runner_args(out, design, extra=extra), capture_output=True, text=True, timeout=300,
                          env=h.make_env(extra=env))


# --------------------------------------------------------------------------------------------- default off
def test_fault_injection_is_disabled_by_default(monkeypatch):
    for name in [n for n in __import__("os").environ if n.startswith("DSR_TEST_")]:
        monkeypatch.delenv(name)
    assert ce.fault_environment() == {} and ce.fault_declaration() is None
    assert ce.fault_injection_active() is False
    ce.maybe_inject_fault("after_write", {"replicate": 0, "arm": "A_catalogue_only"}, attempt=1)  # a no-op
    assert ce.require_fault_injection_opt_in(False, context="t") == {}
    assert SchedulerConfig(worker_script=h.RUNNER, auditor_script=h.AUDITOR).allow_fault_injection is False
    assert h.make_env().get(ce.FAULT_ENV) is None, "the test helpers never leak ambient test controls"
    # Positive control: the same call does fire once a matching control is configured (the no-op above is real).
    monkeypatch.setenv(ce.FAULT_ENV, json.dumps([h.fault("after_write", arm="A_catalogue_only")]))
    with pytest.raises(RuntimeError, match="injected fault"):
        ce.maybe_inject_fault("after_write", {"replicate": 0, "arm": "A_catalogue_only"}, attempt=1)


def test_every_test_control_is_covered_by_the_guard(monkeypatch):
    """Any DSR_TEST_* variable, not only the two known ones, blocks a run that did not opt in."""
    monkeypatch.setenv("DSR_TEST_SOMETHING_NEW", "1")
    with pytest.raises(ce.FaultInjectionNotAllowed, match="DSR_TEST_SOMETHING_NEW"):
        ce.require_fault_injection_opt_in(False, context="t")
    assert "DSR_TEST_SOMETHING_NEW" in ce.require_fault_injection_opt_in(True, context="t")
    monkeypatch.setenv("DSR_TEST_SOMETHING_NEW", "")  # an empty export is inert, not an activation
    assert ce.fault_environment() == {}


def test_a_malformed_specification_is_declared_not_ignored(monkeypatch):
    monkeypatch.setenv(ce.FAULT_ENV, "{not json")
    assert ce.fault_injection_active() is True, "fail closed"
    declaration = ce.fault_declaration()
    assert declaration["fault_stages"] == ["<malformed specification>"]
    assert "{not json" not in json.dumps(declaration), "raw values are never copied into the journal"


# --------------------------------------------------------------------------- production runs reject activation
@pytest.mark.parametrize("variable", [ce.FAULT_ENV, ce.AUDITOR_TRANSIENT_ENV, "DSR_TEST_ANYTHING"])
def test_the_runner_refuses_an_accidentally_exported_test_variable_and_creates_nothing(variable, tmp_path):
    out = tmp_path / "production_run"
    proc = run_raw(out, h.DESIGN_MINI, stray(variable, "x" if variable != ce.FAULT_ENV else None))
    assert proc.returncode != 0 and "FaultInjectionNotAllowed" in proc.stderr and variable in proc.stderr
    assert not out.exists(), "the refusal happens before the output directory is even created"


def test_the_runner_refuses_even_when_resuming_an_existing_run(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "resume")
    before = {p.relative_to(out): p.read_bytes() for p in out.rglob("*") if p.is_file() and p.suffix != ".lock"}
    proc = subprocess.run(h.runner_args(out, h.DESIGN_MINI, resume=True), capture_output=True, text=True, timeout=300,
                          env=h.make_env(extra=stray()))
    assert proc.returncode != 0 and "FaultInjectionNotAllowed" in proc.stderr
    after = {p.relative_to(out): p.read_bytes() for p in out.rglob("*") if p.is_file() and p.suffix != ".lock"}
    assert after == before, "a refused resume leaves the run byte-for-byte untouched"


def test_the_scheduler_refuses_when_called_programmatically(monkeypatch, tmp_path):
    monkeypatch.setenv(ce.FAULT_ENV, json.dumps([h.fault("after_write", **NEVER_MATCHES)]))
    root = tmp_path / "sched"
    scheduler = CellScheduler(root, SchedulerConfig(worker_script=h.RUNNER, auditor_script=h.AUDITOR))
    with pytest.raises(ce.FaultInjectionNotAllowed):
        scheduler.run()
    with pytest.raises(ce.FaultInjectionNotAllowed):
        scheduler.replay_failed()
    assert not root.exists()


def test_the_worker_cli_refuses_without_the_flag(tmp_path):
    worker = h.SCRIPTS / "run_quadratic_five_arm_cell.py"
    cmd = [sys.executable, str(worker), "--checkpoint", str(tmp_path / "c.json"), "--cell-id", "x",
           "--inputs-dir", str(tmp_path / "i"), "--output-dir", str(tmp_path / "o")]
    refused = subprocess.run(cmd, capture_output=True, text=True, env=h.make_env(extra=stray()))
    assert refused.returncode == 6 and "FaultInjectionNotAllowed" in refused.stderr
    allowed = subprocess.run(cmd + [FLAG], capture_output=True, text=True, env=h.make_env(extra=stray()))
    assert "FaultInjectionNotAllowed" not in allowed.stderr  # past the guard (then fails on the bogus paths)
    assert not (tmp_path / "o").exists()


def test_the_cell_auditor_hook_is_honoured_only_with_the_flag(tmp_path):
    auditor = h.SCRIPTS / "audit_quadratic_five_arm_cell.py"
    base = [sys.executable, str(auditor), "--checkpoint", str(tmp_path / "c.json"), "--cell-id", "victim",
            "--inputs-dir", str(tmp_path), "--cell-dir", str(tmp_path), "--output", str(tmp_path / "r.json")]
    env = h.make_env(extra={ce.AUDITOR_TRANSIENT_ENV: "victim"})
    no_flag = subprocess.run(base, capture_output=True, text=True, env=env)
    assert no_flag.returncode == 3 and "refusing to audit" in no_flag.stderr, "fails closed, never a PASS"
    with_flag = subprocess.run(base + [FLAG], capture_output=True, text=True, env=env)
    assert with_flag.returncode == 5 and "injected auditor process failure" in with_flag.stderr
    other = subprocess.run(base[:4] + ["other"] + base[5:] + [FLAG], capture_output=True, text=True, env=env)
    assert other.returncode != 5, "the hook only affects the cells it names"


def test_the_flag_cannot_be_combined_with_an_anchor_or_block_mode(tmp_path):
    anchored = subprocess.run(h.runner_args(tmp_path / "a", h.DESIGN_MINI, extra=[FLAG, "--anchor-file",
                              str(tmp_path / "anchor.json")]), capture_output=True, text=True, env=h.make_env())
    assert anchored.returncode != 0 and "cannot be combined with --anchor-file" in anchored.stderr
    assert not (tmp_path / "a").exists() or not any((tmp_path / "a").iterdir())
    assert not (tmp_path / "anchor.json").exists()
    args = h.runner_args(tmp_path / "b", h.DESIGN_MINI, extra=[FLAG])
    args[args.index("--execution-mode") + 1] = "block"
    block = subprocess.run(args, capture_output=True, text=True, env=h.make_env())
    assert block.returncode != 0 and "cell mode" in block.stderr


# ------------------------------------------------------------- distinguishable outputs, default audit rejects
@pytest.fixture(scope="module")
def worker_stage_run(tmp_path_factory):
    """Worker-stage controls configured but never firing: numbers are unchanged, the run is still marked."""
    out = tmp_path_factory.mktemp("fi_worker") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[h.fault("after_write", **NEVER_MATCHES)])
    assert proc.returncode == 0, proc.stderr[-2500:]
    return out


@pytest.fixture(scope="module")
def commit_stage_run(tmp_path_factory):
    """A commit-stage control (invisible inside any artifact) that never fires."""
    out = tmp_path_factory.mktemp("fi_commit") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[h.fault("before_rename", **NEVER_MATCHES)])
    assert proc.returncode == 0, proc.stderr[-2500:]
    return out


def test_fault_injected_artifacts_are_flagged_and_the_run_declares_it(worker_stage_run):
    out = worker_stage_run
    for cid in h.statuses(out):
        assert json.loads((out / "cells" / cid / "cell_result.json").read_text())["fault_injection_active"] is True
    declarations = [e for e in h.attempt_events(out) if e["event"] == "fault_injection_enabled"]
    assert len(declarations) == 1 and declarations[0]["cell_id"] == "__run__"
    detail = declarations[0]["detail"]
    assert detail["variables"] == [ce.FAULT_ENV] and detail["fault_stages"] == ["after_write"]
    assert len(detail["value_sha256"][ce.FAULT_ENV]) == 64
    journal_text = (out / "attempt_log.jsonl").read_text()
    assert '"replicate": 99' not in journal_text, "the raw specification value is never copied into the journal"


def test_a_clean_run_carries_no_fault_marker(mini_run):
    assert not [e for e in h.attempt_events(mini_run) if e["event"] == "fault_injection_enabled"]
    for cid in h.statuses(mini_run):
        assert json.loads((mini_run / "cells" / cid / "cell_result.json").read_text())["fault_injection_active"] is False
    report = h.audit_json(h.run_audit(mini_run))
    assert report["fault_injection"] == {"declared_in_attempt_log": 0, "flagged_cells": [],
                                         "run_is_fault_injected": False, "audited_only_because_allowed": False}


@pytest.mark.parametrize("fixture", ["worker_stage_run", "commit_stage_run"])
@pytest.mark.parametrize("mode", ["final", "snapshot"])
def test_the_default_aggregate_audit_rejects_a_fault_injected_run(fixture, mode, request):
    out = request.getfixturevalue(fixture)
    proc = h.run_audit(out, "--mode", mode)
    assert proc.returncode != 0 and "fault injection" in proc.stderr
    assert "cannot be audited as a genuine run" in proc.stderr or "test fault injection active" in proc.stderr


def test_a_flagged_cell_is_rejected_even_when_cell_reports_are_trusted(worker_stage_run):
    """--trust-cell-reports skips re-auditing; the artifact flag is nevertheless checked independently."""
    proc = h.run_audit(worker_stage_run, "--trust-cell-reports")
    assert proc.returncode != 0 and "fault injection" in proc.stderr


@pytest.mark.parametrize("fixture", ["worker_stage_run", "commit_stage_run"])
def test_with_the_explicit_flag_the_audit_passes_but_is_never_confirmatory(fixture, request):
    out = request.getfixturevalue(fixture)
    report = h.audit_json(h.run_audit(out, FLAG))
    assert report["status"] == "PASS"
    assert report["fault_injection"]["run_is_fault_injected"] is True
    assert report["fault_injection"]["audited_only_because_allowed"] is True
    assert report["confirmatory_audit_conditions_met"] is False
    assert any("NOT eligible as confirmatory evidence" in w for w in report["warnings"])


@pytest.mark.parametrize("anchor", [["--require-external-anchor"], ["--expected-plan-sha256", "0" * 64],
                                    ["--expected-design-sha256", "0" * 64]])
def test_the_flag_is_refused_together_with_any_external_anchor(worker_stage_run, anchor):
    proc = h.run_audit(worker_stage_run, FLAG, *anchor)
    assert proc.returncode != 0 and "cannot be combined with an external trust anchor" in proc.stderr


def test_a_genuinely_anchored_clean_run_meets_the_confirmatory_audit_conditions(mini_run):
    provenance = json.loads((mini_run / "run_provenance.json").read_text())
    plan_sha = h.checkpoint(mini_run)["plan_sha256"]
    report = h.audit_json(h.run_audit(mini_run, "--expected-plan-sha256", plan_sha,
                                      "--expected-design-sha256", provenance["design_sha256"],
                                      "--require-external-anchor"))
    assert report["status"] == "PASS" and report["confirmatory_audit_conditions_met"] is True
    assert report["fault_injection"]["run_is_fault_injected"] is False
    unanchored = h.audit_json(h.run_audit(mini_run))
    assert unanchored["confirmatory_audit_conditions_met"] is False, "no external anchor, no confirmatory claim"
