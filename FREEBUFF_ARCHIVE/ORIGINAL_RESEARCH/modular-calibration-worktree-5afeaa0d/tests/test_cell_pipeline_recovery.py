"""Crash consistency, restart recovery, stale workers, interruption accounting and failed-cell replay.

Crashes are real: the orchestrator or a worker is SIGKILLed / SIGINTed as an OS process, and the run is then
resumed in a fresh process. Nothing is simulated by patching Python objects.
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

ARMS = h.ARMS
E, C, A = ARMS[4], ARMS[2], ARMS[0]
TARGET = h.cell_id(0, 1.0, 60, E)
ALL_MINI = [h.cell_id(r, 1.0, 60, a) for r in (0, 1) for a in ARMS]


def audit_final(out, *flags):
    return h.audit_json(h.run_audit(out, *flags))


def wait_for(predicate, timeout=120.0, interval=0.1, message="condition"):
    deadline = time.time() + timeout
    while time.time() < deadline:
        if predicate():
            return
        time.sleep(interval)
    raise AssertionError(f"timed out waiting for {message}")


def journal(out):
    try:
        return h.attempt_events(out)
    except ValueError:  # a torn tail while the writer is mid-append
        return []


def worker_pids(cell_id):
    pids = []
    for entry in Path("/proc").iterdir():
        if not entry.name.isdigit():
            continue
        try:
            cmd = (entry / "cmdline").read_bytes().split(b"\0")
        except OSError:
            continue
        if b"run_quadratic_five_arm_cell.py" in b" ".join(cmd) and cell_id.encode() in b" ".join(cmd):
            pids.append(int(entry.name))
    return pids


def alive(pid):
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    stat = Path(f"/proc/{pid}/stat")
    return stat.exists() and stat.read_text().split()[2] != "Z"


# --------------------------------------------------------------------------------------------------
# Crash injection at every commit boundary
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("stage", ["before_rename", "after_rename", "after_record"])
def test_sigkill_at_each_commit_boundary_is_recoverable_and_loses_nothing(stage, mini_run, tmp_path):
    out = tmp_path / "crash"
    spec = h.fault(stage, "kill", replicate=0, gamma=1.0, validation_size=60, arm=E)
    crashed = h.run_runner(out, h.DESIGN_MINI, faults=[spec], workers=1)
    assert crashed.returncode == -signal.SIGKILL, (stage, crashed.returncode, crashed.stderr[-500:])
    # State immediately after the crash.
    before = h.ledger(out)[TARGET]
    bundle_exists = (out / "cells" / TARGET).is_dir()
    assert bundle_exists == (stage != "before_rename")
    assert before["status"] == ("SUCCESS" if stage == "after_record" else "NOT_RUN")
    assert not (out / "manifest.json").exists(), "a crashed run must not look finished"
    # An incomplete snapshot can be audited honestly, but it is never mistaken for a finished run.
    snapshot = h.audit_json(h.run_audit(out, "--mode", "snapshot", "--allow-fault-injection"))
    assert snapshot["status"] == "PASS" and snapshot["lifecycle_complete"] is False
    assert snapshot["scientifically_complete"] is False
    if stage == "after_record":
        # Ledger says SUCCESS but the journal never saw the commit: honest snapshot, never "complete".
        assert snapshot["unwitnessed_terminal_cells"] == [TARGET]
    else:
        assert snapshot["unwitnessed_terminal_cells"] == []
    final_before = h.run_audit(out, "--mode", "final", "--allow-fault-injection")
    assert final_before.returncode != 0, "an interrupted run can never pass the final audit"
    # Restart in a new process.
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True, workers=2)
    assert resumed.returncode == 0, resumed.stderr[-2500:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    h.assert_cells_identical(out, mini_run, ALL_MINI)  # bit-identical to a run that never crashed
    events = [e["event"] for e in h.events_for(out, TARGET)]
    if stage == "before_rename":
        assert events.count("attempt_started") == 2 and events[-1] == "committed"
        restart = h.events_for(out, TARGET, "attempt_started")[1]
        assert restart["detail"].get("resumed_from_interrupted") is True
    elif stage == "after_rename":
        adopted = h.events_for(out, TARGET, "adopted")
        # The ledger said NOT_RUN while a verified bundle existed: re-audited from scratch, then adopted.
        assert [a["detail"]["source"] for a in adopted] == ["recovery_not_run"]
        assert events.count("attempt_started") == 1
    else:
        adopted = h.events_for(out, TARGET, "adopted")
        assert [a["detail"]["source"] for a in adopted] == ["ledger_terminal_without_commit_event"]
    recovered = [e for e in journal(out) if e["event"] == "run_recovered" and e["cell_id"] == "__run__"]
    assert len(recovered) == 1
    detail = recovered[0]["detail"]
    # Each crash boundary is accounted for in exactly one way by the recovery pass.
    assert (TARGET in detail["interrupted_cells"]) == (stage == "before_rename")  # re-executed
    assert (TARGET in detail["adopted"]) == (stage == "after_rename")  # verified bundle adopted
    assert (TARGET in detail["witnessed"]) == (stage == "after_record")  # ledger success journaled
    assert not list((out / "quarantine").glob("*")) if (out / "quarantine").exists() else True
    assert not list(out.glob(".cell_lifecycle_checkpoint.json.*.tmp")) and not any((out / ".staging").iterdir())
    report = audit_final(out, "--allow-fault-injection")
    assert report["status"] == "PASS" and report["scientifically_complete"] is True
    assert report["pending_adoption"] == []
    assert report["fault_injection"]["run_is_fault_injected"] is True, "a crash drill is never mistaken for a clean run"


def test_a_crash_after_the_run_finished_its_exports_can_be_resumed_idempotently(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "finished")
    before = {c: h.bundle(out, c) for c in ALL_MINI}
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert {c: h.bundle(out, c) for c in ALL_MINI} == before, "resuming a finished run must not rewrite any cell"
    assert audit_final(out)["status"] == "PASS"
    started = Counter(e["event"] for e in h.attempt_events(out))
    assert started["attempt_started"] == 10, "no cell may be executed a second time"


# --------------------------------------------------------------------------------------------------
# Worker-level failures
# --------------------------------------------------------------------------------------------------
def test_a_sigkilled_worker_is_retried_and_reproduces_the_same_bytes(mini_run, tmp_path):
    out = tmp_path / "worker_kill"
    spec = h.fault("after_posterior", "kill", max_attempt=1, replicate=0, gamma=1.0, validation_size=60, arm=E)
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[spec])
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    failure = h.events_for(out, TARGET, "attempt_failed")[0]
    assert failure["detail"]["retryable"] is True and "-9" in failure["detail"]["detail"]
    h.assert_cells_identical(out, mini_run, ALL_MINI, ignore_fault_flag=True)


def test_a_hung_worker_is_killed_at_the_timeout_and_the_cell_is_retried(mini_run, tmp_path):
    out = tmp_path / "hang"
    spec = h.fault("after_inputs", "hang", max_attempt=1, replicate=1, gamma=1.0, validation_size=60, arm=C)
    spec["seconds"] = 3600
    started = time.time()
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[spec], extra=["--cell-timeout", "25"])
    assert proc.returncode == 0, proc.stderr[-2000:]
    assert time.time() - started < 300
    cid = h.cell_id(1, 1.0, 60, C)
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    assert "timed out" in h.events_for(out, cid, "attempt_failed")[0]["detail"]["detail"]
    h.assert_cells_identical(out, mini_run, ALL_MINI, ignore_fault_flag=True)


# --------------------------------------------------------------------------------------------------
# Stale workers and interruption accounting
# --------------------------------------------------------------------------------------------------
def start_hung_run(out, hang_seconds):
    spec = h.fault("after_inputs", "hang", max_attempt=1, replicate=0, gamma=1.0, validation_size=60, arm=E)
    spec["seconds"] = hang_seconds
    args = h.runner_args(out, h.DESIGN_MINI, workers=1) + ["--allow-fault-injection"]
    proc = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                            env=h.make_env([spec]), preexec_fn=h.default_signals)
    wait_for(lambda: any(e["event"] == "attempt_started" and e["cell_id"] == TARGET for e in journal(out)),
             message="the target cell to start")
    wait_for(lambda: bool(worker_pids(TARGET)), message="the hung worker process")
    return proc


def test_sigkill_of_the_orchestrator_leaves_a_stale_worker_that_cannot_corrupt_the_run(mini_run, tmp_path):
    out = tmp_path / "stale"
    runner = start_hung_run(out, hang_seconds=12)
    [stale] = worker_pids(TARGET)
    runner.kill()
    runner.wait(timeout=30)
    assert alive(stale), "SIGKILL of the orchestrator must leave the worker behind (that is the scenario)"
    interrupted = h.ledger(out)[TARGET]
    assert interrupted["status"] == "NOT_RUN" and interrupted["started_at"], "the active cell stays NOT_RUN"
    assert h.audit_json(h.run_audit(out, "--mode", "snapshot", "--allow-fault-injection"))["status"] == "PASS"
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True, workers=2, faults=None,
                           extra=["--allow-fault-injection"])
    assert resumed.returncode == 0, resumed.stderr[-2000:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    committed = h.bundle(out, TARGET)
    wait_for(lambda: not alive(stale), timeout=90, message="the stale worker to finish")
    assert h.bundle(out, TARGET) == committed, "a stale worker must never alter a committed bundle"
    # The stale worker may leave debris in .staging; the next recovery pass removes it, nothing else changes.
    again = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--allow-fault-injection"])
    assert again.returncode == 0, again.stderr[-2000:]
    assert not any((out / ".staging").iterdir())
    assert audit_final(out, "--allow-fault-injection")["status"] == "PASS"
    h.assert_cells_identical(out, mini_run, ALL_MINI, ignore_fault_flag=True)


@pytest.mark.parametrize("stop_signal", [signal.SIGINT, signal.SIGTERM], ids=["SIGINT", "SIGTERM"])
def test_an_orderly_stop_finalises_every_unfinished_cell_with_an_explicit_reason_and_the_run_resumes(
        stop_signal, mini_run, tmp_path):
    """Ctrl-C and a plain ``kill`` (SIGTERM) must both leave an exactly accounted, resumable run."""
    out = tmp_path / "orderly_stop"
    runner = start_hung_run(out, hang_seconds=3600)
    runner.send_signal(stop_signal)
    runner.communicate(timeout=120)
    assert runner.returncode != 0
    ledger = h.ledger(out)
    assert ledger[TARGET]["status"] == "NOT_RUN" and ledger[TARGET]["reason_code"] == "RUN_INTERRUPTED"
    assert ledger[TARGET]["started_at"] and not ledger[TARGET]["completed_at"]
    reasons = Counter((r["status"], r["reason_code"]) for r in ledger.values())
    assert reasons[("NOT_RUN", "RUN_INTERRUPTED")] == 1
    assert set(reasons) <= {("SUCCESS", ""), ("NOT_RUN", "RUN_INTERRUPTED"), ("NOT_RUN", "NOT_SCHEDULED")}
    assert all(r["started_at"] is None for r in ledger.values()
               if (r["status"], r["reason_code"]) == ("NOT_RUN", "NOT_SCHEDULED"))
    assert not worker_pids(TARGET), "the interrupted run must not leave its worker behind"
    snapshot = h.audit_json(h.run_audit(out, "--mode", "snapshot", "--allow-fault-injection"))
    assert snapshot["status"] == "PASS" and snapshot["lifecycle_complete"] is False
    interrupted_run = h.run_audit(out, "--mode", "final", "--allow-fault-injection")
    assert interrupted_run.returncode != 0 and "lacks config.json" in interrupted_run.stderr
    # The lifecycle gate must reject the unfinished run by itself, not only because exports are missing.
    (out / "config.json").write_bytes((mini_run / "config.json").read_bytes())
    gated = h.run_audit(out, "--mode", "final", "--allow-fault-injection")
    assert gated.returncode != 0 and "never terminally accounted" in gated.stderr, gated.stderr[-600:]
    (out / "config.json").unlink()
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True, workers=2, extra=["--allow-fault-injection"])
    assert resumed.returncode == 0, resumed.stderr[-2000:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    recovered = [e for e in journal(out) if e["event"] == "run_recovered"]
    assert recovered and TARGET in recovered[-1]["detail"]["interrupted_cells"]
    restart = [e for e in h.events_for(out, TARGET, "attempt_started")][-1]
    assert restart["detail"].get("resumed_from_interrupted") is True
    assert audit_final(out, "--allow-fault-injection")["status"] == "PASS"
    h.assert_cells_identical(out, mini_run, ALL_MINI, ignore_fault_flag=True)


# --------------------------------------------------------------------------------------------------
# Target 2 and 4: scientifically valid artifacts next to a FAILED lifecycle record
# --------------------------------------------------------------------------------------------------
AUDITOR_DIED = [h.cell_id(0, -1.0, 60, A), h.cell_id(1, 1.0, 60, ARMS[1]), h.cell_id(1, -1.0, 60, E)]


@pytest.fixture(scope="module")
def auditor_died_run(tmp_path_factory):
    """Three cells whose *auditor process* dies: their scientific results exist but the ledger says FAILED."""
    out = tmp_path_factory.mktemp("auditor_died") / "run"
    proc = h.run_runner(out, h.DESIGN_STD, extra=["--max-attempts", "2"],
                        env_extra={"DSR_TEST_AUDITOR_TRANSIENT_CELLS": ",".join(AUDITOR_DIED)})
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


def test_an_audit_process_failure_is_recorded_as_failed_and_its_unaudited_bundle_is_preserved(auditor_died_run):
    out = auditor_died_run
    ledger = h.ledger(out)
    assert Counter(r["status"] for r in ledger.values()) == {"SUCCESS": 17, "FAILED": 3}
    for cid in AUDITOR_DIED:
        row = ledger[cid]
        assert (row["status"], row["reason_code"], row["audit_status"]) == ("FAILED", "CHILD_PROCESS_ERROR", "NOT_RUN")
        assert "auditor process failed" in row["reason_detail"]
        kept = list((out / "quarantine").glob(f"{cid}.unaudited.a2.*"))
        assert len(kept) == 1, "the computed-but-unaudited bundle is evidence and must be preserved"
        assert {p.name for p in kept[0].iterdir()} >= {"cell_result.json", "log_likelihood.npz"}
        assert json.loads((kept[0] / "cell_result.json").read_text())["status"] == "SUCCESS"
    report = audit_final(out, "--allow-fault-injection")
    assert report["status"] == "PASS" and report["status_counts"] == {"SUCCESS": 17, "FAILED": 3}
    assert report["scientifically_complete"] is False


def test_failed_cells_with_valid_results_are_recovered_by_independent_replay_without_overwriting_artifacts(
        auditor_died_run, clean_run, tmp_path):
    out = h.copy_run(auditor_died_run, tmp_path / "replay")
    evidence_before = {p.name: {f.name: f.read_bytes() for f in p.iterdir()}
                       for p in (out / "quarantine").iterdir()}
    started_before = {c: h.ledger(out)[c]["started_at"] for c in AUDITOR_DIED}
    committed_before = {c: h.bundle(out, c) for c, s in h.statuses(out).items() if s == "SUCCESS"}
    proc = h.run_runner(out, h.DESIGN_STD, resume=True, workers=2, extra=["--replay-failed"])
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert json.loads(proc.stdout)["execution"]["replay"] == {"recovered": sorted(AUDITOR_DIED), "still_failed": []}
    ledger = h.ledger(out)
    assert Counter(r["status"] for r in ledger.values()) == {"SUCCESS": 20}
    for cid in AUDITOR_DIED:
        row = ledger[cid]
        assert row["started_at"] == started_before[cid], "the first-start timestamp is immutable"
        [record] = row["history"]
        assert (record["status"], record["reason_code"]) == ("FAILED", "CHILD_PROCESS_ERROR")
        assert "auditor process failed" in record["reason_detail"] and record["superseded_at"] >= record["completed_at"]
        assert [e["detail"]["new_status"] for e in h.events_for(out, cid, "recovered_after_failure")] == ["SUCCESS"]
    # Nothing that already existed was overwritten: committed cells and the preserved failure evidence.
    assert {c: h.bundle(out, c) for c in committed_before} == committed_before
    assert {p.name: {f.name: f.read_bytes() for f in p.iterdir()} for p in (out / "quarantine").iterdir()} \
        == evidence_before
    # The replay is independent yet reproduces the original computation bit for bit.
    for cid in AUDITOR_DIED:
        [kept] = list((out / "quarantine").glob(f"{cid}.unaudited.a2.*"))
        assert (kept / "log_likelihood.npz").read_bytes() == (out / "cells" / cid / "log_likelihood.npz").read_bytes()
    h.assert_cells_identical(out, clean_run, [c for c in h.statuses(out)])  # same bytes as a never-failed run
    report = audit_final(out, "--allow-fault-injection")
    assert report["status"] == "PASS" and report["scientifically_complete"] is True
    assert report["recovered_after_failure"] == sorted(AUDITOR_DIED)
    assert "history_json" in (out / "replicate_ledger.csv").read_text().splitlines()[0]
    assert json.loads((out / "manifest.json").read_text())["status"] == "PASS"


def test_replaying_a_genuine_deterministic_failure_leaves_it_failed_with_nothing_rewritten(tmp_path):
    out = tmp_path / "deterministic"
    victim = h.cell_id(0, 1.0, 60, h.ARMS[3])
    spec = h.fault("after_weights", exception="ArithmeticError", replicate=0, gamma=1.0, validation_size=60,
                   arm=h.ARMS[3])
    first = h.run_runner(out, h.DESIGN_MINI, faults=[spec])
    assert first.returncode == 0, first.stderr[-2000:]
    failed_row = h.ledger(out)[victim]
    assert failed_row["status"] == "FAILED" and failed_row["reason_code"] == "CHILD_PROCESS_ERROR"
    replay = h.run_runner(out, h.DESIGN_MINI, resume=True, faults=[spec], extra=["--replay-failed"])
    assert replay.returncode == 0, replay.stderr[-2000:]
    assert json.loads(replay.stdout)["execution"]["replay"] == {"recovered": [], "still_failed": [victim]}
    assert h.ledger(out)[victim] == failed_row, "a failure that replays as a failure must not be touched"
    assert not (out / "cells" / victim).exists()
    assert audit_with_flag(out)["status_counts"] == {"SUCCESS": 9, "FAILED": 1}


def audit_with_flag(out):
    return h.audit_json(h.run_audit(out, "--allow-fault-injection"))


def test_stale_terminal_metadata_next_to_a_valid_bundle_is_repaired_with_history(mini_run, tmp_path):
    """The ledger says FAILED while an independently re-auditable SUCCESS bundle exists."""
    out = h.copy_run(mini_run, tmp_path / "stale_metadata")
    victim = h.cell_id(1, 1.0, 60, h.ARMS[1])
    stored = h.bundle(out, victim)

    def make_stale(checkpoint):
        row = next(r for r in checkpoint["cell_ledger"] if r["cell_id"] == victim)
        row.update(status="FAILED", audit_status="NOT_RUN", reason_code="CHILD_PROCESS_ERROR",
                   reason_detail="stale record: auditor process failed", audit_report_path=None)
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", make_stale)
    assert h.statuses(out)[victim] == "FAILED"
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert resumed.returncode == 0, resumed.stderr[-2500:]
    row = h.ledger(out)[victim]
    assert row["status"] == "SUCCESS" and row["audit_status"] == "PASS"
    assert [r["reason_detail"] for r in row["history"]] == ["stale record: auditor process failed"]
    assert h.bundle(out, victim) == stored, "the scientific artifact is never rewritten"
    recovery = [e for e in journal(out) if e["event"] == "run_recovered"][-1]["detail"]
    assert recovery["adopted"] == [victim]
    assert [e["detail"]["source"] for e in h.events_for(out, victim, "adopted")][-1] == "recovery_failed"
    assert audit_final(out)["recovered_after_failure"] == [victim]


def test_a_failed_record_cannot_be_laundered_by_a_bundle_that_fails_its_reaudit(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "forged_bundle")
    victim = h.cell_id(1, 1.0, 60, h.ARMS[1])

    def make_stale(checkpoint):
        row = next(r for r in checkpoint["cell_ledger"] if r["cell_id"] == victim)
        row.update(status="FAILED", audit_status="NOT_RUN", reason_code="CHILD_PROCESS_ERROR",
                   reason_detail="genuinely failed", audit_report_path=None)
    h.rewrite_json(out / "cell_lifecycle_checkpoint.json", make_stale)
    result_path = out / "cells" / victim / "cell_result.json"
    h.rewrite_json(result_path, lambda r: r["summary"].update(posterior_median=r["summary"]["posterior_median"] + 1))
    resumed = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert resumed.returncode == 0, resumed.stderr[-2000:]
    assert h.ledger(out)[victim]["status"] == "FAILED", "a bundle that does not re-audit cannot supersede a failure"
    assert list((out / "quarantine").glob(f"{victim}.unverified.*"))
    assert not (out / "cells" / victim).exists()


# --------------------------------------------------------------------------------------------------
# Corrupted bundles, changed inputs and changed code on resume
# --------------------------------------------------------------------------------------------------
def snapshot_tree(root):
    return {str(p.relative_to(root)): p.read_bytes() for p in sorted(Path(root).rglob("*"))
            if p.is_file() and not p.name.endswith(".lock")}


@pytest.mark.parametrize("damage", ["flip_byte", "delete_bundle", "truncate_result"])
def test_resume_refuses_to_continue_over_a_damaged_completed_cell_and_rewrites_nothing(damage, mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "damaged")
    victim = h.cell_id(0, 1.0, 60, ARMS[1])
    directory = out / "cells" / victim
    if damage == "flip_byte":
        blob = bytearray((directory / "log_likelihood.npz").read_bytes())
        blob[len(blob) // 2] ^= 0xFF
        (directory / "log_likelihood.npz").write_bytes(bytes(blob))
    elif damage == "delete_bundle":
        shutil.rmtree(directory)
    else:
        data = (directory / "cell_result.json").read_bytes()
        (directory / "cell_result.json").write_bytes(data[: len(data) // 2])
    before = snapshot_tree(out)
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode != 0 and "RecoveryIntegrityError" in proc.stderr and victim in proc.stderr
    after = snapshot_tree(out)
    changed = {k for k in set(before) | set(after) if before.get(k) != after.get(k)}
    assert changed <= {"attempt_log.jsonl"}, f"recovery must not rewrite scientific state: {sorted(changed)}"
    assert h.statuses(out)[victim] == "SUCCESS", "a recorded success is never silently downgraded or deleted"
    assert h.run_audit(out).returncode != 0, "the independent audit must also reject the damaged run"


def test_resume_refuses_shared_inputs_that_no_longer_match_the_immutable_plan(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "inputs_changed")
    target = out / "inputs" / "rep000_gp1" / "observable" / "catalogue_observed.csv"
    target.write_text(target.read_text().replace("\n", "\n", 1) + "\n")  # appends a line: different bytes
    before = snapshot_tree(out)
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode != 0 and "DataIntegrityError" in proc.stderr
    assert snapshot_tree(out) == before


def test_resume_refuses_a_changed_design(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "design_changed")
    before = snapshot_tree(out)
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True, master_seed=20261122)
    assert proc.returncode != 0 and "resume design differs from immutable checkpoint plan" in proc.stderr
    assert snapshot_tree(out) == before


def tree_listing(root):
    return sorted(str(p.relative_to(root)) for p in Path(root).rglob("*") if not p.name.endswith(".lock"))


@pytest.mark.parametrize("change", ["more_replicates", "more_gammas"])
def test_resume_with_an_enlarged_design_is_refused_without_creating_any_input_directory(change, mini_run, tmp_path):
    """A design that adds blocks used to create their shared inputs inside the run before being refused."""
    out = h.copy_run(mini_run, tmp_path / change)
    files, listing = snapshot_tree(out), tree_listing(out)
    if change == "more_replicates":
        proc = h.run_runner(out, h.DESIGN_MINI, resume=True, replicates=3)
    else:
        proc = h.run_runner(out, dict(h.DESIGN_MINI, gammas="-1,1"), resume=True)
    assert proc.returncode != 0 and "resume design differs from immutable checkpoint plan" in proc.stderr
    assert tree_listing(out) == listing, "a refused resume must not create a single new file or directory"
    assert snapshot_tree(out) == files


def test_resume_refuses_when_a_shared_input_block_has_been_deleted_and_does_not_regenerate_it(mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "inputs_deleted")
    shutil.rmtree(out / "inputs" / "rep001_gp1")
    listing = tree_listing(out)
    proc = h.run_runner(out, h.DESIGN_MINI, resume=True)
    assert proc.returncode != 0 and "DataIntegrityError" in proc.stderr and "rep001_gp1" in proc.stderr
    assert tree_listing(out) == listing, "lost inputs are a data-integrity failure, never silently regenerated"
    assert h.run_audit(out).returncode != 0


@pytest.fixture()
def code_copy(tmp_path):
    root = tmp_path / "codecopy"
    ignore = shutil.ignore_patterns("__pycache__", "*.pyc")
    shutil.copytree(h.SRC, root / "src", ignore=ignore)
    shutil.copytree(h.SCRIPTS, root / "scripts", ignore=ignore)
    return root


def crash_in_copy(code_copy, out):
    spec = h.fault("after_rename", "kill", replicate=0, gamma=1.0, validation_size=60, arm=E)
    crashed = h.run_runner(out, h.DESIGN_MINI, faults=[spec], workers=1, src=code_copy / "src",
                           script=code_copy / "scripts" / "run_quadratic_five_arm_replicates.py")
    assert crashed.returncode == -signal.SIGKILL
    return crashed


def test_resume_after_a_source_change_is_refused_unless_the_change_is_declared_and_journaled(code_copy, tmp_path):
    out = tmp_path / "code_change"
    crash_in_copy(code_copy, out)
    script = code_copy / "scripts" / "run_quadratic_five_arm_replicates.py"
    edited = code_copy / "src" / "dark_siren_robustness" / "five_arm_comparison.py"
    edited.write_text(edited.read_text() + "\n# a behaviour-neutral edit still changes the provenance hash\n")
    before = snapshot_tree(out)
    refused = h.run_runner(out, h.DESIGN_MINI, resume=True, src=code_copy / "src", script=script)
    assert refused.returncode != 0 and "source code changed since this run started" in refused.stderr
    assert snapshot_tree(out) == before
    allowed = h.run_runner(out, h.DESIGN_MINI, resume=True, src=code_copy / "src", script=script,
                           extra=["--allow-code-change"])
    assert allowed.returncode == 0, allowed.stderr[-2500:]
    change = [e for e in journal(out) if e["event"] == "run_recovered" and "code_change" in e["detail"]]
    assert len(change) == 1
    frozen = json.loads((out / "run_provenance.json").read_text())["code_sha256"]
    assert change[0]["detail"]["code_change"]["frozen"] == frozen != change[0]["detail"]["code_change"]["current"]
    hashes = {json.loads((out / "cells" / c / "cell_result.json").read_text())["provenance"]["code_sha256"]
              for c in h.statuses(out)}
    assert hashes == {frozen, change[0]["detail"]["code_change"]["current"]}, "cells record the code that made them"
    report = audit_final(out, "--allow-fault-injection")
    assert report["status"] == "PASS" and report["code_changes_declared"] == 1
    # Mixed code is acceptable only because the change was declared in the journal: an insider who rewrites the
    # whole hash chain to drop the declaration makes the cells produced by the new code unexplainable.
    undeclared = h.copy_run(out, tmp_path / "undeclared")

    def drop_declaration(bodies):
        for body in bodies:
            body["detail"].pop("code_change", None)
        return bodies
    h.rechain_journal(undeclared, drop_declaration)
    proc = h.run_audit(undeclared, "--allow-fault-injection")
    assert proc.returncode != 0 and "produced by source code that was never declared" in proc.stderr, proc.stderr[-500:]


# --------------------------------------------------------------------------------------------------
# External anchor at the runner
# --------------------------------------------------------------------------------------------------
def test_the_runner_records_and_enforces_an_external_anchor(tmp_path):
    out, anchor = tmp_path / "run", tmp_path / "anchors" / "anchor.json"
    anchor.parent.mkdir()
    fresh = h.run_runner(out, h.DESIGN_MINI, extra=["--anchor-file", str(anchor)])
    assert fresh.returncode == 0, fresh.stderr[-2000:]
    summary = json.loads(fresh.stdout)
    recorded = json.loads(anchor.read_text())
    assert recorded["plan_sha256"] == summary["plan_sha256"] and recorded["design_sha256"] == summary["design_sha256"]
    anchored = h.audit_json(h.run_audit(out, "--expected-plan-sha256", recorded["plan_sha256"],
                                        "--expected-design-sha256", recorded["design_sha256"],
                                        "--require-external-anchor"))
    assert anchored["external_anchor"] == "plan+design" and not anchored["warnings"]
    ok = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(anchor)])
    assert ok.returncode == 0, ok.stderr[-2000:]
    anchor.write_text(json.dumps({**recorded, "plan_sha256": "0" * 64}))
    before = snapshot_tree(out)
    refused = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(anchor)])
    assert refused.returncode != 0 and "no longer matches the external anchor" in refused.stderr
    assert snapshot_tree(out) == before
    missing = h.run_runner(out, h.DESIGN_MINI, resume=True, extra=["--anchor-file", str(tmp_path / "nope.json")])
    assert missing.returncode != 0 and "does not exist" in missing.stderr
    inside = h.run_runner(tmp_path / "other", h.DESIGN_MINI,
                          extra=["--anchor-file", str(tmp_path / "other" / "anchor.json")])
    assert inside.returncode != 0 and "outside the run directory" in inside.stderr
