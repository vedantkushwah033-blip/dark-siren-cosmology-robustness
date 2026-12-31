"""Four-state lifecycle invariants, recovery transitions, the journal, and multi-process safety.

Library-level tests. Concurrency and lock tests use real OS processes, not threads or mocks.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from dark_siren_robustness import cell_ledger_store as store
from dark_siren_robustness import lifecycle_ledger as ledger_lib

REPO_SRC = str(Path(__file__).resolve().parents[1] / "src")
T0, T1, T2, T3 = ("2026-01-01T00:00:0%d+00:00" % i for i in range(4))
CELL_PROTOCOL = json.dumps({"enabled_rules": [], "version": "nev-v1"}, sort_keys=True, separators=(",", ":"))
BOUNDARY_PROTOCOL = json.dumps({"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"},
                               sort_keys=True, separators=(",", ":"))


def plan_rows(n=3, protocol=None, mode=None):
    rows = []
    for i in range(n):
        row = {"cell_id": f"c{i}", "replicate": 0, "gamma": 1.0, "validation_size": 60, "arm": f"arm{i}"}
        if protocol is not None:
            row["non_evaluable_protocol_json"] = protocol
        if mode is not None:
            row["execution_mode"] = mode
        rows.append(row)
    return rows


def key(row):
    return (row["replicate"], row["gamma"], row["validation_size"], row["arm"])


def failed_row(base, detail="boom"):
    return ledger_lib.set_cell_outcome(base, status="FAILED", audit_status="NOT_RUN",
                                       reason_code="CHILD_PROCESS_ERROR", reason_detail=detail,
                                       started_at=T0, completed_at=T1)


def recovered_row(base):
    failed = failed_row(base)
    ok = ledger_lib.set_cell_outcome(base, status="SUCCESS", audit_status="PASS", started_at=T0,
                                     completed_at=T3, audit_report_path=f"cells/{base['cell_id']}/audit_report.json")
    record = {k: failed[k] for k in ("status", "reason_code", "reason_detail", "audit_status", "started_at",
                                     "completed_at")}
    record.update(superseded_at=T2, evidence={"source": "test"})
    ok["history"] = [record]
    return ok


# ---------------------------------------------------------------------------------------------------
# Target 3: state-specific invariants enforced by the ledger library itself
# ---------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("mutation, message", [
    ({"completed_at": T1}, "completion timestamp"),
    ({"audit_report_path": "cells/c0/audit_report.json"}, "audit report path"),
    ({"reason_code": "RUN_INTERRUPTED"}, "no start timestamp"),
    ({"reason_code": "NOT_SCHEDULED", "started_at": T0}, "has a start timestamp"),
    ({"audit_status": "PASS"}, "audit status other than NOT_RUN"),
    ({"reason_code": "CHILD_PROCESS_ERROR"}, "invalid reason"),
])
def test_not_run_rows_reject_impossible_field_combinations(mutation, message):
    plan = plan_rows()
    rows = ledger_lib.initial_ledger(plan)
    rows[0] = {**rows[0], **mutation}
    with pytest.raises(ValueError, match=message):
        ledger_lib.validate_ledger(plan, rows)


def test_failed_cell_must_retain_error_detail():
    plan = plan_rows()
    rows = ledger_lib.initial_ledger(plan)
    rows[0] = failed_row(rows[0], detail="")
    with pytest.raises(ValueError, match="error detail"):
        ledger_lib.validate_ledger(plan, rows)
    rows[0] = failed_row(rows[0], detail="real error")
    assert ledger_lib.validate_ledger(plan, rows)["status_counts"]["FAILED"] == 1


def test_valid_recovered_history_is_accepted():
    plan = plan_rows()
    rows = ledger_lib.initial_ledger(plan)
    rows[0] = recovered_row(rows[0])
    assert ledger_lib.validate_ledger(plan, rows)["status_counts"]["SUCCESS"] == 1


@pytest.mark.parametrize("edit, message", [
    (lambda r: r["history"][0].update(status="SUCCESS"), "superseded FAILED"),
    (lambda r: r["history"][0].update(audit_status="PASS"), "superseded FAILED"),
    (lambda r: r["history"][0].update(reason_code="RUN_INTERRUPTED"), "invalid failure reason"),
    (lambda r: r["history"][0].update(started_at=T1), "start timestamp differs"),
    (lambda r: r["history"][0].update(superseded_at=T0), "superseded before it completed"),
    (lambda r: r["history"][0].pop("evidence"), "missing fields"),
    (lambda r: r.update(completed_at=T2, started_at=T0) or r["history"][0].update(superseded_at=T3),
     "completed before its last failure"),
])
def test_corrupt_history_is_rejected(edit, message):
    plan = plan_rows()
    rows = ledger_lib.initial_ledger(plan)
    rows[0] = recovered_row(rows[0])
    edit(rows[0])
    with pytest.raises(ValueError, match=message):
        ledger_lib.validate_ledger(plan, rows)


def test_history_is_only_legal_on_a_recovered_success_or_non_evaluable_row():
    plan = plan_rows()
    rows = ledger_lib.initial_ledger(plan)
    carried = recovered_row(rows[0])["history"]
    rows[0] = {**failed_row(rows[0]), "history": carried}
    with pytest.raises(ValueError, match="only a recovered"):
        ledger_lib.validate_ledger(plan, rows)


# ---------------------------------------------------------------------------------------------------
# Target 3: NON_EVALUABLE reasons must be declared in the immutable plan
# ---------------------------------------------------------------------------------------------------
def non_evaluable_outcome(reason="SUPPORT_BOUNDARY_MODE"):
    return {"status": "NON_EVALUABLE", "audit_status": "PASS", "reason_code": reason,
            "reason_detail": "frozen rule fired", "completed_at": T2,
            "audit_report_path": "cells/c0/audit_report.json"}


def test_undeclared_non_evaluable_reason_is_refused_and_leaves_the_checkpoint_untouched(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows(protocol=CELL_PROTOCOL, mode="cell")  # a frozen protocol that declares no rules
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    before = path.read_bytes()
    with pytest.raises(ValueError, match="not declared in the frozen protocol"):
        store.record_cell_outcome(path, key(plan[0]), **non_evaluable_outcome())
    assert path.read_bytes() == before, "a refused outcome must not change the persisted checkpoint"
    assert store.read_checkpoint(path)["cell_ledger"][0]["status"] == "NOT_RUN"


def test_declared_non_evaluable_reason_is_accepted_and_survives_a_reread(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows(protocol=BOUNDARY_PROTOCOL, mode="cell")
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    store.record_cell_outcome(path, key(plan[0]), **non_evaluable_outcome())
    assert store.read_checkpoint(path)["cell_ledger"][0]["reason_code"] == "SUPPORT_BOUNDARY_MODE"
    # A reason outside the declared set is refused even though the generic vocabulary knows it.
    store.mark_cell_started(path, key(plan[1]), T0)
    with pytest.raises(ValueError, match="not declared"):
        store.record_cell_outcome(path, key(plan[1]), **{**non_evaluable_outcome("NONFINITE_LIKELIHOOD"),
                                                         "audit_report_path": "cells/c1/audit_report.json"})


def test_cell_mode_plan_without_a_frozen_protocol_cannot_hold_non_evaluable(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows(mode="cell")
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    with pytest.raises(ValueError, match="no frozen NON_EVALUABLE protocol"):
        store.record_cell_outcome(path, key(plan[0]), **non_evaluable_outcome())


def test_legacy_plan_rows_without_a_protocol_keep_their_generic_vocabulary(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows()
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    store.record_cell_outcome(path, key(plan[0]), **non_evaluable_outcome())
    assert store.read_checkpoint(path)["cell_ledger"][0]["status"] == "NON_EVALUABLE"


def test_a_hand_edited_checkpoint_with_an_undeclared_reason_is_rejected_on_read(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows(protocol=CELL_PROTOCOL, mode="cell")
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    checkpoint = json.loads(path.read_text())
    checkpoint["cell_ledger"][0] = ledger_lib.set_cell_outcome(
        checkpoint["cell_ledger"][0], status="NON_EVALUABLE", audit_status="PASS",
        reason_code="SUPPORT_BOUNDARY_MODE", reason_detail="x", started_at=T0, completed_at=T1,
        audit_report_path="cells/c0/audit_report.json")
    path.write_text(json.dumps(checkpoint))
    with pytest.raises(ValueError, match="not declared"):
        store.read_checkpoint(path)


# ---------------------------------------------------------------------------------------------------
# Target 4: the single permitted exit from a terminal state is validated, atomic and traceable
# ---------------------------------------------------------------------------------------------------
def failed_checkpoint(tmp_path, protocol=BOUNDARY_PROTOCOL):
    path = tmp_path / "ck.json"
    plan = plan_rows(protocol=protocol, mode="cell")
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)
    store.record_cell_outcome(path, key(plan[0]), status="FAILED", audit_status="NOT_RUN",
                              reason_code="CHILD_PROCESS_ERROR", reason_detail="auditor process died",
                              completed_at=T1)
    return path, plan


def success_outcome(**overrides):
    return {"status": "SUCCESS", "audit_status": "PASS", "reason_code": "", "reason_detail": "",
            "completed_at": T2, "audit_report_path": "cells/c0/audit_report.json", **overrides}


def test_supersede_records_the_failure_in_history_and_keeps_the_first_start(tmp_path):
    path, plan = failed_checkpoint(tmp_path)
    store.supersede_failed_cell(path, key(plan[0]), success_outcome(), evidence={"source": "unit"})
    row = store.read_checkpoint(path)["cell_ledger"][0]
    assert row["status"] == "SUCCESS" and row["audit_status"] == "PASS"
    assert row["started_at"] == T0, "the first-start timestamp is immutable"
    [record] = row["history"]
    assert (record["status"], record["reason_code"], record["reason_detail"]) == (
        "FAILED", "CHILD_PROCESS_ERROR", "auditor process died")
    assert record["completed_at"] == T1 and record["superseded_at"] == T2


@pytest.mark.parametrize("outcome, message", [
    ({"status": "FAILED", "audit_status": "NOT_PASS", "reason_code": "CHILD_AUDIT_FAILED",
      "reason_detail": "x", "completed_at": T2}, "can only be superseded"),
    (success_outcome(audit_status="NOT_PASS"), "can only be superseded"),
    (success_outcome(audit_status="NOT_RUN"), "can only be superseded"),
    (success_outcome(completed_at="2025-12-31T00:00:00+00:00"), "completed_at cannot precede"),
    (success_outcome(audit_report_path=""), "requires audit_report_path"),
])
def test_supersede_requires_an_audited_terminal_outcome_and_changes_nothing_when_refused(tmp_path, outcome, message):
    path, plan = failed_checkpoint(tmp_path)
    before = path.read_bytes()
    with pytest.raises(ValueError, match=message):
        store.supersede_failed_cell(path, key(plan[0]), outcome, evidence={})
    assert path.read_bytes() == before


def test_only_a_failed_cell_can_be_superseded_and_terminal_cells_are_never_overwritten(tmp_path):
    path, plan = failed_checkpoint(tmp_path)
    store.supersede_failed_cell(path, key(plan[0]), success_outcome(), evidence={})
    with pytest.raises(ValueError, match="only a FAILED cell"):
        store.supersede_failed_cell(path, key(plan[0]), success_outcome(), evidence={})
    with pytest.raises(ValueError, match="cannot be overwritten"):
        store.record_cell_outcome(path, key(plan[0]), status="FAILED", audit_status="NOT_RUN",
                                  reason_code="CHILD_PROCESS_ERROR", reason_detail="late", completed_at=T3)
    with pytest.raises(ValueError, match="terminal outcome"):
        store.mark_cell_started(path, key(plan[0]), T3)


def test_a_superseding_non_evaluable_outcome_must_still_be_declared(tmp_path):
    path, plan = failed_checkpoint(tmp_path, protocol=CELL_PROTOCOL)
    with pytest.raises(ValueError, match="not declared"):
        store.supersede_failed_cell(path, key(plan[0]),
                                    {**non_evaluable_outcome(), "audit_report_path": "cells/c0/audit_report.json"},
                                    evidence={})


def test_interrupted_cells_are_finalised_with_the_right_reason_and_keep_their_start(tmp_path):
    path = tmp_path / "ck.json"
    plan = plan_rows(protocol=CELL_PROTOCOL, mode="cell")
    store.initialize_checkpoint(path, plan)
    store.mark_cell_started(path, key(plan[0]), T0)  # active when the run died
    store.finalize_interrupted_cells(path, "run died")
    rows = {r["cell_id"]: r for r in store.read_checkpoint(path)["cell_ledger"]}
    assert (rows["c0"]["reason_code"], rows["c0"]["started_at"]) == ("RUN_INTERRUPTED", T0)
    assert (rows["c1"]["reason_code"], rows["c1"]["started_at"]) == ("NOT_SCHEDULED", None)
    # A retry keeps the original start; the transition is allowed exactly once per interruption.
    store.mark_cell_started(path, key(plan[0]), T3)
    row = {r["cell_id"]: r for r in store.read_checkpoint(path)["cell_ledger"]}["c0"]
    assert row["started_at"] == T0 and row["reason_code"] == "RUN_NOT_STARTED"
    with pytest.raises(ValueError, match="already active"):
        store.mark_cell_started(path, key(plan[0]), T3)


# ---------------------------------------------------------------------------------------------------
# Journal: hash chain, torn tails, tampering
# ---------------------------------------------------------------------------------------------------
def test_attempt_log_chain_detects_edits_deletions_and_reordering(tmp_path):
    log = tmp_path / "attempts.jsonl"
    for i in range(6):
        store.append_attempt_event(log, cell_id=f"c{i % 2}", event="attempt_started", attempt=1,
                                   timestamp=T0, note=i)
    assert len(store.read_attempt_log(log)) == 6
    lines = log.read_text().splitlines()
    for label, mutated in {
        "edit": [lines[0], lines[1].replace('"note":1', '"note":9'), *lines[2:]],
        "delete": [*lines[:2], *lines[3:]],
        "reorder": [lines[1], lines[0], *lines[2:]],
        "truncate_head": lines[1:],
    }.items():
        log.write_text("\n".join(mutated) + "\n")
        with pytest.raises(ValueError, match="attempt log"):
            store.read_attempt_log(log)
        assert label


def test_attempt_log_torn_tail_is_ignored_by_readers_and_repaired_by_the_next_append(tmp_path):
    log = tmp_path / "attempts.jsonl"
    for i in range(3):
        store.append_attempt_event(log, cell_id="c0", event="attempt_started", attempt=1, timestamp=T0)
    with log.open("ab") as stream:
        stream.write(b'{"seq":3,"prev_sha256":"abc","cell_id":"c0","ev')  # crash mid-append
    assert len(store.read_attempt_log(log)) == 3
    store.append_attempt_event(log, cell_id="c0", event="committed", attempt=1, timestamp=T1)
    entries = store.read_attempt_log(log)
    assert [e["seq"] for e in entries] == [0, 1, 2, 3] and entries[-1]["event"] == "committed"


# ---------------------------------------------------------------------------------------------------
# Real multi-process tests: run lock, stale lease, concurrent checkpoint transactions
# ---------------------------------------------------------------------------------------------------
def run_py(code: str, *args, timeout=60):
    env = dict(os.environ, PYTHONPATH=REPO_SRC)
    return subprocess.run([sys.executable, "-c", code, *args], capture_output=True, text=True, env=env,
                          timeout=timeout)


def test_run_lock_excludes_a_second_live_process_and_is_released_when_the_holder_is_killed(tmp_path):
    lock = tmp_path / ".run.lock"
    holder = subprocess.Popen(
        [sys.executable, "-c",
         "import sys,time\n"
         "from dark_siren_robustness.cell_ledger_store import exclusive_run_lock\n"
         "with exclusive_run_lock(sys.argv[1]):\n"
         "    print('locked', flush=True); time.sleep(120)\n", str(lock)],
        stdout=subprocess.PIPE, text=True, env=dict(os.environ, PYTHONPATH=REPO_SRC))
    try:
        assert holder.stdout.readline().strip() == "locked"
        with pytest.raises(store.RunLockError, match="another runner"):
            with store.exclusive_run_lock(lock):
                pass
        holder.kill()  # SIGKILL: no cleanup code runs, so this is a genuinely stale lease
        holder.wait(timeout=10)
        with store.exclusive_run_lock(lock):  # the OS released the lease with the process
            pass
    finally:
        if holder.poll() is None:
            holder.kill()


CONCURRENT_WORKER = """
import sys
from dark_siren_robustness import cell_ledger_store as s
path, worker, n_workers, n_cells = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
for i in range(worker, n_cells, n_workers):
    key = (0, 1.0, 60, f"arm{i}")
    s.mark_cell_started(path, key, "2026-01-01T00:00:00+00:00")
    s.append_attempt_event(path + ".attempts", cell_id=f"c{i}", event="attempt_started", attempt=1,
                           timestamp="2026-01-01T00:00:00+00:00")
    s.record_cell_outcome(path, key, status="SUCCESS", audit_status="PASS", reason_code="", reason_detail="",
                          completed_at="2026-01-01T00:00:05+00:00",
                          audit_report_path=f"cells/c{i}/audit_report.json")
"""


def test_four_processes_updating_one_checkpoint_lose_no_update_and_keep_both_files_valid(tmp_path):
    n_cells, n_workers = 40, 4
    path = tmp_path / "ck.json"
    store.initialize_checkpoint(path, plan_rows(n_cells, protocol=CELL_PROTOCOL, mode="cell"))
    env = dict(os.environ, PYTHONPATH=REPO_SRC)
    procs = [subprocess.Popen([sys.executable, "-c", CONCURRENT_WORKER, str(path), str(w), str(n_workers),
                               str(n_cells)], stderr=subprocess.PIPE, text=True, env=env)
             for w in range(n_workers)]
    for proc in procs:
        _, err = proc.communicate(timeout=120)
        assert proc.returncode == 0, err[-2000:]
    checkpoint = store.read_checkpoint(path)
    assert {r["status"] for r in checkpoint["cell_ledger"]} == {"SUCCESS"}
    entries = store.read_attempt_log(Path(str(path) + ".attempts"))
    assert len(entries) == n_cells and [e["seq"] for e in entries] == list(range(n_cells))


def test_a_process_killed_mid_write_never_leaves_a_partial_checkpoint(tmp_path):
    """SIGKILL a process that rewrites the checkpoint in a loop; the file must always parse and validate."""
    path = tmp_path / "ck.json"
    store.initialize_checkpoint(path, plan_rows(60, protocol=CELL_PROTOCOL, mode="cell"))
    code = ("import sys\nfrom dark_siren_robustness import cell_ledger_store as s\n"
            "i=0\nwhile True:\n"
            "    key=(0,1.0,60,f'arm{i%60}')\n"
            "    try:\n"
            "        s.mark_cell_started(sys.argv[1],key,'2026-01-01T00:00:00+00:00')\n"
            "    except ValueError:\n"
            "        pass\n"
            "    i+=1\n")
    victim = subprocess.Popen([sys.executable, "-c", code, str(path)], env=dict(os.environ, PYTHONPATH=REPO_SRC),
                              stderr=subprocess.DEVNULL)
    time.sleep(1.5)
    victim.kill()
    victim.wait(timeout=10)
    checkpoint = store.read_checkpoint(path)  # validates plan hash and every lifecycle invariant
    assert len(checkpoint["cell_ledger"]) == 60
    leftovers = list(tmp_path.glob(".ck.json.*.tmp"))
    assert len(leftovers) <= 1, "at most the single in-flight temp file of the killed writer may remain"
