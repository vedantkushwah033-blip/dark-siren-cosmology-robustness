"""Crash-safe scheduler for independent per-cell worker and auditor subprocesses.

Every planned ``(replicate, gamma, validation_size, arm)`` cell is executed by
its own worker subprocess and verified by a separate auditor subprocess. A
verified cell is committed by an atomic directory rename and then recorded in
the lifecycle ledger in one checkpoint transaction. No cell reads another
cell's output, so one cell's failure cannot invalidate any other cell.

Commit protocol (each arrow is a crash-injection boundary)::

    worker -> auditor -> before_rename -> rename -> after_rename
           -> ledger record -> after_record -> 'committed' log event

Recovery re-derives the truth from disk: a verified committed bundle whose
ledger row is still NOT_RUN is adopted (after re-auditing it); anything else is
quarantined, never deleted. Only the scheduler (never a worker) writes to
``cells/``, so a stale worker from a killed run cannot corrupt committed state.

Exit codes. Worker: 0 ok, 4 deterministic error (never retried), 5 transient
error (retried), 6 data-integrity error. Auditor: 0 PASS, 3 audit failure
(never retried), 5 transient error (retried).
"""
from __future__ import annotations

import json
import os
import random
import shutil
import signal
import subprocess
import sys
import threading
import time
import uuid
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_EXCEPTION
from contextlib import contextmanager
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Mapping

from .cell_execution import (
    NonEvaluableProtocol,
    canonical_sha256,
    fault_declaration,
    inputs_directory_name,
    maybe_inject_fault,
    require_fault_injection_opt_in,
    sha256_file,
)
from .cell_ledger_store import (
    append_attempt_event,
    exclusive_run_lock,
    finalize_interrupted_cells,
    mark_cell_started,
    read_attempt_log,
    read_checkpoint,
    record_cell_outcomes,
    supersede_failed_cell,
)

WORKER_OK, WORKER_DETERMINISTIC, WORKER_TRANSIENT, WORKER_INTEGRITY = 0, 4, 5, 6
AUDITOR_PASS, AUDITOR_FAIL, AUDITOR_TRANSIENT = 0, 3, 5
TERMINAL_SCIENTIFIC = frozenset({"SUCCESS", "NON_EVALUABLE"})


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


@dataclass(frozen=True)
class SchedulerConfig:
    worker_script: Path
    auditor_script: Path
    workers: int = 1
    max_attempts: int = 3
    cell_timeout: float = 3600.0
    audit_timeout: float = 3600.0
    retry_backoff: float = 0.5
    shuffle_seed: int | None = None
    # TEST ONLY. Default False: a scheduler refuses to start while any DSR_TEST_* control is present in the
    # environment. When True, the controls are journaled (``fault_injection_enabled``), workers are told so
    # explicitly, and the per-cell auditor accepts cells that were produced under fault injection.
    allow_fault_injection: bool = False

    def __post_init__(self):
        if self.workers < 1 or self.max_attempts < 1:
            raise ValueError("workers and max_attempts must be >= 1")
        if self.cell_timeout <= 0 or self.audit_timeout <= 0 or self.retry_backoff < 0:
            raise ValueError("timeouts must be positive and the backoff non-negative")


@dataclass
class _Outcome:
    ok: bool
    directory: Path | None = None
    reason_code: str = "CHILD_PROCESS_ERROR"
    audit_status: str = "NOT_RUN"
    detail: str = ""
    retryable: bool = False


def _kill_process_tree(proc: subprocess.Popen) -> None:
    try:
        if os.name == "nt":
            proc.kill()
        else:
            os.killpg(proc.pid, signal.SIGKILL)
    except (ProcessLookupError, PermissionError):
        pass


class RecoveryIntegrityError(RuntimeError):
    """A cell recorded as complete has lost, or corrupted, its committed bundle.

    Recovery never rewrites a SUCCESS or NON_EVALUABLE record on its own: the
    operator must inspect the loss. Nothing is deleted, adopted or overwritten.
    """


@contextmanager
def graceful_termination():
    """Turn SIGTERM into KeyboardInterrupt (main thread only) for the duration of a run.

    An orderly stop (``kill``, a service manager, scheduler preemption) then accounts for every active cell
    exactly as Ctrl-C does: workers are killed, started cells become RUN_INTERRUPTED and unscheduled cells
    NOT_SCHEDULED. SIGKILL and power loss remain covered by crash recovery. A SIGTERM that the launcher
    chose to ignore stays ignored, and SIGINT is left entirely to the interpreter.
    """
    if threading.current_thread() is not threading.main_thread() or not hasattr(signal, "SIGTERM"):
        yield
        return
    previous = signal.getsignal(signal.SIGTERM)
    if previous is signal.SIG_IGN:
        yield
        return

    def handler(signum, frame):
        raise KeyboardInterrupt(f"terminated by signal {signum}")
    signal.signal(signal.SIGTERM, handler)
    try:
        yield
    finally:
        signal.signal(signal.SIGTERM, previous)


class RunAborted(BaseException):
    """Raised inside worker threads when the run is being torn down.

    Deliberately a BaseException so the per-cell ``except Exception`` retry logic
    cannot mistake an aborted run for a cell failure: aborted cells stay NOT_RUN.
    """


def cell_key(row: Mapping) -> tuple:
    return (row["replicate"], row["gamma"], row["validation_size"], row["arm"])


def fault_key(row: Mapping) -> dict:
    return {f: row[f] for f in ("replicate", "gamma", "validation_size", "arm")}


class CellScheduler:
    def __init__(self, root: Path, config: SchedulerConfig):
        self.root = Path(root).resolve()
        self.config = config
        self.checkpoint = self.root / "cell_lifecycle_checkpoint.json"
        self.attempt_log = self.root / "attempt_log.jsonl"
        self.cells_dir = self.root / "cells"
        self.staging_dir = self.root / ".staging"
        self.quarantine_dir = self.root / "quarantine"
        self.logs_dir = self.root / "logs"
        self._live: set[subprocess.Popen] = set()
        self._live_lock = threading.Lock()
        self._abort = threading.Event()

    # ------------------------------------------------------------------ utils
    def _log(self, row: Mapping, event: str, attempt: int, **detail) -> None:
        append_attempt_event(self.attempt_log, cell_id=str(row["cell_id"]), event=event,
                             attempt=attempt, timestamp=utc_now(), **detail)

    def inputs_dir(self, row: Mapping) -> Path:
        return self.root / "inputs" / inputs_directory_name(row["replicate"], row["gamma"])

    def cell_dir(self, row: Mapping) -> Path:
        return self.cells_dir / str(row["cell_id"])

    def _spawn(self, command: list[str], timeout: float, log_name: str):
        if self._abort.is_set():
            raise RunAborted()
        env = dict(os.environ)
        source_root = str(Path(__file__).resolve().parents[1])
        env["PYTHONPATH"] = source_root + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        proc = subprocess.Popen(command, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True,
                                env=env, start_new_session=(os.name != "nt"))
        with self._live_lock:
            self._live.add(proc)
        if self._abort.is_set():
            _kill_process_tree(proc)
        timed_out = False
        try:
            try:
                stdout, stderr = proc.communicate(timeout=timeout)
            except subprocess.TimeoutExpired:
                _kill_process_tree(proc)
                stdout, stderr = proc.communicate()
                timed_out = True
        finally:
            with self._live_lock:
                self._live.discard(proc)
        if self._abort.is_set():
            raise RunAborted()
        self.logs_dir.mkdir(parents=True, exist_ok=True)
        (self.logs_dir / f"{log_name}.txt").write_text(
            f"$ {' '.join(command)}\nexit={proc.returncode} timed_out={timed_out}\n"
            f"--- stdout ---\n{stdout}\n--- stderr ---\n{stderr}\n", encoding="utf-8")
        return proc.returncode, stdout, stderr, timed_out

    def kill_live_children(self) -> None:
        with self._live_lock:
            for proc in list(self._live):
                _kill_process_tree(proc)

    # --------------------------------------------------------------- one cell
    def _worker_command(self, row: Mapping, directory: Path, attempt: int) -> list[str]:
        return [sys.executable, str(self.config.worker_script),
                "--checkpoint", str(self.checkpoint), "--cell-id", str(row["cell_id"]),
                "--inputs-dir", str(self.inputs_dir(row)), "--output-dir", str(directory),
                "--attempt", str(attempt)] + (["--allow-fault-injection"] if self.config.allow_fault_injection else [])

    def _auditor_command(self, row: Mapping, directory: Path, report: Path) -> list[str]:
        return [sys.executable, str(self.config.auditor_script),
                "--checkpoint", str(self.checkpoint), "--cell-id", str(row["cell_id"]),
                "--inputs-dir", str(self.inputs_dir(row)), "--cell-dir", str(directory),
                "--output", str(report)] + (["--allow-fault-injection"] if self.config.allow_fault_injection else [])

    def _audit(self, row: Mapping, directory: Path, report: Path, log_name: str):
        return self._spawn(self._auditor_command(row, directory, report),
                           self.config.audit_timeout, log_name)

    @staticmethod
    def _tail(text: str, limit: int = 2500) -> str:
        return text[-limit:]

    def _attempt(self, row: Mapping, attempt: int) -> _Outcome:
        cell_id = str(row["cell_id"])
        directory = self.staging_dir / f"{cell_id}.a{attempt}.{uuid.uuid4().hex[:8]}"
        code, _, stderr, timed_out = self._spawn(
            self._worker_command(row, directory, attempt), self.config.cell_timeout,
            f"{cell_id}.a{attempt}.worker")
        if timed_out:
            shutil.rmtree(directory, ignore_errors=True)
            return _Outcome(False, detail=f"worker timed out after {self.config.cell_timeout}s",
                            retryable=True)
        if code == WORKER_DETERMINISTIC:
            shutil.rmtree(directory, ignore_errors=True)
            return _Outcome(False, detail=self._tail(stderr), retryable=False)
        if code == WORKER_INTEGRITY:
            shutil.rmtree(directory, ignore_errors=True)
            return _Outcome(False, reason_code="DATA_INTEGRITY_FAILURE",
                            detail=self._tail(stderr), retryable=False)
        if code != WORKER_OK:  # transient error, or killed by a signal / OOM
            shutil.rmtree(directory, ignore_errors=True)
            return _Outcome(False, detail=f"worker exit {code}: {self._tail(stderr)}", retryable=True)
        report = directory / "audit_report.json"
        code, _, stderr, timed_out = self._audit(row, directory, report, f"{cell_id}.a{attempt}.audit")
        keep = attempt == self.config.max_attempts  # last chance: preserve the unaudited bundle as evidence
        if timed_out:
            self._discard_or_keep(directory, keep, row, attempt, "auditor timed out")
            return _Outcome(False, detail="auditor timed out (bundle preserved for replay)" if keep
                            else "auditor timed out", retryable=True)
        if code == AUDITOR_FAIL:
            kept = self._quarantine(directory, f"{cell_id}.audit_failed.a{attempt}",
                                    "independent audit failed", row, attempt)
            return _Outcome(False, reason_code="CHILD_AUDIT_FAILED", audit_status="NOT_PASS",
                            detail=f"{self._tail(stderr)} (evidence: {kept.name})", retryable=False)
        if code != AUDITOR_PASS:
            self._discard_or_keep(directory, keep, row, attempt, f"auditor exit {code}")
            return _Outcome(False, detail=f"auditor process failed, exit {code}: {self._tail(stderr)}",
                            retryable=True)
        return _Outcome(True, directory=directory)

    def _discard_or_keep(self, directory: Path, keep: bool, row: Mapping, attempt: int, reason: str) -> None:
        """A computed bundle whose auditor *process* failed is evidence, not garbage, on the last attempt."""
        if keep and directory.is_dir():
            self._quarantine(directory, f"{row['cell_id']}.unaudited.a{attempt}", reason, row, attempt)
        else:
            shutil.rmtree(directory, ignore_errors=True)

    def _quarantine(self, path: Path, name: str, reason: str, row: Mapping | None, attempt: int) -> Path:
        self.quarantine_dir.mkdir(parents=True, exist_ok=True)
        target = self.quarantine_dir / f"{name}.{uuid.uuid4().hex[:6]}"
        os.rename(path, target)
        if row is not None:
            self._log(row, "quarantined", attempt, reason=reason, quarantined_as=target.name)
        else:
            append_attempt_event(self.attempt_log, cell_id=name, event="quarantined", attempt=0,
                                 timestamp=utc_now(), reason=reason, quarantined_as=target.name)
        return target

    def _fsync_dir(self, path: Path) -> None:
        if os.name != "nt":
            fd = os.open(path, os.O_RDONLY)
            try:
                os.fsync(fd)
            finally:
                os.close(fd)

    def _commit(self, row: Mapping, attempt: int, staged: Path) -> None:
        """Atomically publish a verified bundle, then record it in the ledger."""
        key = fault_key(row)
        result = json.loads((staged / "cell_result.json").read_text(encoding="utf-8"))
        self.cells_dir.mkdir(parents=True, exist_ok=True)
        maybe_inject_fault("before_rename", key, attempt)
        os.rename(staged, self.cell_dir(row))  # fails if the target already exists
        self._fsync_dir(self.cells_dir)
        maybe_inject_fault("after_rename", key, attempt)
        self._record_success(row, result, completed_at=utc_now())
        maybe_inject_fault("after_record", key, attempt)
        self._log(row, "committed", attempt, status=result["status"])

    def _record_success(self, row: Mapping, result: Mapping, completed_at: str) -> None:
        outcome = {"status": result["status"], "audit_status": "PASS",
                   "reason_code": result["reason_code"], "reason_detail": result["reason_detail"],
                   "completed_at": completed_at,
                   "audit_report_path": f"cells/{row['cell_id']}/audit_report.json"}
        if self._ledger_row(row)["status"] == "FAILED":
            # Repair of a stale FAILED record: allowed only with a freshly audited bundle, and the
            # superseded failure stays in the row's history and in the attempt log.
            supersede_failed_cell(self.checkpoint, cell_key(row), outcome,
                                  evidence={"source": "independent_replay_or_recovery"})
            self._log(row, "recovered_after_failure", 0, new_status=result["status"])
            return
        record_cell_outcomes(self.checkpoint, [{"key": cell_key(row), "outcome": outcome}])

    def _ledger_row(self, row: Mapping) -> dict:
        for entry in read_checkpoint(self.checkpoint)["cell_ledger"]:
            if entry["cell_id"] == row["cell_id"]:
                return entry
        raise KeyError(row["cell_id"])

    def _record_failure(self, row: Mapping, attempt: int, outcome: _Outcome) -> None:
        if self._ledger_row(row)["status"] != "NOT_RUN":
            return  # already terminal (for example committed before a later error): never overwrite
        committed = self.cell_dir(row)
        if committed.exists():  # a FAILED cell must not own a committed bundle
            self._quarantine(committed, f"{row['cell_id']}.failed_commit", "failed after commit", row, attempt)
        detail = (outcome.detail or "failure")[:4000]
        self._log(row, "attempt_failed", attempt, reason_code=outcome.reason_code,
                  retryable=False, terminal=True, detail=detail[:500])
        record_cell_outcomes(self.checkpoint, [{"key": cell_key(row), "outcome": {
            "status": "FAILED", "audit_status": outcome.audit_status,
            "reason_code": outcome.reason_code, "reason_detail": detail,
            "completed_at": utc_now()}}])

    def _run_cell(self, row: Mapping) -> str:
        if self._ledger_row(row)["status"] != "NOT_RUN":
            return "skipped"
        resumed = self._ledger_row(row).get("reason_code") == "RUN_INTERRUPTED"
        mark_cell_started(self.checkpoint, cell_key(row), utc_now())
        outcome = _Outcome(False, detail="no attempt made")
        for attempt in range(1, self.config.max_attempts + 1):
            if self.cell_dir(row).exists() and self._adopt(row, attempt, source="leftover_bundle"):
                return "adopted"
            self._log(row, "attempt_started", attempt, resumed_from_interrupted=bool(resumed and attempt == 1))
            try:
                outcome = self._attempt(row, attempt)
                if outcome.ok:
                    self._commit(row, attempt, outcome.directory)
                    return "committed"
            except Exception as exc:  # infrastructure failure in this cell's own pipeline
                outcome = _Outcome(False, detail=f"{type(exc).__name__}: {exc}", retryable=True)
            if not outcome.retryable or attempt == self.config.max_attempts:
                self._record_failure(row, attempt, outcome)
                return "failed"
            self._log(row, "attempt_failed", attempt, reason_code=outcome.reason_code,
                      retryable=True, terminal=False, detail=outcome.detail[:500])
            self._log(row, "retry_scheduled", attempt + 1)
            if self._abort.wait(self.config.retry_backoff * (2 ** (attempt - 1))):
                raise RunAborted()
        self._record_failure(row, self.config.max_attempts, outcome)
        return "failed"

    # --------------------------------------------------------------- recovery
    def verify_committed(self, row: Mapping, directory: Path) -> tuple[bool, str, dict | None]:
        """Cheap structural checks plus a fresh run of the independent auditor."""
        try:
            result = json.loads((directory / "cell_result.json").read_text(encoding="utf-8"))
            if result.get("cell_id") != row["cell_id"]:
                return False, "cell id mismatch", None
            if result.get("plan_cell_sha256") != canonical_sha256(dict(row)):
                return False, "plan row hash mismatch", None
            if result.get("inputs_sha256") != row["shared_inputs_sha256"]:
                return False, "inputs hash mismatch", None
            for name, meta in result.get("files", {}).items():
                path = directory / name
                if not path.is_file() or sha256_file(path) != meta["sha256"]:
                    return False, f"file hash mismatch: {name}", None
            if not (directory / "audit_report.json").is_file():
                return False, "missing audit report", None
        except (OSError, ValueError, KeyError) as exc:
            return False, f"unreadable bundle: {exc}", None
        scratch = self.staging_dir / f"verify.{uuid.uuid4().hex[:8]}.json"
        code, _, stderr, _ = self._audit(row, directory, scratch, f"{row['cell_id']}.verify")
        scratch.unlink(missing_ok=True)
        if code != AUDITOR_PASS:
            return False, f"re-audit failed (exit {code}): {self._tail(stderr, 400)}", None
        return True, "", result

    def _terminal_bundle_problem(self, row: Mapping) -> str:
        """Structural integrity of a completed cell's bundle (the full re-audit is the auditor's job)."""
        directory = self.cell_dir(row)
        if not directory.is_dir():
            return "committed bundle is missing"
        try:
            result_path = directory / "cell_result.json"
            result = json.loads(result_path.read_text(encoding="utf-8"))
            report = json.loads((directory / "audit_report.json").read_text(encoding="utf-8"))
            if result.get("cell_id") != row["cell_id"] or result.get("plan_cell_sha256") != canonical_sha256(dict(row)):
                return "cell result does not belong to this plan row"
            if report.get("status") != "PASS" or report.get("cell_result_sha256") != sha256_file(result_path):
                return "audit report does not bind the committed result"
            for name, meta in result.get("files", {}).items():
                if not (directory / name).is_file() or sha256_file(directory / name) != meta["sha256"]:
                    return f"{name} does not match its recorded hash"
        except (OSError, ValueError, KeyError) as exc:
            return f"bundle unreadable: {exc}"
        return ""

    def _adopt(self, row: Mapping, attempt: int, source: str) -> bool:
        directory = self.cell_dir(row)
        ok, detail, result = self.verify_committed(row, directory)
        if not ok:
            self._quarantine(directory, f"{row['cell_id']}.unverified", detail, row, attempt)
            return False
        ledger = self._ledger_row(row)
        if ledger["status"] in {"NOT_RUN", "FAILED"}:
            if ledger["status"] == "NOT_RUN" and not ledger.get("started_at"):
                mark_cell_started(self.checkpoint, cell_key(row), utc_now())
            self._record_success(row, result, completed_at=utc_now())
        self._log(row, "adopted", attempt, source=source, status=result["status"])
        return True

    def recover(self) -> dict:
        """Clean temp state, finalize interrupted cells and adopt or quarantine bundles."""
        report = {"stale_temp_files": 0, "adopted": [], "quarantined": [], "witnessed": []}
        for stale in self.root.glob(".cell_lifecycle_checkpoint.json.*.tmp"):
            stale.unlink(missing_ok=True)
            report["stale_temp_files"] += 1
        shutil.rmtree(self.staging_dir, ignore_errors=True)
        self.staging_dir.mkdir(parents=True, exist_ok=True)
        finalize_interrupted_cells(self.checkpoint, "Recovered at runner startup before retry.")
        checkpoint = read_checkpoint(self.checkpoint)
        plan = {row["cell_id"]: row for row in checkpoint["planned_cells"]}
        ledger = {row["cell_id"]: row for row in checkpoint["cell_ledger"]}
        if self.cells_dir.is_dir():
            for directory in sorted(p for p in self.cells_dir.iterdir()):
                cell_id = directory.name
                row = plan.get(cell_id)
                if row is None or not directory.is_dir():
                    target = self._quarantine(directory, f"{cell_id}.unplanned", "not a planned cell", None, 0)
                    report["quarantined"].append(target.name)
                elif ledger[cell_id]["status"] in {"NOT_RUN", "FAILED"}:
                    # NOT_RUN: crash between rename and ledger record. FAILED: stale terminal metadata
                    # next to a bundle. Either way the bundle is re-audited from scratch before adoption.
                    if self._adopt(row, 0, source="recovery_" + ledger[cell_id]["status"].lower()):
                        report["adopted"].append(cell_id)
                    else:
                        report["quarantined"].append(cell_id)
        ledger = {row["cell_id"]: row for row in read_checkpoint(self.checkpoint)["cell_ledger"]}
        damaged = {}
        for cell_id, entry in ledger.items():
            if entry["status"] in TERMINAL_SCIENTIFIC:
                problem = self._terminal_bundle_problem(plan[cell_id])
                if problem:
                    damaged[cell_id] = problem
        if damaged:
            raise RecoveryIntegrityError(
                f"{len(damaged)} completed cell(s) have a missing or corrupted committed bundle; "
                "refusing to resume or rewrite them: "
                + "; ".join(f"{cid}: {why}" for cid, why in sorted(damaged.items())[:5]))
        logged = {entry["cell_id"] for entry in read_attempt_log(self.attempt_log)
                  if entry["event"] in {"committed", "adopted"}}
        for cell_id, entry in ledger.items():
            if entry["status"] in TERMINAL_SCIENTIFIC and cell_id not in logged:
                self._log(plan[cell_id], "adopted", 0, source="ledger_terminal_without_commit_event",
                          status=entry["status"])
                report["witnessed"].append(cell_id)
        interrupted = sorted(cid for cid, entry in ledger.items()
                             if entry["status"] == "NOT_RUN" and entry["reason_code"] == "RUN_INTERRUPTED")
        append_attempt_event(self.attempt_log, cell_id="__run__", event="run_recovered", attempt=0,
                             timestamp=utc_now(), interrupted_cells=interrupted,
                             adopted=sorted(report["adopted"]), quarantined=sorted(report["quarantined"]),
                             stale_temp_files=report["stale_temp_files"], witnessed=sorted(report["witnessed"]))
        return report

    # -------------------------------------------------------------------- run
    def pending_rows(self) -> list[dict]:
        checkpoint = read_checkpoint(self.checkpoint)
        plan = {row["cell_id"]: row for row in checkpoint["planned_cells"]}
        rows = [plan[r["cell_id"]] for r in checkpoint["cell_ledger"] if r["status"] == "NOT_RUN"]
        if self.config.shuffle_seed is not None:
            random.Random(self.config.shuffle_seed).shuffle(rows)
        return rows

    def run(self, *, resume: bool = False, replay_failed: bool = False) -> dict:
        """Execute every unfinished cell; safe to call again after any interruption.

        ``replay_failed`` (resume only) afterwards re-executes FAILED cells; a freshly audited
        bundle supersedes the failure record with its history.
        """
        if replay_failed and not resume:
            raise ValueError("replaying failed cells requires resuming an existing run")
        # Before anything is created or touched: stray test-only controls must never steer a real run.
        require_fault_injection_opt_in(self.config.allow_fault_injection, context="scheduler")
        self.root.mkdir(parents=True, exist_ok=True)
        counts = {"committed": 0, "adopted": 0, "failed": 0, "skipped": 0}
        replay = None
        self._abort.clear()
        with graceful_termination(), exclusive_run_lock(self.root / ".run.lock"):
            report = self.recover() if resume else self._fresh_start()
            self._journal_fault_injection()
            pending = self.pending_rows()
            executor = ThreadPoolExecutor(max_workers=self.config.workers)
            futures = [executor.submit(self._run_cell, row) for row in pending]
            try:
                done, not_done = wait(futures, return_when=FIRST_EXCEPTION)
                failure = next((f.exception() for f in done
                                if not f.cancelled() and f.exception() is not None), None)
                if failure is not None:
                    self._abort.set()
                    self.kill_live_children()
                    for future in not_done:
                        future.cancel()
                    raise failure
                for future in futures:
                    counts[future.result()] += 1
                if replay_failed:
                    replay = self._replay_failed_locked(None)
            except BaseException:
                self._abort.set()
                self.kill_live_children()
                raise
            finally:
                executor.shutdown(wait=True, cancel_futures=True)
                self.kill_live_children()
                if any(r["status"] == "NOT_RUN" for r in read_checkpoint(self.checkpoint)["cell_ledger"]):
                    finalize_interrupted_cells(self.checkpoint, "Run ended before this cell completed.")
        return {"recovery": report, "executed": counts, "pending": len(pending), "replay": replay}

    def replay_failed(self, cell_ids=None) -> dict:
        """Re-execute FAILED cells; a freshly audited bundle supersedes the failure with full history.

        Deterministic failures fail again and stay FAILED. Never touches committed cells, never
        overwrites artifacts, and DATA_INTEGRITY_FAILURE cells are not replayed.
        """
        require_fault_injection_opt_in(self.config.allow_fault_injection, context="scheduler")
        self.root.mkdir(parents=True, exist_ok=True)
        self._abort.clear()
        with exclusive_run_lock(self.root / ".run.lock"):
            self.recover()
            self._journal_fault_injection()
            return self._replay_failed_locked(cell_ids)

    def _journal_fault_injection(self) -> None:
        """Leave a permanent trace whenever test-only controls were active, even for commit-stage faults
        (which never change a computed number and so are not flagged inside any cell artifact)."""
        declaration = fault_declaration()
        if declaration is not None:
            append_attempt_event(self.attempt_log, cell_id="__run__", event="fault_injection_enabled",
                                 attempt=0, timestamp=utc_now(), **declaration)

    def _replay_failed_locked(self, cell_ids) -> dict:
        summary = {"recovered": [], "still_failed": []}
        checkpoint = read_checkpoint(self.checkpoint)
        plan = {r["cell_id"]: r for r in checkpoint["planned_cells"]}
        wanted = None if cell_ids is None else set(cell_ids)
        for entry in checkpoint["cell_ledger"]:
            if entry["status"] != "FAILED" or entry["reason_code"] == "DATA_INTEGRITY_FAILURE":
                continue
            if wanted is not None and entry["cell_id"] not in wanted:
                continue
            row = plan[entry["cell_id"]]
            for attempt in range(1, self.config.max_attempts + 1):
                self._log(row, "attempt_started", attempt, replay=True)
                outcome = self._attempt(row, attempt)
                if outcome.ok:
                    self._commit(row, attempt, outcome.directory)
                    summary["recovered"].append(row["cell_id"])
                    break
                self._log(row, "attempt_failed", attempt, reason_code=outcome.reason_code,
                          retryable=outcome.retryable, terminal=not outcome.retryable, replay=True,
                          detail=outcome.detail[:500])
                if not outcome.retryable:
                    break
            if row["cell_id"] not in summary["recovered"]:
                summary["still_failed"].append(row["cell_id"])
        return summary

    def _fresh_start(self) -> dict:
        shutil.rmtree(self.staging_dir, ignore_errors=True)
        self.staging_dir.mkdir(parents=True, exist_ok=True)
        return {"stale_temp_files": 0, "adopted": [], "quarantined": [], "witnessed": []}
