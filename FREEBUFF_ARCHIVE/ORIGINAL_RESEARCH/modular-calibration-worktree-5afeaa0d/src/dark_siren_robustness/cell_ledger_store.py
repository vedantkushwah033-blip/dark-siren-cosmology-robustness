"""Atomic, restart-aware persistence for the cell lifecycle ledger.

The plan and ledger share one checkpoint file so a process interruption cannot
leave a newly-created plan without its matching initial NOT_RUN ledger.
"""
from __future__ import annotations

import hashlib
import json
import os
import tempfile
import threading
from contextlib import contextmanager
from pathlib import Path
from typing import Iterable, Mapping

from .lifecycle_ledger import (
    atomic_write_json,
    initial_ledger,
    set_cell_outcome,
    validate_ledger,
)

SCHEMA_VERSION = 1
_LOCAL_CHECKPOINT_LOCK = threading.RLock()


def _canonical_hash(value) -> str:
    payload = json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(payload.encode("utf-8")).hexdigest()


def _cell_key(row: Mapping) -> tuple:
    return (row["replicate"], row["gamma"], row["validation_size"], row["arm"])


@contextmanager
def _checkpoint_lock(path: str | Path):
    """Serialize checkpoint read/modify/write transactions across processes.

    The advisory lock is held on a stable sidecar inode (not the atomically
    replaced checkpoint inode), and is automatically released if a process exits.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    lock_path = target.with_name(target.name + ".lock")
    # A process-local lock also serializes threads on Windows, where
    # byte-range locks are process-scoped. The OS lock handles other processes.
    with _LOCAL_CHECKPOINT_LOCK:
        if os.name == "nt":
            import msvcrt

            with lock_path.open("a+b") as lock_stream:
                lock_stream.seek(0, os.SEEK_END)
                if lock_stream.tell() == 0:
                    lock_stream.write(b"0")
                    lock_stream.flush()
                lock_stream.seek(0)
                msvcrt.locking(lock_stream.fileno(), msvcrt.LK_LOCK, 1)
                try:
                    yield
                finally:
                    lock_stream.seek(0)
                    msvcrt.locking(lock_stream.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            with lock_path.open("a", encoding="utf-8") as lock_stream:
                fcntl.flock(lock_stream.fileno(), fcntl.LOCK_EX)
                try:
                    yield
                finally:
                    fcntl.flock(lock_stream.fileno(), fcntl.LOCK_UN)


def _atomic_create_json(path: str | Path, value) -> None:
    """Atomically create a JSON file without replacing an existing run checkpoint."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    payload = json.dumps(value, indent=2, sort_keys=True) + "\n"
    fd, temporary = tempfile.mkstemp(
        prefix=f".{target.name}.", suffix=".tmp", dir=target.parent
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="") as stream:
            stream.write(payload)
            stream.flush()
            os.fsync(stream.fileno())
        # A hard link is an atomic no-replace operation on the same filesystem.
        os.link(temporary, target)
        os.unlink(temporary)
        if os.name != "nt":
            directory_fd = os.open(target.parent, os.O_RDONLY)
            try:
                os.fsync(directory_fd)
            finally:
                os.close(directory_fd)
    except BaseException:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass
        raise


atomic_create_json = _atomic_create_json  # public: create a JSON file once, never replacing it


def initialize_checkpoint(path: str | Path, planned_rows: Iterable[Mapping]) -> dict:
    """Atomically persist immutable plan + complete NOT_RUN ledger; never overwrite."""
    target = Path(path)
    plan = [dict(row) for row in planned_rows]
    ledger = initial_ledger(plan)
    checkpoint = {
        "schema_version": SCHEMA_VERSION,
        "plan_sha256": _canonical_hash(plan),
        "planned_cells": plan,
        "cell_ledger": ledger,
    }
    with _checkpoint_lock(target):
        _atomic_create_json(target, checkpoint)
    return checkpoint


def read_checkpoint(path: str | Path) -> dict:
    """Load and validate a checkpoint, including immutable plan provenance."""
    checkpoint = json.loads(Path(path).read_text(encoding="utf-8"))
    if checkpoint.get("schema_version") != SCHEMA_VERSION:
        raise ValueError("unsupported cell-ledger checkpoint schema")
    plan = checkpoint.get("planned_cells")
    ledger = checkpoint.get("cell_ledger")
    if not isinstance(plan, list) or not isinstance(ledger, list):
        raise ValueError("checkpoint must contain planned_cells and cell_ledger lists")
    if checkpoint.get("plan_sha256") != _canonical_hash(plan):
        raise ValueError("immutable planned-cell hash mismatch")
    validate_ledger(plan, ledger)
    plan_by_key = {_cell_key(row): row for row in plan}
    for row in ledger:
        expected = plan_by_key[_cell_key(row)]
        for field, value in expected.items():
            if row.get(field) != value:
                raise ValueError(f"planned provenance mismatch for {field!r}")
    _check_declared_non_evaluable(plan_by_key, ledger)
    return checkpoint


def _check_declared_non_evaluable(plan_by_key: Mapping, ledger: Iterable[Mapping]) -> None:
    for row in ledger:
        if row["status"] == "NON_EVALUABLE":
            _require_declared_non_evaluable_reason(row, plan_by_key[_cell_key(row)])


def _require_declared_non_evaluable_reason(row: Mapping, planned: Mapping) -> None:
    """NON_EVALUABLE is legal only for a reason frozen into the immutable plan row."""
    declared = planned.get("non_evaluable_protocol_json")
    if declared is None:
        if planned.get("execution_mode") == "cell":
            raise ValueError("NON_EVALUABLE cell has no frozen NON_EVALUABLE protocol in its plan")
        return  # legacy plan rows carry no protocol; the generic reason vocabulary applies
    rules = json.loads(declared).get("enabled_rules", [])
    if row.get("reason_code") not in rules:
        raise ValueError(
            f"NON_EVALUABLE reason {row.get('reason_code')!r} is not declared in the frozen protocol {rules}")


def _write_updated(path: str | Path, checkpoint: dict) -> dict:
    validate_ledger(checkpoint["planned_cells"], checkpoint["cell_ledger"])
    # Enforced at write time as well, so an undeclared NON_EVALUABLE can never be persisted and then
    # make every later read of the checkpoint fail.
    _check_declared_non_evaluable({_cell_key(r): r for r in checkpoint["planned_cells"]},
                                  checkpoint["cell_ledger"])
    atomic_write_json(path, checkpoint)
    return checkpoint


def mark_cell_started(path: str | Path, key: tuple, started_at: str) -> dict:
    """Record an attempted cell while retaining NOT_RUN until audited completion."""
    with _checkpoint_lock(path):
        checkpoint = read_checkpoint(path)
        matches = [i for i, row in enumerate(checkpoint["cell_ledger"])
                   if _cell_key(row) == tuple(key)]
        if len(matches) != 1:
            raise KeyError(f"planned cell key must match exactly once: {key}")
        index = matches[0]
        row = checkpoint["cell_ledger"][index]
        if row["status"] != "NOT_RUN":
            raise ValueError("cell has already reached a terminal outcome")
        if row.get("started_at"):
            if row.get("reason_code") != "RUN_INTERRUPTED":
                raise ValueError("cell is already active or is not marked recoverable")
            # Retry an interrupted cell without rewriting its immutable first-start time.
            checkpoint["cell_ledger"][index] = set_cell_outcome(
                row, status="NOT_RUN", audit_status="NOT_RUN",
                reason_code="RUN_NOT_STARTED",
                reason_detail="Cell resumed after an interrupted attempt; first-start timestamp retained.",
                started_at=row["started_at"],
            )
        else:
            checkpoint["cell_ledger"][index] = set_cell_outcome(
                row, status="NOT_RUN", audit_status="NOT_RUN",
                reason_code="RUN_NOT_STARTED",
                reason_detail="Execution is active; no audited terminal outcome has been persisted.",
                started_at=started_at,
            )
        return _write_updated(path, checkpoint)


def record_cell_outcomes(path: str | Path, outcomes: Iterable[Mapping]) -> dict:
    """Atomically persist a batch of audited outcomes as one checkpoint transaction.

    A child run produces a complete validation-size × arm block. Writing the
    block in one atomic replacement prevents a crash from leaving only some
    cells terminal and making the child impossible to resume consistently.
    """
    batch = [dict(item) for item in outcomes]
    if not batch:
        raise ValueError("outcome batch cannot be empty")
    keys = [tuple(item["key"]) for item in batch]
    if len(set(keys)) != len(keys):
        raise ValueError("outcome batch contains duplicate cell keys")
    with _checkpoint_lock(path):
        checkpoint = read_checkpoint(path)
        positions = {_cell_key(row): i for i, row in enumerate(checkpoint["cell_ledger"])}
        prepared = []
        for item in batch:
            key = tuple(item["key"])
            if key not in positions:
                raise KeyError(f"planned cell key must match exactly once: {key}")
            index = positions[key]
            current = checkpoint["cell_ledger"][index]
            if current["status"] != "NOT_RUN":
                raise ValueError("terminal cell outcome cannot be overwritten")
            outcome = dict(item["outcome"])
            if outcome.get("status") in {"SUCCESS", "NON_EVALUABLE", "FAILED"} and not current.get("started_at"):
                raise ValueError("terminal outcomes require a persisted start transition")
            persisted_start = current.get("started_at")
            supplied_start = outcome.get("started_at")
            if persisted_start and supplied_start not in (None, persisted_start):
                raise ValueError("persisted cell start timestamp cannot be changed")
            outcome["started_at"] = persisted_start or supplied_start
            prepared.append((index, set_cell_outcome(current, **outcome)))
        # No checkpoint mutation occurs until every row in the batch validates.
        for index, row in prepared:
            checkpoint["cell_ledger"][index] = row
        return _write_updated(path, checkpoint)


def record_cell_outcome(path: str | Path, key: tuple, **outcome) -> dict:
    """Persist one audited terminal cell outcome without changing plan provenance."""
    return record_cell_outcomes(path, [{"key": key, "outcome": outcome}])


def supersede_failed_cell(path: str | Path, key: tuple, outcome: Mapping, *, evidence: Mapping) -> dict:
    """Atomically replace a FAILED outcome by an independently audited one, keeping its history.

    This is the only transition out of a terminal state. It requires a PASS audit,
    never rewrites ``started_at`` and appends the superseded record to the row's
    ``history`` so the earlier failure remains visible to every later audit.
    """
    outcome = dict(outcome)
    if outcome.get("status") not in {"SUCCESS", "NON_EVALUABLE"} or outcome.get("audit_status") != "PASS":
        raise ValueError("a FAILED cell can only be superseded by an audited SUCCESS or NON_EVALUABLE outcome")
    with _checkpoint_lock(path):
        checkpoint = read_checkpoint(path)
        matches = [i for i, row in enumerate(checkpoint["cell_ledger"]) if _cell_key(row) == tuple(key)]
        if len(matches) != 1:
            raise KeyError(f"planned cell key must match exactly once: {key}")
        current = checkpoint["cell_ledger"][matches[0]]
        if current["status"] != "FAILED":
            raise ValueError("only a FAILED cell can be superseded")
        record = {field: current.get(field) for field in (
            "status", "reason_code", "reason_detail", "audit_status", "started_at", "completed_at")}
        record["superseded_at"] = outcome.get("completed_at")
        record["evidence"] = dict(evidence)
        replacement = set_cell_outcome(current, **{**outcome, "started_at": current["started_at"]})
        replacement["history"] = list(current.get("history", [])) + [record]
        checkpoint["cell_ledger"][matches[0]] = replacement
        return _write_updated(path, checkpoint)


class RunLockError(RuntimeError):
    """Another live runner already owns this output directory."""


@contextmanager
def exclusive_run_lock(path: str | Path):
    """Hold a non-blocking exclusive lock for the whole lifetime of one runner.

    Only the lock holder may recover interrupted cells, so a second runner
    started on the same output directory fails immediately instead of marking a
    live runner's active cells as interrupted. The OS releases the lock if the
    holder dies, so a crashed runner never blocks recovery.
    """
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    with target.open("a+b") as stream:
        if os.name == "nt":
            import msvcrt

            stream.seek(0, os.SEEK_END)
            if stream.tell() == 0:
                stream.write(b"0")
                stream.flush()
            stream.seek(0)
            try:
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            except OSError as exc:
                raise RunLockError(f"another runner owns {target.parent}") from exc
            try:
                yield
            finally:
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_UNLCK, 1)
        else:
            import fcntl

            try:
                fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
            except OSError as exc:
                raise RunLockError(f"another runner owns {target.parent}") from exc
            try:
                yield
            finally:
                fcntl.flock(stream.fileno(), fcntl.LOCK_UN)


ATTEMPT_GENESIS = "0" * 64
ATTEMPT_EVENTS = frozenset({
    "attempt_started", "attempt_failed", "retry_scheduled", "attempt_succeeded",
    "committed", "adopted", "quarantined", "run_recovered", "recovered_after_failure",
    "fault_injection_enabled",
})


def _attempt_entry_hash(entry: Mapping) -> str:
    return _canonical_hash({k: v for k, v in entry.items() if k != "entry_sha256"})


def _read_attempt_lines(path: Path, *, repair: bool) -> list[str]:
    if not path.exists():
        return []
    data = path.read_bytes()
    if data and not data.endswith(b"\n"):
        # A torn final write (crash mid-append). Only the writer, holding the
        # log lock, may repair it by truncating to the last complete line.
        keep = data.rfind(b"\n") + 1
        if repair:
            with path.open("r+b") as stream:
                stream.truncate(keep)
                stream.flush()
                os.fsync(stream.fileno())
        data = data[:keep]
    return [line for line in data.decode("utf-8").split("\n") if line]


def verify_attempt_chain(entries: list[dict]) -> None:
    """Raise ValueError unless sequence numbers, hashes and links are intact."""
    previous = ATTEMPT_GENESIS
    for index, entry in enumerate(entries):
        if entry.get("seq") != index:
            raise ValueError(f"attempt log sequence break at entry {index}")
        if entry.get("prev_sha256") != previous:
            raise ValueError(f"attempt log hash-chain break at entry {index}")
        if entry.get("entry_sha256") != _attempt_entry_hash(entry):
            raise ValueError(f"attempt log entry hash mismatch at entry {index}")
        if entry.get("event") not in ATTEMPT_EVENTS:
            raise ValueError(f"unknown attempt event at entry {index}")
        previous = entry["entry_sha256"]


def read_attempt_log(path: str | Path) -> list[dict]:
    """Read and verify the append-only attempt log (a torn tail is ignored)."""
    entries = [json.loads(line) for line in _read_attempt_lines(Path(path), repair=False)]
    verify_attempt_chain(entries)
    return entries


def append_attempt_event(path: str | Path, *, cell_id: str, event: str, attempt: int,
                         timestamp: str, **detail) -> dict:
    """Append one hash-chained event durably; safe across threads and processes."""
    if event not in ATTEMPT_EVENTS:
        raise ValueError(f"unknown attempt event: {event}")
    log_path = Path(path)
    with _checkpoint_lock(log_path):
        lines = _read_attempt_lines(log_path, repair=True)
        last = json.loads(lines[-1]) if lines else None
        entry = {
            "seq": 0 if last is None else int(last["seq"]) + 1,
            "prev_sha256": ATTEMPT_GENESIS if last is None else last["entry_sha256"],
            "cell_id": cell_id, "event": event, "attempt": int(attempt),
            "timestamp": timestamp, "detail": detail,
        }
        entry["entry_sha256"] = _attempt_entry_hash(entry)
        line = json.dumps(entry, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
        with log_path.open("ab") as stream:
            stream.write(line.encode("utf-8"))
            stream.flush()
            os.fsync(stream.fileno())
        return entry


def finalize_interrupted_cells(path: str | Path, reason_detail: str = "") -> dict:
    """Mark every still-unfinished planned cell as interrupted, preserving started_at."""
    with _checkpoint_lock(path):
        checkpoint = read_checkpoint(path)
        for index, row in enumerate(checkpoint["cell_ledger"]):
            if row["status"] == "NOT_RUN" and row.get("reason_code") == "RUN_NOT_STARTED":
                was_started = bool(row.get("started_at"))
                checkpoint["cell_ledger"][index] = set_cell_outcome(
                    row, status="NOT_RUN", audit_status="NOT_RUN",
                    reason_code="RUN_INTERRUPTED" if was_started else "NOT_SCHEDULED",
                    reason_detail=reason_detail or (
                        "Run ended while this cell was active."
                        if was_started else "Run ended before this planned cell was scheduled."
                    ),
                    started_at=row.get("started_at"),
                )
        return _write_updated(path, checkpoint)
