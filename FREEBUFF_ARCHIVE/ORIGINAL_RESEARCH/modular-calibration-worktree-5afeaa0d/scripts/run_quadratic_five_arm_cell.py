"""Worker: compute exactly ONE (replicate, gamma, validation_size, arm) cell.

The cell definition is read from the frozen, hash-checked plan in the lifecycle
checkpoint, never from command-line numbers. The shared inputs are re-hashed
and compared with the plan's immutable digest before any computation.

Exit codes: 0 ok; 4 deterministic error (numerical/optimizer/software; never
retried; the cell becomes FAILED); 5 transient infrastructure error (retried);
6 data-integrity error. Numerical failures are never reclassified as
NON_EVALUABLE.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from dark_siren_robustness.cell_execution import (
    DataIntegrityError,
    FaultInjectionNotAllowed,
    NonEvaluableProtocol,
    execute_cell_to_directory,
    require_fault_injection_opt_in,
)
from dark_siren_robustness.cell_ledger_store import read_checkpoint

OK, DETERMINISTIC, TRANSIENT, INTEGRITY = 0, 4, 5, 6


def _emit(kind: str, exc: BaseException) -> None:
    print(json.dumps({"kind": kind, "error_class": type(exc).__name__, "message": str(exc)[:1500]}),
          file=sys.stderr)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--cell-id", required=True)
    parser.add_argument("--inputs-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--attempt", type=int, default=1)
    parser.add_argument("--allow-fault-injection", action="store_true",
                        help="TEST ONLY: permit DSR_TEST_* controls to be present in the environment")
    args = parser.parse_args()
    try:
        require_fault_injection_opt_in(args.allow_fault_injection, context="worker")
    except FaultInjectionNotAllowed as exc:
        _emit("data_integrity", exc)
        return INTEGRITY
    try:
        try:
            checkpoint = read_checkpoint(args.checkpoint)  # verifies the immutable plan hash
        except ValueError as exc:
            raise DataIntegrityError(f"checkpoint plan is invalid: {exc}") from exc
        rows = [r for r in checkpoint["planned_cells"] if r["cell_id"] == args.cell_id]
        if len(rows) != 1:
            raise DataIntegrityError(f"cell id must appear exactly once in the frozen plan: {args.cell_id}")
        row = rows[0]
        if args.output_dir.exists() and any(args.output_dir.iterdir()):
            raise RuntimeError("output directory must be empty; staging directories are single-use")
        protocol = NonEvaluableProtocol.from_json(row["non_evaluable_protocol_json"])
        execute_cell_to_directory(args.inputs_dir, row, protocol, args.output_dir, attempt=args.attempt)
    except DataIntegrityError as exc:
        _emit("data_integrity", exc)
        return INTEGRITY
    except (MemoryError, OSError) as exc:
        _emit("transient", exc)
        return TRANSIENT
    except Exception as exc:  # numerical, optimizer and software failures are deterministic: FAILED
        _emit("deterministic", exc)
        return DETERMINISTIC
    return OK


if __name__ == "__main__":
    raise SystemExit(main())
