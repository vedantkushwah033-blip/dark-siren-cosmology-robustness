"""Paired multi-replicate quadratic-logit five-arm 30-event engineering pilot.

Within each replicate, the parent population, GW events, validation-frame
sampling design, and validation IDs are paired across curvature values. Each
child is independently audited before its posterior summaries enter aggregates.
This is an engineering pilot, not confirmatory calibration.

Two execution modes share one planned-cell ledger and one set of outputs:

* ``--execution-mode block`` (default, legacy): one child process per
  (replicate, gamma) block. A failure invalidates every cell in the block.
* ``--execution-mode cell``: one worker subprocess and one independent auditor
  subprocess per (replicate, gamma, validation_size, arm) cell, with atomic
  commits, retries of transient infrastructure errors, crash recovery and an
  append-only attempt log. One cell's failure never changes another cell.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from dark_siren_robustness.cell_execution import (
    DataIntegrityError,
    NonEvaluableProtocol,
    canonical_sha256,
    code_provenance,
    generation_parameters,
    inputs_directory_name,
    require_fault_injection_opt_in,
    write_shared_inputs,
)
from dark_siren_robustness.cell_scheduler import CellScheduler, SchedulerConfig
from dark_siren_robustness.cell_ledger_store import (
    append_attempt_event,
    atomic_create_json,
    finalize_interrupted_cells,
    initialize_checkpoint,
    mark_cell_started,
    read_attempt_log,
    read_checkpoint,
    record_cell_outcomes,
)

ARMS = [
    "A_catalogue_only",
    "B_parent_oracle",
    "C_known_probability_ipw",
    "D_map_plugin_ipw",
    "E_uncertainty_integrated_ipw",
]


REFERENCE_ARMS = ("A_catalogue_only", "C_known_probability_ipw")
SUMMARY_FIELDS = ("validation_size", "arm", "h0_true", "median_error", "posterior_median",
                  "q025", "q05", "q16", "q84", "q95", "q975")


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def _seed(master: int, replicate: int, stream: int) -> int:
    return int(np.random.SeedSequence([master, replicate, stream]).generate_state(1, dtype=np.uint32)[0])


def _h0_truth(master: int, replicate: int, prior_min: float, prior_max: float) -> tuple[int, float]:
    """Draw one independent H0 truth from a dedicated per-replicate stream."""
    if not np.isfinite(prior_min) or not np.isfinite(prior_max) or prior_min >= prior_max:
        raise ValueError("H0 prior bounds must be finite and increasing")
    seed = _seed(master, replicate, 2)
    truth = float(np.random.default_rng(seed).uniform(prior_min, prior_max))
    return seed, truth


def _paired_contrasts(summaries: pd.DataFrame) -> pd.DataFrame:
    """Pairwise contrasts: a pair needs only its two participating arms (SUCCESS, audited).

    A failed, non-evaluable or unrun third arm never removes a valid pair.
    """
    rows = []
    for (rep, gamma, nval), group in summaries.groupby(
        ["replicate", "gamma", "validation_size"], sort=True
    ):
        by_arm = {str(row.arm): row for row in group.itertuples(index=False)}
        for arm in ARMS[1:]:
            for reference in REFERENCE_ARMS:
                if not all(a in by_arm and by_arm[a].status == "SUCCESS"
                           and getattr(by_arm[a], "audit_status", "PASS") == "PASS"
                           for a in (arm, reference)):
                    continue
                x, y = by_arm[arm], by_arm[reference]
                rows.append({
                    "replicate": int(rep), "gamma": float(gamma),
                    "validation_size": int(nval), "arm": arm,
                    "reference_arm": reference,
                    "median_error_difference": float(x.median_error-y.median_error),
                    "absolute_error_difference": float(abs(x.median_error)-abs(y.median_error)),
                    "squared_error_difference": float(x.median_error**2-y.median_error**2),
                    "coverage_68_difference": int(x.q16 <= x.h0_true <= x.q84)
                        - int(y.q16 <= y.h0_true <= y.q84),
                })
    return pd.DataFrame(rows, columns=[
        "replicate","gamma","validation_size","arm","reference_arm",
        "median_error_difference","absolute_error_difference",
        "squared_error_difference","coverage_68_difference",
    ])


def _pair_state(ledger_by_arm: dict, arm: str, reference: str) -> str:
    """ELIGIBLE, or the dominant reason a planned pair is excluded: FAILED > NON_EVALUABLE > NOT_RUN."""
    states = [(ledger_by_arm[a]["status"], ledger_by_arm[a]["audit_status"]) for a in (arm, reference)]
    if all(status == "SUCCESS" and audit == "PASS" for status, audit in states):
        return "ELIGIBLE"
    statuses = {status for status, _ in states}
    for status in ("FAILED", "NON_EVALUABLE", "NOT_RUN"):
        if status in statuses:
            return status
    raise ValueError(f"unclassifiable pair state: {states}")


def _paired_denominators(ledger: pd.DataFrame) -> pd.DataFrame:
    """Exact planned/eligible/excluded pair counts per gamma x size x contrast."""
    rows = []
    for (gamma, nval), group in ledger.groupby(["gamma", "validation_size"], sort=True):
        counts: dict = {}
        for rep, block in group.groupby("replicate", sort=True):
            by_arm = {str(r["arm"]): r for r in block.to_dict("records")}
            for arm in ARMS[1:]:
                for reference in REFERENCE_ARMS:
                    state = _pair_state(by_arm, arm, reference)
                    bucket = counts.setdefault((arm, reference), {
                        "ELIGIBLE": 0, "FAILED": 0, "NON_EVALUABLE": 0, "NOT_RUN": 0})
                    bucket[state] += 1
        for (arm, reference), bucket in counts.items():
            rows.append({"gamma": float(gamma), "validation_size": int(nval), "arm": arm,
                         "reference_arm": reference, "planned_pairs": sum(bucket.values()),
                         "eligible_pairs": bucket["ELIGIBLE"], "excluded_failed": bucket["FAILED"],
                         "excluded_non_evaluable": bucket["NON_EVALUABLE"],
                         "excluded_not_run": bucket["NOT_RUN"]})
    return pd.DataFrame(rows, columns=["gamma", "validation_size", "arm", "reference_arm", "planned_pairs",
        "eligible_pairs", "excluded_failed", "excluded_non_evaluable", "excluded_not_run"])


def _aggregate(summaries: pd.DataFrame, ledger: pd.DataFrame, replicates: int,
               max_abs_error: float, max_interval_width: float = 40.0) -> pd.DataFrame:
    rows = []
    for (gamma, nval), planned in ledger.groupby(["gamma","validation_size"], sort=True):
        for arm in ARMS:
            arm_ledger = planned.loc[planned.arm == arm]
            lifecycle_counts = arm_ledger.status.value_counts().to_dict()
            group = summaries.loc[
                (summaries.gamma == gamma) & (summaries.validation_size == nval)
                & (summaries.arm == arm) & (summaries.status == "SUCCESS")
            ]
            errors = group.median_error.to_numpy(float)
            widths = (group.q84-group.q16).to_numpy(float)
            covered = ((group.q16.to_numpy(float) <= group.h0_true.to_numpy(float))
                       & (group.h0_true.to_numpy(float) <= group.q84.to_numpy(float)))
            failures = replicates-len(group)
            rows.append({
                "gamma":float(gamma),"validation_size":int(nval),"arm":arm,
                "planned_replicates":replicates,"successful_replicates":len(group),
                "non_evaluable_replicates":int(lifecycle_counts.get("NON_EVALUABLE",0)),
                "failed_replicates":int(lifecycle_counts.get("FAILED",0)),
                "not_run_replicates":int(lifecycle_counts.get("NOT_RUN",0)),
                "failed_or_non_evaluable":failures,
                "success_only_bias":float(errors.mean()) if len(errors) else np.nan,
                "success_only_rmse":float(np.sqrt(np.mean(errors**2))) if len(errors) else np.nan,
                "success_only_68pct_coverage":float(covered.mean()) if len(covered) else np.nan,
                "success_only_mean_68pct_width":float(widths.mean()) if len(widths) else np.nan,
                "failure_inclusive_rmse_lower":float(np.sqrt(np.sum(errors**2)/replicates)),
                "failure_inclusive_rmse_upper":float(np.sqrt((np.sum(errors**2)+failures*max_abs_error**2)/replicates)),
                "failure_inclusive_coverage_lower":float(np.sum(covered)/replicates),
                "failure_inclusive_coverage_upper":float((np.sum(covered)+failures)/replicates),
                "failure_inclusive_width_lower":float(np.sum(widths)/replicates),
                "failure_inclusive_width_upper":float((np.sum(widths)+failures*max_interval_width)/replicates),
            })
    return pd.DataFrame(rows)


def _design_block(args, prior_min, prior_max, prior_predictive, inclusion_degree, protocol) -> dict:
    """The frozen design: every parameter that determines the planned cells."""
    return {"master_seed": args.master_seed, "replicates": args.replicates, "gammas": list(args.gammas),
        "n_parent": args.n_parent, "n_detected": args.n_detected, "validation_frame": args.validation_frame,
        "validation_sizes": list(args.validation_sizes), "curvature_beta": args.curvature_beta,
        "inclusion_model_degree": inclusion_degree, "h0_prior_support": [prior_min, prior_max],
        "h0_truth_mode": "prior_predictive_uniform" if prior_predictive else "fixed",
        "h0_true": None if prior_predictive else float(args.h0_true), "h0_points": args.h0_points,
        "scott_multiplier": args.scott_multiplier, "quadrature_order": args.quadrature_order,
        "sigma_mpc": args.sigma_mpc, "detection_threshold_mpc": args.detection_threshold_mpc,
        "non_evaluable_protocol": json.loads(protocol.to_json())}


def _collect_cell_outputs(out: Path, checkpoint: dict) -> dict:
    """Read every committed cell from disk; outputs derive from cell bundles, never from summaries."""
    plan = {row["cell_id"]: row for row in checkpoint["planned_cells"]}
    summaries, diagnostics, audits, evidence = [], [], [], []
    for row in checkpoint["cell_ledger"]:
        if row["status"] not in {"SUCCESS", "NON_EVALUABLE"}:
            continue
        directory = out / "cells" / row["cell_id"]
        result = json.loads((directory / "cell_result.json").read_text(encoding="utf-8"))
        report = json.loads((directory / "audit_report.json").read_text(encoding="utf-8"))
        if report.get("status") != "PASS" or result["status"] != row["status"]:
            raise ValueError(f"cell bundle disagrees with the ledger: {row['cell_id']}")
        base = {"replicate": int(row["replicate"]), "gamma": float(row["gamma"])}
        if row["status"] == "SUCCESS":
            summaries.append({**base, "analysis_seed": plan[row["cell_id"]]["analysis_seed"],
                "validation_seed": plan[row["cell_id"]]["validation_seed"],
                **{k: result["summary"][k] for k in ("validation_size", "arm", )},
                "status": "SUCCESS", **{k: result["summary"][k] for k in SUMMARY_FIELDS[2:]},
                "audit_status": "PASS"})
        else:
            evidence.append({**base, "validation_size": int(row["validation_size"]), "arm": row["arm"],
                "reason_code": result["reason_code"], "reason_detail": result["reason_detail"],
                "evidence_json": json.dumps(result["evidence"], sort_keys=True),
                "protocol_json": json.dumps(result["non_evaluable_protocol"], sort_keys=True)})
        diagnostics.append({**base, "validation_size": int(row["validation_size"]), "arm": row["arm"],
            **{k: v for k, v in result["diagnostics"].items() if k not in ("validation_size", "arm")}})
        audits.append({"cell_id": row["cell_id"], **base, "validation_size": int(row["validation_size"]),
            "arm": row["arm"], "status": row["status"], "audit_status": row["audit_status"],
            "cell_result_sha256": report["cell_result_sha256"],
            "log_likelihood_sha256": report["log_likelihood_sha256"],
            "maximum_log_likelihood_absolute_difference": report["maximum_log_likelihood_absolute_difference"]})
    summary_columns = ["replicate", "gamma", "analysis_seed", "validation_seed", "validation_size", "arm",
        "status", "h0_true", "median_error", "posterior_median", "q025", "q05", "q16", "q84", "q95", "q975",
        "audit_status"]
    return {
        "summaries": pd.DataFrame(summaries, columns=summary_columns),
        "diagnostics": pd.DataFrame(diagnostics, columns=["replicate", "gamma", "validation_size", "arm"]
            if not diagnostics else None),
        "audits": pd.DataFrame(audits, columns=["cell_id", "replicate", "gamma", "validation_size", "arm",
            "status", "audit_status", "cell_result_sha256", "log_likelihood_sha256",
            "maximum_log_likelihood_absolute_difference"]),
        "evidence": pd.DataFrame(evidence, columns=["replicate", "gamma", "validation_size", "arm",
            "reason_code", "reason_detail", "evidence_json", "protocol_json"]),
    }


def _handle_external_anchor(args, out: Path, plan_sha256: str, design_sha256: str, resume: bool) -> None:
    """Record, or check, the plan/design hashes in a file stored OUTSIDE the run directory.

    A fresh run creates the anchor (never overwriting one). A resumed run refuses to continue unless the
    checkpoint still matches it, so a coordinated rewrite of plan, design and provenance is caught here.
    """
    anchor = getattr(args, "anchor_file", None)
    if anchor is None:
        return
    anchor = Path(anchor).resolve()
    if out == anchor or out in anchor.parents:
        raise ValueError("the external anchor must be stored outside the run directory")
    record = {"schema_version": 1, "plan_sha256": plan_sha256, "design_sha256": design_sha256}
    if not resume:
        atomic_create_json(anchor, {**record, "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds")})
        return
    if not anchor.is_file():
        raise ValueError("--anchor-file does not exist; refusing to resume without the recorded trust anchor")
    recorded = json.loads(anchor.read_text(encoding="utf-8"))
    if recorded.get("plan_sha256") != plan_sha256 or recorded.get("design_sha256") != design_sha256:
        raise ValueError("the checkpoint plan or frozen design no longer matches the external anchor")


def _run_cell_mode(args, out: Path, planned: list, h0_schedule: dict, resume: bool, max_abs_error: float,
                   max_interval_width: float, inclusion_degree: int, prior_min: float, prior_max: float,
                   prior_predictive: bool) -> dict:
    checkpoint_path = out / "cell_lifecycle_checkpoint.json"
    protocol = NonEvaluableProtocol(enabled_rules=tuple(
        r for r in str(getattr(args, "non_evaluable_rules", "")).split(",") if r))
    if resume:
        # Validate the requested design against the immutable plan BEFORE any shared-input directory
        # is read or created: a mismatching resume must be refused without touching the run.
        frozen_plan = read_checkpoint(checkpoint_path)["planned_cells"]
        if len(planned) != len(frozen_plan) or any(
                any(frozen.get(field) != value for field, value in row.items())
                for row, frozen in zip(planned, frozen_plan)):
            raise ValueError("resume design differs from immutable checkpoint plan")
    digests = {}
    for row in planned:  # shared inputs: generated once per replicate x gamma, hash-verified thereafter
        key = (row["replicate"], row["gamma"])
        if key not in digests:
            directory = out / "inputs" / inputs_directory_name(*key)
            if resume and not directory.is_dir():
                # Inputs are part of the committed state: never silently regenerate lost data.
                raise DataIntegrityError(f"shared-input block is missing from the run being resumed: {directory}")
            params = generation_parameters(row, args.validation_sizes)
            digests[key] = write_shared_inputs(directory, params)
    plan = [dict(row, shared_inputs_sha256=digests[(row["replicate"], row["gamma"])],
                 non_evaluable_protocol_json=protocol.to_json(), execution_mode="cell") for row in planned]
    design = _design_block(args, prior_min, prior_max, prior_predictive, inclusion_degree, protocol)
    provenance_path = out / "run_provenance.json"
    current_code = code_provenance()
    if resume:
        checkpoint = read_checkpoint(checkpoint_path)
        if checkpoint["planned_cells"] != plan:
            raise ValueError("resume design differs from immutable checkpoint plan")
        frozen = json.loads(provenance_path.read_text(encoding="utf-8"))
        if frozen["plan_sha256"] != checkpoint["plan_sha256"] or frozen["design_sha256"] != canonical_sha256(design):
            raise ValueError("run provenance does not match the checkpoint plan or the requested design")
        if frozen["code_sha256"] != current_code["code_sha256"]:
            if not getattr(args, "allow_code_change", False):
                raise ValueError("source code changed since this run started; refusing to resume "
                                 "(use --allow-code-change to record the change and continue)")
            append_attempt_event(out / "attempt_log.jsonl", cell_id="__run__", event="run_recovered", attempt=0,
                timestamp=datetime.now(timezone.utc).isoformat(timespec="microseconds"),
                code_change={"frozen": frozen["code_sha256"], "current": current_code["code_sha256"]})
    else:
        checkpoint = initialize_checkpoint(checkpoint_path, plan)
        atomic_create_json(provenance_path, {
            "schema_version": 1, "plan_sha256": checkpoint["plan_sha256"],
            "design_sha256": canonical_sha256(design), "design": design,
            "code_sha256": current_code["code_sha256"], "environment": current_code["environment"],
            "code_files": current_code["files"]})
    _handle_external_anchor(args, out, checkpoint["plan_sha256"], canonical_sha256(design), resume)
    scripts = Path(__file__).resolve().parent
    scheduler = CellScheduler(out, SchedulerConfig(
        worker_script=scripts / "run_quadratic_five_arm_cell.py",
        auditor_script=scripts / "audit_quadratic_five_arm_cell.py",
        workers=int(args.workers), max_attempts=int(args.max_attempts), cell_timeout=float(args.cell_timeout),
        audit_timeout=float(args.cell_timeout), retry_backoff=float(args.retry_backoff),
        shuffle_seed=getattr(args, "shuffle_seed", None),
        allow_fault_injection=bool(getattr(args, "allow_fault_injection", False))))
    execution = scheduler.run(resume=resume, replay_failed=bool(getattr(args, "replay_failed", False)))
    return _export_cell_outputs(out, args, design, protocol, h0_schedule, max_abs_error, max_interval_width,
                                inclusion_degree, prior_min, prior_max, prior_predictive, execution)


def _export_cell_outputs(out, args, design, protocol, h0_schedule, max_abs_error, max_interval_width,
                         inclusion_degree, prior_min, prior_max, prior_predictive, execution) -> dict:
    checkpoint = read_checkpoint(out / "cell_lifecycle_checkpoint.json")
    planned_df = pd.DataFrame(checkpoint["planned_cells"])
    ledger_rows = checkpoint["cell_ledger"]
    export_rows = []
    for row in ledger_rows:
        flat = {k: v for k, v in row.items() if k != "history"}
        flat["error"] = row.get("reason_detail", "")
        if row.get("history"):  # superseded failures stay visible in every export
            flat["history_json"] = json.dumps(row["history"], sort_keys=True)
        export_rows.append(flat)
    ledger_df = pd.DataFrame(export_rows)
    collected = _collect_cell_outputs(out, checkpoint)
    summaries = collected["summaries"]
    contrasts = _paired_contrasts(summaries)
    aggregates = _aggregate(summaries, ledger_df, args.replicates, max_abs_error, max_interval_width)
    planned_df.to_csv(out / "planned_cells.csv", index=False)
    ledger_df.to_csv(out / "replicate_ledger.csv", index=False)
    summaries.to_csv(out / "replicate_posterior_summaries.csv", index=False)
    collected["diagnostics"].to_csv(out / "replicate_weight_diagnostics.csv", index=False)
    collected["audits"].to_csv(out / "cell_audits.csv", index=False)
    collected["evidence"].to_csv(out / "non_evaluable_evidence.csv", index=False)
    contrasts.to_csv(out / "paired_contrasts.csv", index=False)
    _paired_denominators(ledger_df).to_csv(out / "paired_denominators.csv", index=False)
    aggregates.to_csv(out / "aggregate_metrics.csv", index=False)
    config = {"experiment": "quadratic_logit_matched_five_arm_30event_per_cell_execution",
        "status": "stage0_prior_predictive_engineering_smoke_not_confirmatory" if prior_predictive
            else "engineering_pilot_not_confirmatory_not_observational",
        "execution_mode": "cell", **design,
        "h0_truth_schedule": [{"replicate": r, **h0_schedule[r]} for r in range(args.replicates)],
        "seed_schedule": [{"replicate": r, "population_seed": _seed(args.master_seed, r, 0),
            "validation_frame_seed": _seed(args.master_seed, r, 1),
            "h0_truth_seed": int(h0_schedule[r]["h0_truth_seed"]),
            "event_seed": _seed(args.master_seed, r, 3),
            "validation_sample_seed": _seed(args.master_seed, r, 4)} for r in range(args.replicates)],
        "failure_bounds": {"max_abs_median_error": max_abs_error, "max_interval_width": max_interval_width},
        "plan_sha256": checkpoint["plan_sha256"], "design_sha256": canonical_sha256(design),
        "claim_limit": "Paired engineering pilot only; no estimator ranking, calibration, or observational inference."}
    (out / "config.json").write_text(json.dumps(config, indent=2, sort_keys=True) + "\n")
    files = sorted(p for p in out.rglob("*") if p.is_file() and p.name != "manifest.json"
                   and not p.name.endswith(".lock") and ".staging" not in p.parts)
    counts = ledger_df.status.value_counts().to_dict()
    run_status = "PASS" if (ledger_df.status == "SUCCESS").all() and (ledger_df.audit_status == "PASS").all() \
        else "INCOMPLETE"
    manifest = {"status": run_status, "execution_mode": "cell",
        "lifecycle_complete": bool(not (ledger_df.status == "NOT_RUN").any()),
        "status_counts": {k: int(v) for k, v in sorted(counts.items())},
        "file_count": len(files), "files": {str(p.relative_to(out)): {"bytes": p.stat().st_size, "sha256": _sha256(p)}
            for p in files}}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n")
    journal = read_attempt_log(out / "attempt_log.jsonl")
    return {"status": run_status, "execution_mode": "cell", "planned_cells": len(ledger_df),
        "status_counts": counts, "plan_sha256": checkpoint["plan_sha256"],
        "design_sha256": canonical_sha256(design), "posterior_summary_rows": len(summaries),
        # Record these outside the run (with the anchor) to detect any later rewrite of the failure history.
        "attempt_log_head_sha256": journal[-1]["entry_sha256"] if journal else "0" * 64,
        "attempt_log_entries": len(journal),
        "execution": {k: v for k, v in execution.items() if k != "recovery"}, "output_dir": str(out)}



def _guard_fault_injection(args: argparse.Namespace) -> None:
    """Test-only machinery is default-off and can never reach a real (anchored) run by accident."""
    allowed = bool(getattr(args, "allow_fault_injection", False))
    # Refuse before anything is created: a stray DSR_TEST_* export must not steer a production run.
    require_fault_injection_opt_in(allowed, context="runner")
    if allowed and str(getattr(args, "execution_mode", "block")) != "cell":
        raise ValueError("--allow-fault-injection is only meaningful in cell mode")
    if allowed and getattr(args, "anchor_file", None) is not None:
        raise ValueError("--allow-fault-injection cannot be combined with --anchor-file: a fault-injection "
                         "experiment must never produce a confirmatory trust anchor")


def run(args: argparse.Namespace) -> dict:
    _guard_fault_injection(args)
    out = args.output_dir.resolve()
    out.mkdir(parents=True, exist_ok=True)
    checkpoint_path = out / "cell_lifecycle_checkpoint.json"
    resume = bool(getattr(args, "resume", False))
    if any(out.iterdir()) and not resume:
        raise ValueError("output directory must be empty unless --resume is specified")
    if resume and not checkpoint_path.is_file():
        raise ValueError("--resume requires an existing cell_lifecycle_checkpoint.json")
    if args.replicates < 2 or args.master_seed < 0:
        raise ValueError("need at least two replicates and a nonnegative master seed")
    inclusion_degree = int(getattr(args, "inclusion_degree", 1))
    if inclusion_degree not in (1, 2):
        raise ValueError("inclusion degree must be 1 or 2")
    if not args.gammas or len(set(args.gammas)) != len(args.gammas):
        raise ValueError("gamma values must be nonempty and unique")
    if sorted(args.gammas) != args.gammas:
        raise ValueError("gamma values must be increasing")
    if not args.validation_sizes or sorted(set(args.validation_sizes)) != args.validation_sizes:
        raise ValueError("validation sizes must be unique and increasing")
    if args.validation_sizes[0] < 5 or args.validation_sizes[-1] > args.validation_frame:
        raise ValueError("validation sizes must be >=5 and no larger than validation frame")
    prior_min=float(getattr(args,"h0_prior_min",50.0))
    prior_max=float(getattr(args,"h0_prior_max",90.0))
    if not np.isfinite(prior_min) or not np.isfinite(prior_max) or prior_min>=prior_max:
        raise ValueError("H0 prior bounds must be finite and increasing")
    prior_predictive=bool(getattr(args,"prior_predictive_h0",False))
    if not prior_predictive and not prior_min<=args.h0_true<=prior_max:
        raise ValueError("H0 truth must lie within the declared prior support")
    h0_schedule={}
    for rep in range(args.replicates):
        if prior_predictive:
            truth_seed, truth = _h0_truth(args.master_seed, rep, prior_min, prior_max)
        else:
            truth_seed, truth = -1, float(args.h0_true)
        h0_schedule[rep]={"h0_truth_seed":truth_seed,"h0_true":truth}
    # Posterior medians and truths both lie in prior support; the full support
    # width is therefore a conservative finite bound for any absolute error.
    max_abs_error=(prior_max-prior_min if prior_predictive else
        max(abs(args.h0_true-prior_min),abs(prior_max-args.h0_true)))
    max_interval_width=prior_max-prior_min
    runner=Path(__file__).with_name("run_quadratic_five_arm_smoke.py")
    auditor=Path(__file__).with_name("audit_quadratic_five_arm_smoke.py")
    planned=[]
    for rep in range(args.replicates):
        analysis_seed=_seed(args.master_seed,rep,0)
        validation_seed=_seed(args.master_seed,rep,1)
        event_seed=_seed(args.master_seed,rep,3)
        validation_sample_seed=_seed(args.master_seed,rep,4)
        h0_truth_seed=int(h0_schedule[rep]["h0_truth_seed"])
        h0_true=float(h0_schedule[rep]["h0_true"])
        for gamma in args.gammas:
            cell=f"rep{rep:03d}_g{gamma:+g}".replace("+","p").replace("-","m")
            for nval in args.validation_sizes:
                for arm in ARMS:
                    planned.append({"cell_id":f"{cell}_n{nval}_{arm}","replicate":rep,
                        "gamma":gamma,"validation_size":nval,"arm":arm,
                        "analysis_seed":analysis_seed,"event_seed":event_seed,
                        "validation_seed":validation_seed,
                        "validation_sample_seed":validation_sample_seed,
                        "h0_truth_seed":h0_truth_seed,"h0_true":h0_true,
                        "master_seed":args.master_seed,
                        "curvature_beta":args.curvature_beta,
                        "prior_predictive_h0":prior_predictive,
                        "n_parent":args.n_parent,"n_detected":args.n_detected,
                        "validation_frame":args.validation_frame,
                        "inclusion_model_degree":inclusion_degree,
                        "h0_prior_min":prior_min,"h0_prior_max":prior_max,
                        "h0_points":args.h0_points,"scott_multiplier":args.scott_multiplier,
                        "quadrature_order":args.quadrature_order,
                        "sigma_mpc":args.sigma_mpc,
                        "detection_threshold_mpc":args.detection_threshold_mpc})
    mode=str(getattr(args,"execution_mode","block"))
    if mode not in ("block","cell"):
        raise ValueError("execution mode must be 'block' or 'cell'")
    if mode=="cell":
        return _run_cell_mode(args,out,planned,h0_schedule,resume,max_abs_error,max_interval_width,
            inclusion_degree,prior_min,prior_max,prior_predictive)
    if str(getattr(args,"non_evaluable_rules","")):
        raise ValueError("block mode cannot honour NON_EVALUABLE rules; use --execution-mode cell")
    if resume:
        checkpoint=read_checkpoint(checkpoint_path)
        if checkpoint["planned_cells"] and checkpoint["planned_cells"][0].get("execution_mode")=="cell":
            raise ValueError("this checkpoint was created in cell mode; resume with --execution-mode cell")
        if checkpoint["planned_cells"] != planned:
            raise ValueError("resume design differs from immutable checkpoint plan")
        finalize_interrupted_cells(checkpoint_path, "Recovered at runner startup before retry.")
    else:
        initialize_checkpoint(checkpoint_path, planned)

    summary_parts=[]
    diagnostic_parts=[]
    audit_rows=[]
    for rep in range(args.replicates):
        analysis_seed=_seed(args.master_seed,rep,0)
        validation_seed=_seed(args.master_seed,rep,1)
        event_seed=_seed(args.master_seed,rep,3)
        validation_sample_seed=_seed(args.master_seed,rep,4)
        h0_truth_seed=int(h0_schedule[rep]["h0_truth_seed"])
        h0_true=float(h0_schedule[rep]["h0_true"])
        for gamma in args.gammas:
            cell=f"rep{rep:03d}_g{gamma:+g}".replace("+","p").replace("-","m")
            child=out/"replicates"/cell
            keys=[(rep,float(gamma),int(nval),str(arm))
                for nval in args.validation_sizes for arm in ARMS]
            current_rows=read_checkpoint(checkpoint_path)["cell_ledger"]
            group_rows=[row for row in current_rows
                if int(row["replicate"])==rep and float(row["gamma"])==float(gamma)]
            terminal={"SUCCESS","NON_EVALUABLE","FAILED"}
            if group_rows and all(row["status"] in terminal for row in group_rows):
                if any(row["status"] in {"SUCCESS","NON_EVALUABLE"} for row in group_rows):
                    if not all(row["status"] in {"SUCCESS","NON_EVALUABLE"}
                        and row["audit_status"]=="PASS" for row in group_rows):
                        raise ValueError("completed child has mixed success and failed cell outcomes")
                    report=json.loads((child/"audit_report.json").read_text())
                    sm=pd.read_csv(child/"results"/"posterior_summaries.csv")
                    sm.insert(0,"replicate",rep); sm.insert(1,"gamma",gamma)
                    sm.insert(2,"analysis_seed",analysis_seed); sm.insert(3,"validation_seed",validation_seed)
                    sm["audit_status"]="PASS"
                    summary_parts.append(sm)
                    wd=pd.read_csv(child/"results"/"weight_diagnostics.csv")
                    wd.insert(0,"replicate",rep); wd.insert(1,"gamma",gamma)
                    diagnostic_parts.append(wd)
                    audit_rows.append({"replicate":rep,"gamma":gamma,"status":"PASS",
                        "manifest_files_verified":report["manifest_files_verified"],
                        "posterior_summary_rows_reconstructed":report["posterior_summary_rows_reconstructed"],
                        "maximum_log_likelihood_absolute_difference":report["maximum_log_likelihood_absolute_difference"]})
                else:
                    audit_rows.append({"replicate":rep,"gamma":gamma,"status":"NOT_PASS",
                        "manifest_files_verified":0,"posterior_summary_rows_reconstructed":0,
                        "maximum_log_likelihood_absolute_difference":np.nan})
                continue
            if any(row["status"] in terminal for row in group_rows):
                raise ValueError("child checkpoint contains a partially terminal cell block")
            now=datetime.now(timezone.utc).isoformat(timespec="microseconds")
            for key in keys:
                mark_cell_started(checkpoint_path,key,now)
            status="SUCCESS"
            audit_status="NOT_RUN"
            error=""
            try:
                cmd=[sys.executable,str(runner),
                    "--seed",str(analysis_seed),"--event-seed",str(event_seed),
                    "--validation-seed",str(validation_seed),
                    "--validation-sample-seed",str(validation_sample_seed),
                    "--n-parent",str(args.n_parent),"--n-detected",str(args.n_detected),
                    "--validation-frame",str(args.validation_frame),
                    "--validation-sizes",",".join(map(str,args.validation_sizes)),
                    "--curvature-gamma",str(gamma),"--curvature-beta",str(args.curvature_beta),
                    "--inclusion-degree",str(inclusion_degree),
                    "--h0-true",str(h0_true),"--h0-prior-min",str(prior_min),
                    "--h0-prior-max",str(prior_max),"--h0-points",str(args.h0_points),
                    "--scott-multiplier",str(args.scott_multiplier),
                    "--quadrature-order",str(args.quadrature_order),
                    "--sigma-mpc",str(args.sigma_mpc),
                    "--detection-threshold-mpc",str(args.detection_threshold_mpc),
                    "--output-dir",str(child)]
                proc=subprocess.run(cmd,capture_output=True,text=True)
                child.parent.mkdir(parents=True,exist_ok=True)
                (child.parent/(cell+".stdout.txt")).write_text(proc.stdout)
                (child.parent/(cell+".stderr.txt")).write_text(proc.stderr)
                if proc.returncode:
                    raise RuntimeError("child runner failed: "+proc.stderr[-2500:])
                audit_path=child/"audit_report.json"
                audit=subprocess.run([sys.executable,str(auditor),str(child),"--output",str(audit_path)],
                    capture_output=True,text=True)
                (child.parent/(cell+".audit.stdout.txt")).write_text(audit.stdout)
                (child.parent/(cell+".audit.stderr.txt")).write_text(audit.stderr)
                if audit.returncode:
                    audit_status="NOT_PASS"
                    raise RuntimeError("independent child audit failed: "+audit.stderr[-2500:])
                report=json.loads(audit_path.read_text())
                if report.get("status")!="PASS":
                    raise RuntimeError("child auditor did not return PASS")
                audit_status="PASS"
                cfg=json.loads((child/"config.json").read_text())
                if (int(cfg["seed"])!=analysis_seed or int(cfg["validation_seed"])!=validation_seed
                    or float(cfg["curvature_gamma"])!=float(gamma)
                    or int(cfg["n_detected"])!=args.n_detected
                    or int(cfg.get("inclusion_model_degree",1))!=inclusion_degree):
                    raise RuntimeError("child configuration differs from frozen replicate design")
                sm=pd.read_csv(child/"results"/"posterior_summaries.csv")
                if len(sm)!=len(args.validation_sizes)*len(ARMS):
                    raise RuntimeError("child posterior-summary row count is incomplete")
                if set(sm["status"].astype(str)) != {"SUCCESS"}:
                    raise RuntimeError("child posterior rows are not all SUCCESS; arm-level NON_EVALUABLE rules are not yet implemented")
                sm.insert(0,"replicate",rep)
                sm.insert(1,"gamma",gamma)
                sm.insert(2,"analysis_seed",analysis_seed)
                sm.insert(3,"validation_seed",validation_seed)
                sm["audit_status"]="PASS"
                wd=pd.read_csv(child/"results"/"weight_diagnostics.csv")
                wd.insert(0,"replicate",rep); wd.insert(1,"gamma",gamma)
                completed=datetime.now(timezone.utc).isoformat(timespec="microseconds")
                record_cell_outcomes(checkpoint_path,[{"key":key,"outcome":{
                    "status":"SUCCESS","audit_status":"PASS","completed_at":completed,
                    "audit_report_path":str(audit_path.relative_to(out)),
                }} for key in keys])
                summary_parts.append(sm)
                diagnostic_parts.append(wd)
                audit_rows.append({"replicate":rep,"gamma":gamma,"status":"PASS",
                    "manifest_files_verified":report["manifest_files_verified"],
                    "posterior_summary_rows_reconstructed":report["posterior_summary_rows_reconstructed"],
                    "maximum_log_likelihood_absolute_difference":report["maximum_log_likelihood_absolute_difference"]})
            except Exception as exc:
                status="FAILED"
                error=f"{type(exc).__name__}: {exc}"[:4000]
                failure_audit_status="NOT_PASS" if audit_status=="PASS" else audit_status
                reason="CHILD_AUDIT_FAILED" if failure_audit_status=="NOT_PASS" else "CHILD_PROCESS_ERROR"
                completed=datetime.now(timezone.utc).isoformat(timespec="microseconds")
                record_cell_outcomes(checkpoint_path,[{"key":key,"outcome":{
                    "status":"FAILED","audit_status":failure_audit_status,
                    "reason_code":reason,"reason_detail":error,
                    "completed_at":completed,
                }} for key in keys])
                audit_rows.append({"replicate":rep,"gamma":gamma,"status":"NOT_PASS",
                    "manifest_files_verified":0,"posterior_summary_rows_reconstructed":0,
                    "maximum_log_likelihood_absolute_difference":np.nan})
    checkpoint=read_checkpoint(checkpoint_path)
    planned_df=pd.DataFrame(checkpoint["planned_cells"])
    ledger_rows=checkpoint["cell_ledger"]
    for row in ledger_rows:
        row["error"]=row.get("reason_detail","")
    ledger_df=pd.DataFrame(ledger_rows)
    summary_columns=["replicate","gamma","analysis_seed","validation_seed","validation_size","arm",
        "status","h0_true","median_error","posterior_median","q025","q05","q16","q84","q95","q975","audit_status"]
    diagnostic_columns=["replicate","gamma","validation_size","arm"]
    summaries=pd.concat(summary_parts,ignore_index=True) if summary_parts else pd.DataFrame(columns=summary_columns)
    diagnostics=pd.concat(diagnostic_parts,ignore_index=True) if diagnostic_parts else pd.DataFrame(columns=diagnostic_columns)
    contrasts=_paired_contrasts(summaries)
    aggregates=_aggregate(summaries,ledger_df,args.replicates,max_abs_error,max_interval_width)
    planned_df.to_csv(out/"planned_cells.csv",index=False)
    ledger_df.to_csv(out/"replicate_ledger.csv",index=False)
    summaries.to_csv(out/"replicate_posterior_summaries.csv",index=False)
    diagnostics.to_csv(out/"replicate_weight_diagnostics.csv",index=False)
    contrasts.to_csv(out/"paired_contrasts.csv",index=False)
    aggregates.to_csv(out/"aggregate_metrics.csv",index=False)
    pd.DataFrame(audit_rows).to_csv(out/"replicate_audits.csv",index=False)
    config={"experiment":"quadratic_logit_matched_five_arm_30event_prior_predictive_stage0" if prior_predictive else "quadratic_logit_matched_five_arm_30event_multireplicate_engineering_pilot",
        "status":"stage0_prior_predictive_engineering_smoke_not_confirmatory" if prior_predictive else "engineering_pilot_not_confirmatory_not_observational",
        "master_seed":args.master_seed,"replicates":args.replicates,
        "gammas":args.gammas,"n_parent":args.n_parent,"n_detected":args.n_detected,
        "validation_frame":args.validation_frame,"validation_sizes":args.validation_sizes,
        "curvature_beta":args.curvature_beta,"inclusion_model_degree":inclusion_degree,
        "h0_truth_mode":"prior_predictive_uniform" if prior_predictive else "fixed",
        "h0_true":None if prior_predictive else float(args.h0_true),
        "h0_prior_support":[prior_min,prior_max],
        "h0_truth_schedule":[{"replicate":r,**h0_schedule[r]} for r in range(args.replicates)],
        "h0_points":args.h0_points,"scott_multiplier":args.scott_multiplier,
        "quadrature_order":args.quadrature_order,"sigma_mpc":args.sigma_mpc,
        "detection_threshold_mpc":args.detection_threshold_mpc,
        "seed_schedule":[{"replicate":r,"population_seed":_seed(args.master_seed,r,0),
            "validation_frame_seed":_seed(args.master_seed,r,1),
            "h0_truth_seed":int(h0_schedule[r]["h0_truth_seed"]),
            "event_seed":_seed(args.master_seed,r,3),
            "validation_sample_seed":_seed(args.master_seed,r,4)} for r in range(args.replicates)],
        "failure_bounds":{"max_abs_median_error":max_abs_error,"max_interval_width":max_interval_width},
        "claim_limit":"Paired engineering pilot only; no estimator ranking, calibration, or observational inference."}
    (out/"config.json").write_text(json.dumps(config,indent=2,sort_keys=True)+"\n")
    files=sorted(p for p in out.rglob("*") if p.is_file() and p.name!="manifest.json")
    run_status="PASS" if (ledger_df.status=="SUCCESS").all() and (ledger_df.audit_status=="PASS").all() else "INCOMPLETE"
    manifest={"status":run_status,"file_count":len(files),"files":{
        str(p.relative_to(out)):{"bytes":p.stat().st_size,"sha256":_sha256(p)} for p in files}}
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2,sort_keys=True)+"\n")
    counts=ledger_df.status.value_counts().to_dict()
    return {"status":run_status,
        "planned_cells":len(ledger_df),"status_counts":counts,
        "successful_replicate_gamma_runs":int((pd.DataFrame(audit_rows).status=="PASS").sum()),
        "posterior_summary_rows":len(summaries),"output_dir":str(out)}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--master-seed",type=int,default=2026111929)
    p.add_argument("--replicates",type=int,default=10)
    p.add_argument("--gammas",type=lambda x:[float(v) for v in x.split(",")],default=[-1.0,0.0,1.0])
    p.add_argument("--n-parent",type=int,default=1200)
    p.add_argument("--n-detected",type=int,default=30)
    p.add_argument("--validation-frame",type=int,default=500)
    p.add_argument("--validation-sizes",type=lambda x:[int(v) for v in x.split(",")],default=[100,300,500])
    p.add_argument("--curvature-beta",type=float,default=-3.9)
    p.add_argument("--inclusion-degree",type=int,choices=(1,2),default=1)
    p.add_argument("--h0-true",type=float,default=70.0)
    p.add_argument("--prior-predictive-h0",action="store_true",
        help="draw one H0 truth per independent replicate from Uniform(prior-min, prior-max)")
    p.add_argument("--h0-prior-min",type=float,default=50.0)
    p.add_argument("--h0-prior-max",type=float,default=90.0)
    p.add_argument("--h0-points",type=int,default=281)
    p.add_argument("--scott-multiplier",type=float,default=0.7)
    p.add_argument("--quadrature-order",type=int,default=5)
    p.add_argument("--sigma-mpc",type=float,default=140.0)
    p.add_argument("--detection-threshold-mpc",type=float,default=250.0)
    p.add_argument("--output-dir",type=Path,required=True)
    p.add_argument("--resume",action="store_true",help="resume unfinished child blocks from the persisted cell checkpoint")
    p.add_argument("--execution-mode",choices=("block","cell"),default="block",
        help="block: legacy one child per replicate x gamma; cell: one worker+auditor per cell")
    p.add_argument("--workers",type=int,default=1,help="cell mode: concurrent worker subprocesses")
    p.add_argument("--max-attempts",type=int,default=3,help="cell mode: attempts for transient infrastructure errors")
    p.add_argument("--cell-timeout",type=float,default=3600.0,help="cell mode: seconds per worker/auditor subprocess")
    p.add_argument("--retry-backoff",type=float,default=0.5,help="cell mode: base seconds between retries")
    p.add_argument("--shuffle-seed",type=int,default=None,help="cell mode: shuffle execution order (determinism checks)")
    p.add_argument("--non-evaluable-rules",default="",
        help="cell mode: comma-separated frozen NON_EVALUABLE rules (only SUPPORT_BOUNDARY_MODE is supported); default none")
    p.add_argument("--replay-failed",action="store_true",
        help="cell mode, with --resume: re-execute FAILED cells; a freshly audited result supersedes the failure "
             "(history kept, artifacts never overwritten)")
    p.add_argument("--anchor-file",type=Path,default=None,
        help="cell mode: file OUTSIDE the run directory that records the plan/design hashes (created on a fresh "
             "run, verified on --resume)")
    p.add_argument("--allow-fault-injection",action="store_true",
        help="TEST ONLY, cell mode: let the per-cell auditor accept cells produced while DSR_TEST_FAULT_INJECTION "
             "was configured. A final aggregate audit still needs its own --allow-fault-injection.")
    p.add_argument("--allow-code-change",action="store_true",
        help="cell mode: allow resuming after the source code changed (the change is journaled)")
    a=p.parse_args()
    print(json.dumps(run(a),indent=2,sort_keys=True))


if __name__=="__main__":
    main()
