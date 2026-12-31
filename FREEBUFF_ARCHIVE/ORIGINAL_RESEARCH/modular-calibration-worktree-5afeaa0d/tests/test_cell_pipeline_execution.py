"""Per-cell execution: golden master, failure isolation, determinism, mixed outcomes and concurrency.

Every run goes through real worker and auditor subprocesses; nothing in the pipeline is mocked.
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from collections import Counter

import numpy as np
import pandas as pd
import pytest

import cell_pipeline_helpers as h

SMOKE = h.SCRIPTS / "run_quadratic_five_arm_smoke.py"
D = h.ARMS[3]  # D_map_plugin_ipw
E = h.ARMS[4]  # E_uncertainty_integrated_ipw


def read(out, name):
    return pd.read_csv(out / name, float_precision="round_trip")


def audit_with_faults(out, *flags):
    return h.audit_json(h.run_audit(out, "--allow-fault-injection", *flags))


# --------------------------------------------------------------------------------------------------
# Clean run
# --------------------------------------------------------------------------------------------------
def test_clean_run_executes_every_planned_cell_independently(clean_run):
    statuses = h.statuses(clean_run)
    assert len(statuses) == 2 * 2 * 1 * 5 and set(statuses.values()) == {"SUCCESS"}
    for cid in statuses:
        assert sorted(p.name for p in (clean_run / "cells" / cid).iterdir()) == [
            "audit_report.json", "cell_result.json", "log_likelihood.npz"]
        result = json.loads((clean_run / "cells" / cid / "cell_result.json").read_text())
        assert result["fault_injection_active"] is False
        assert result["status"] == "SUCCESS" and result["non_evaluable_protocol"]["enabled_rules"] == []
    events = h.attempt_events(clean_run)
    for cid in statuses:
        names = [e["event"] for e in events if e["cell_id"] == cid]
        assert names == ["attempt_started", "committed"], (cid, names)


def test_aggregate_audit_independently_reaudits_every_cell_and_regenerates_the_inputs(clean_run):
    report = h.audit_json(h.run_audit(clean_run))
    assert report["status"] == "PASS" and report["mode"] == "final"
    assert report["cells_reaudited"] == 20 and report["cells_trusted_without_reaudit"] == 0
    assert report["input_blocks_verified"] == 4 and report["input_blocks_regenerated"] == 4
    assert report["lifecycle_complete"] and report["scientifically_complete"]
    assert report["plan_reconstructed_cells"] == 20


def test_paired_inputs_are_shared_across_curvature_and_unrelated_arms_do_not_depend_on_validation_size(
        clean_run, sizes_run):
    inputs = clean_run / "inputs"
    a, b = inputs / "rep000_gm1", inputs / "rep000_gp1"
    for shared in ("observable/gw_events_observed.csv", "truth/gw_event_truth.csv", "truth/parent_truth.csv"):
        pa, pb = pd.read_csv(a / shared), pd.read_csv(b / shared)
        if shared == "truth/parent_truth.csv":  # the inclusion probabilities legitimately differ by curvature
            assert np.array_equal(pa["redshift"], pb["redshift"])
        else:
            assert (a / shared).read_bytes() == (b / shared).read_bytes()
    assert (a / "observable/catalogue_observed.csv").read_bytes() != (b / "observable/catalogue_observed.csv").read_bytes()
    # Arms A-C never read the validation sample, so their curves cannot depend on its size.
    for arm in h.ARMS[:3]:
        x = np.load(sizes_run / "cells" / h.cell_id(0, 1.0, 60, arm) / "log_likelihood.npz")
        y = np.load(sizes_run / "cells" / h.cell_id(0, 1.0, 90, arm) / "log_likelihood.npz")
        assert np.array_equal(x["log_likelihood"], y["log_likelihood"]), arm
    d60 = np.load(sizes_run / "cells" / h.cell_id(0, 1.0, 60, D) / "log_likelihood.npz")["log_likelihood"]
    d90 = np.load(sizes_run / "cells" / h.cell_id(0, 1.0, 90, D) / "log_likelihood.npz")["log_likelihood"]
    assert not np.array_equal(d60, d90), "the estimated-probability arm must respond to the validation sample"


# --------------------------------------------------------------------------------------------------
# Golden master: the per-cell pipeline reproduces the legacy five-arm child
# --------------------------------------------------------------------------------------------------
def legacy_child(out_dir, row, degree):
    cmd = [sys.executable, str(SMOKE), "--seed", str(row["analysis_seed"]), "--event-seed", str(row["event_seed"]),
           "--validation-seed", str(row["validation_seed"]),
           "--validation-sample-seed", str(row["validation_sample_seed"]), "--n-parent", str(row["n_parent"]),
           "--n-detected", str(row["n_detected"]), "--validation-frame", str(row["validation_frame"]),
           "--validation-sizes", "60", "--curvature-gamma", str(row["gamma"]),
           "--curvature-beta", str(row["curvature_beta"]), "--inclusion-degree", str(degree),
           "--h0-true", repr(row["h0_true"]), "--h0-prior-min", str(row["h0_prior_min"]),
           "--h0-prior-max", str(row["h0_prior_max"]), "--h0-points", str(row["h0_points"]),
           "--scott-multiplier", str(row["scott_multiplier"]), "--quadrature-order", str(row["quadrature_order"]),
           "--sigma-mpc", str(row["sigma_mpc"]), "--detection-threshold-mpc", str(row["detection_threshold_mpc"]),
           "--output-dir", str(out_dir)]
    proc = subprocess.run(cmd, capture_output=True, text=True, env=h.make_env(), timeout=600)
    assert proc.returncode == 0, proc.stderr[-2000:]


@pytest.fixture(scope="module")
def degree_two_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("degree_two") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, extra=["--inclusion-degree", "2"])
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


@pytest.mark.parametrize("degree", [1, 2])
def test_golden_master_cells_reproduce_the_legacy_five_arm_child(degree, mini_run, degree_two_run, tmp_path):
    run = mini_run if degree == 1 else degree_two_run
    plan = {r["cell_id"]: r for r in h.checkpoint(run)["planned_cells"]}
    row = plan[h.cell_id(0, 1.0, 60, D)]
    assert row["inclusion_model_degree"] == degree
    legacy_dir = tmp_path / "legacy"
    legacy_child(legacy_dir, row, degree)
    # identical shared inputs, byte for byte
    inputs = run / "inputs" / "rep000_gp1"
    for rel in ("observable/catalogue_observed.csv", "observable/gw_events_observed.csv", "truth/parent_truth.csv",
                "truth/gw_event_truth.csv", "truth/gw_generation_trace_truth.csv",
                "truth/validation_frame_truth.csv", "observable/validation_n60.csv"):
        assert (inputs / rel).read_bytes() == (legacy_dir / rel).read_bytes(), rel
    legacy = np.load(legacy_dir / "results" / "log_likelihoods.npz")
    summaries = pd.read_csv(legacy_dir / "results" / "posterior_summaries.csv", float_precision="round_trip")
    diagnostics = pd.read_csv(legacy_dir / "results" / "weight_diagnostics.csv", float_precision="round_trip")
    bandwidths = pd.read_csv(legacy_dir / "results" / "realized_bandwidths.csv", float_precision="round_trip")
    worst = 0.0
    for arm in h.ARMS:
        cid = h.cell_id(0, 1.0, 60, arm)
        cell = np.load(run / "cells" / cid / "log_likelihood.npz")
        result = json.loads((run / "cells" / cid / "cell_result.json").read_text())
        diff = float(np.max(np.abs(cell["log_likelihood"] - legacy[f"{arm}_n60"])))
        worst = max(worst, diff)
        assert diff <= 1e-12, (arm, diff)
        ref = summaries[(summaries.arm == arm) & (summaries.validation_size == 60)].iloc[0]
        for field in ("posterior_median", "q025", "q05", "q16", "q84", "q95", "q975", "median_error"):
            assert abs(result["summary"][field] - float(ref[field])) <= 1e-10, (arm, field)
        dref = diagnostics[(diagnostics.arm == arm) & (diagnostics.validation_size == 60)].iloc[0]
        for field, value in result["diagnostics"].items():
            if field in dref.index and isinstance(value, float):
                assert abs(value - float(dref[field])) <= 1e-9 * max(1.0, abs(float(dref[field]))), (arm, field)
        bref = bandwidths[(bandwidths.arm == arm) & (bandwidths.validation_size == 60)].sort_values("node")
        got = sorted(result["bandwidths"], key=lambda b: b["node"])
        assert [b["node"] for b in got] == list(bref["node"])
        assert np.allclose([b["realized_bandwidth_redshift"] for b in got],
                           bref["realized_bandwidth_redshift"], rtol=1e-12, atol=0)
    assert worst <= 1e-12


# --------------------------------------------------------------------------------------------------
# Failure isolation
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def one_arm_failed(tmp_path_factory):
    out = tmp_path_factory.mktemp("one_arm") / "run"
    spec = h.fault("after_weights", exception="ArithmeticError", replicate=0, gamma=1.0, validation_size=60, arm=D)
    proc = h.run_runner(out, h.DESIGN_STD, faults=[spec])
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


def test_one_arm_failure_invalidates_no_unrelated_cell(one_arm_failed, clean_run):
    failing = h.cell_id(0, 1.0, 60, D)
    statuses = h.statuses(one_arm_failed)
    assert Counter(statuses.values()) == {"SUCCESS": 19, "FAILED": 1} and statuses[failing] == "FAILED"
    row = h.ledger(one_arm_failed)[failing]
    assert row["reason_code"] == "CHILD_PROCESS_ERROR" and "injected fault" in row["reason_detail"]
    assert row["audit_status"] == "NOT_RUN" and row["completed_at"] and row["started_at"]
    assert not (one_arm_failed / "cells" / failing).exists(), "a FAILED cell owns no committed bundle"
    # Optimizer/numerical failures are deterministic: never retried, never reclassified as NON_EVALUABLE.
    names = [e["event"] for e in h.events_for(one_arm_failed, failing)]
    assert names == ["attempt_started", "attempt_failed"]
    ok = [c for c, s in statuses.items() if s == "SUCCESS"]
    h.assert_cells_identical(one_arm_failed, clean_run, ok, ignore_fault_flag=True)


def test_pairwise_contrasts_survive_an_unrelated_third_arm_failure(one_arm_failed):
    contrasts = read(one_arm_failed, "paired_contrasts.csv")
    block = contrasts[(contrasts.replicate == 0) & (contrasts.gamma == 1.0)]
    assert set(zip(block.arm, block.reference_arm)) == {
        (h.ARMS[1], h.ARMS[0]), (h.ARMS[1], h.ARMS[2]), (h.ARMS[2], h.ARMS[0]), (h.ARMS[2], h.ARMS[2]),
        (E, h.ARMS[0]), (E, h.ARMS[2])}, "only pairs involving the failed arm D may disappear"
    other = contrasts[~((contrasts.replicate == 0) & (contrasts.gamma == 1.0))]
    assert Counter(zip(other.replicate, other.gamma)) == {(0, -1.0): 8, (1, -1.0): 8, (1, 1.0): 8}


def test_failed_cell_is_counted_in_every_denominator(one_arm_failed):
    denominators = read(one_arm_failed, "paired_denominators.csv")
    d_rows = denominators[(denominators.arm == D) & (denominators.gamma == 1.0)]
    assert set(d_rows.planned_pairs) == {2} and set(d_rows.eligible_pairs) == {1}
    assert set(d_rows.excluded_failed) == {1} and set(d_rows.excluded_non_evaluable) == {0}
    assert set(denominators[denominators.arm != D].eligible_pairs).issubset({2})
    assert (denominators.planned_pairs == denominators[
        ["eligible_pairs", "excluded_failed", "excluded_non_evaluable", "excluded_not_run"]].sum(axis=1)).all()
    metrics = read(one_arm_failed, "aggregate_metrics.csv")
    d = metrics[(metrics.arm == D) & (metrics.gamma == 1.0)].iloc[0]
    assert (d.planned_replicates, d.successful_replicates, d.failed_replicates) == (2, 1, 1)
    assert d.failure_inclusive_rmse_upper > d.failure_inclusive_rmse_lower, "failures must widen the bounds"


def test_the_final_audit_accepts_an_accounted_failure_but_never_calls_the_run_scientifically_complete(one_arm_failed):
    report = audit_with_faults(one_arm_failed)
    assert report["status"] == "PASS" and report["artifact_integrity"] == "PASS"
    assert report["lifecycle_complete"] is True and report["scientifically_complete"] is False
    assert report["status_counts"] == {"SUCCESS": 19, "FAILED": 1}
    manifest = json.loads((one_arm_failed / "manifest.json").read_text())
    assert manifest["status"] == "INCOMPLETE"
    # Without the explicit test flag the same run is refused: cells carry a fault-injection marker.
    refused = h.run_audit(one_arm_failed)
    assert refused.returncode != 0 and "fault injection" in refused.stderr


@pytest.fixture(scope="module")
def one_size_failed(tmp_path_factory):
    out = tmp_path_factory.mktemp("one_size") / "run"
    spec = h.fault("after_likelihood", exception="FloatingPointError", replicate=0, gamma=1.0, validation_size=90,
                   arm=E)
    proc = h.run_runner(out, h.DESIGN_SIZES, faults=[spec])
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


def test_one_validation_size_failure_does_not_touch_the_other_size(one_size_failed, sizes_run):
    failing = h.cell_id(0, 1.0, 90, E)
    statuses = h.statuses(one_size_failed)
    assert Counter(statuses.values()) == {"SUCCESS": 19, "FAILED": 1} and statuses[failing] == "FAILED"
    n60 = [c for c in statuses if "_n60_" in c]
    assert len(n60) == 10 and all(statuses[c] == "SUCCESS" for c in n60)
    h.assert_cells_identical(one_size_failed, sizes_run, [c for c in statuses if c != failing],
                             ignore_fault_flag=True)
    assert audit_with_faults(one_size_failed)["status"] == "PASS"


# --------------------------------------------------------------------------------------------------
# Determinism: worker count, execution order, retries, interruptions
# --------------------------------------------------------------------------------------------------
@pytest.fixture(scope="module")
def serial_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("serial") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, workers=1)
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


@pytest.fixture(scope="module")
def shuffled_run(tmp_path_factory):
    out = tmp_path_factory.mktemp("shuffled") / "run"
    proc = h.run_runner(out, h.DESIGN_MINI, workers=2, extra=["--shuffle-seed", "7"])
    assert proc.returncode == 0, proc.stderr[-3000:]
    return out


def test_results_are_bit_identical_across_worker_counts_and_execution_order(mini_run, serial_run, shuffled_run):
    cells = list(h.statuses(mini_run))
    assert len(cells) == 10
    h.assert_cells_identical(mini_run, serial_run, cells)
    h.assert_cells_identical(mini_run, shuffled_run, cells)
    assert h.checkpoint(mini_run)["plan_sha256"] == h.checkpoint(serial_run)["plan_sha256"] \
        == h.checkpoint(shuffled_run)["plan_sha256"]
    order = [e["cell_id"] for e in h.attempt_events(shuffled_run) if e["event"] == "attempt_started"]
    assert order != sorted(order), "the shuffle seed must actually change the execution order"
    for name in ("replicate_posterior_summaries.csv", "paired_contrasts.csv", "aggregate_metrics.csv"):
        assert (mini_run / name).read_bytes() == (shuffled_run / name).read_bytes(), name


def test_a_retried_cell_reproduces_the_first_attempt_bit_for_bit(mini_run, tmp_path):
    flaky = h.cell_id(0, 1.0, 60, E)
    spec = h.fault("after_likelihood", exception="MemoryError", max_attempt=1, replicate=0, gamma=1.0,
                   validation_size=60, arm=E)
    out = tmp_path / "retry"
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[spec])
    assert proc.returncode == 0, proc.stderr[-3000:]
    assert Counter(h.statuses(out).values()) == {"SUCCESS": 10}
    names = [e["event"] for e in h.events_for(out, flaky)]
    assert names == ["attempt_started", "attempt_failed", "retry_scheduled", "attempt_started", "committed"]
    failure = h.events_for(out, flaky, "attempt_failed")[0]
    assert failure["detail"]["retryable"] is True and failure["detail"]["terminal"] is False
    h.assert_cells_identical(out, mini_run, list(h.statuses(mini_run)), ignore_fault_flag=True)
    assert "attempt" not in json.loads((out / "cells" / flaky / "cell_result.json").read_text()), \
        "the attempt number must not leak into the scientific artifact"
    assert audit_with_faults(out)["status"] == "PASS"


def test_a_cell_that_keeps_failing_transiently_is_failed_after_the_attempt_budget(tmp_path):
    flaky = h.cell_id(1, 1.0, 60, h.ARMS[0])
    spec = h.fault("start", exception="MemoryError", replicate=1, gamma=1.0, validation_size=60, arm=h.ARMS[0])
    out = tmp_path / "exhausted"
    proc = h.run_runner(out, h.DESIGN_MINI, faults=[spec], extra=["--max-attempts", "3"])
    assert proc.returncode == 0, proc.stderr[-3000:]
    statuses = h.statuses(out)
    assert statuses[flaky] == "FAILED" and Counter(statuses.values()) == {"SUCCESS": 9, "FAILED": 1}
    started = [e for e in h.events_for(out, flaky, "attempt_started")]
    assert [e["attempt"] for e in started] == [1, 2, 3]
    assert h.events_for(out, flaky, "attempt_failed")[-1]["detail"]["terminal"] is True
    assert audit_with_faults(out)["status"] == "PASS"


def test_degree_one_and_degree_two_share_identical_paired_inputs(mini_run, degree_two_run):
    p1 = h.checkpoint(mini_run)["planned_cells"]
    p2 = h.checkpoint(degree_two_run)["planned_cells"]
    assert [r["shared_inputs_sha256"] for r in p1] == [r["shared_inputs_sha256"] for r in p2]
    for field in ("analysis_seed", "event_seed", "validation_seed", "validation_sample_seed", "h0_true"):
        assert [r[field] for r in p1] == [r[field] for r in p2], field
    assert {r["inclusion_model_degree"] for r in p1} == {1} and {r["inclusion_model_degree"] for r in p2} == {2}
    # Arms that do not use the fitted model are unchanged by its degree.
    for arm in h.ARMS[:3]:
        cid = h.cell_id(0, 1.0, 60, arm)
        a = np.load(mini_run / "cells" / cid / "log_likelihood.npz")["log_likelihood"]
        b = np.load(degree_two_run / "cells" / cid / "log_likelihood.npz")["log_likelihood"]
        assert np.array_equal(a, b), arm


# --------------------------------------------------------------------------------------------------
# NON_EVALUABLE semantics (frozen, declared, audited)
# --------------------------------------------------------------------------------------------------
def test_mixed_outcomes_are_accounted_exactly_and_non_evaluable_cells_pass_the_artifact_audit(mixed_run):
    ledger = h.ledger(mixed_run)
    assert Counter(r["status"] for r in ledger.values()) == {"SUCCESS": 5, "NON_EVALUABLE": 5}
    non_evaluable = {c for c, r in ledger.items() if r["status"] == "NON_EVALUABLE"}
    assert {ledger[c]["reason_code"] for c in non_evaluable} == {"SUPPORT_BOUNDARY_MODE"}
    assert {ledger[c]["audit_status"] for c in non_evaluable} == {"PASS"}
    report = h.audit_json(h.run_audit(mixed_run))
    assert report["status"] == "PASS" and report["artifact_integrity"] == "PASS"
    assert report["status_counts"] == {"SUCCESS": 5, "NON_EVALUABLE": 5}
    assert report["lifecycle_complete"] is True and report["scientifically_complete"] is False
    summaries = read(mixed_run, "replicate_posterior_summaries.csv")
    assert len(summaries) == 5
    for cid in non_evaluable:
        rep, arm = ledger[cid]["replicate"], ledger[cid]["arm"]
        assert summaries[(summaries.replicate == rep) & (summaries.arm == arm)].empty, \
            "an unavailable estimand must not have a posterior-summary row"
    evidence = read(mixed_run, "non_evaluable_evidence.csv")
    assert len(evidence) == 5 and set(evidence.reason_code) == {"SUPPORT_BOUNDARY_MODE"}
    assert all(json.loads(e)["peak_at_lower_bound"] or json.loads(e)["peak_at_upper_bound"]
               for e in evidence.evidence_json)
    assert all(json.loads(p) == {"enabled_rules": ["SUPPORT_BOUNDARY_MODE"], "version": "nev-v1"}
               for p in evidence.protocol_json)


def test_non_evaluable_cells_stay_in_the_denominators_and_out_of_the_contrasts(mixed_run):
    ledger = h.ledger(mixed_run)
    denominators = read(mixed_run, "paired_denominators.csv")
    assert (denominators.excluded_non_evaluable > 0).any() and (denominators.excluded_failed == 0).all()
    assert (denominators.planned_pairs == denominators[
        ["eligible_pairs", "excluded_failed", "excluded_non_evaluable", "excluded_not_run"]].sum(axis=1)).all()
    contrasts = read(mixed_run, "paired_contrasts.csv")
    for row in contrasts.itertuples():
        for arm in (row.arm, row.reference_arm):
            assert ledger[h.cell_id(row.replicate, row.gamma, row.validation_size, arm)]["status"] == "SUCCESS"
    metrics = read(mixed_run, "aggregate_metrics.csv")
    assert metrics.non_evaluable_replicates.sum() == 5 and metrics.successful_replicates.sum() == 5
    assert (metrics.planned_replicates == 2).all(), "denominators stay at the planned replicate count"


def test_the_default_protocol_declares_no_rule_so_no_cell_can_be_non_evaluable(clean_run):
    provenance = json.loads((clean_run / "run_provenance.json").read_text())
    assert provenance["design"]["non_evaluable_protocol"] == {"enabled_rules": [], "version": "nev-v1"}
    assert "NON_EVALUABLE" not in h.statuses(clean_run).values()


@pytest.mark.parametrize("rule", ["PREDECLARED_WEIGHT_INSTABILITY", "NONFINITE_LIKELIHOOD",
                                  "INVALID_POSTERIOR_NORMALIZATION", "MADE_UP_RULE"])
def test_forbidden_or_unknown_rules_cannot_be_frozen_into_a_run(rule, tmp_path):
    out = tmp_path / "bad_rule"
    proc = h.run_runner(out, h.DESIGN_MINI, rules=rule)
    assert proc.returncode != 0
    assert "cannot produce NON_EVALUABLE" in proc.stderr or "unsupported non-evaluable rule" in proc.stderr
    assert not (out / "cell_lifecycle_checkpoint.json").exists(), "nothing may be planned for an invalid protocol"


# --------------------------------------------------------------------------------------------------
# Concurrency between whole runners
# --------------------------------------------------------------------------------------------------
def test_a_second_runner_on_the_same_directory_is_refused_while_the_first_is_running(tmp_path):
    out = tmp_path / "contended"
    first = subprocess.Popen(h.runner_args(out, h.DESIGN_STD, workers=2), stdout=subprocess.PIPE,
                             stderr=subprocess.PIPE, text=True, env=h.make_env())
    try:
        deadline = time.time() + 120
        while time.time() < deadline and not (out / "attempt_log.jsonl").exists():
            time.sleep(0.2)
        assert (out / "attempt_log.jsonl").exists(), "the first runner never started executing cells"
        second = h.run_runner(out, h.DESIGN_STD, workers=2, resume=True)
        assert second.returncode != 0 and "another runner" in second.stderr
    finally:
        stdout, stderr = first.communicate(timeout=600)
    assert first.returncode == 0, stderr[-2000:]
    report = h.audit_json(h.run_audit(out))
    assert report["status"] == "PASS" and report["status_counts"] == {"SUCCESS": 20}
    started = Counter(e["cell_id"] for e in h.attempt_events(out) if e["event"] == "attempt_started")
    assert set(started.values()) == {1}, "the refused runner must not have executed any cell"
