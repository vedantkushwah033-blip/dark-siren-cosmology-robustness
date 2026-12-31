"""Independent audit of ONE committed (replicate, gamma, validation_size, arm) cell.

The auditor reconstructs the cell from the raw shared inputs without importing
the production likelihood, weight builder, KDE or posterior normalizer. It
re-hashes the shared inputs with its own implementation, re-derives the
simulation checks (catalogue/parent joins, quadratic DGP calibration, GW event
truth), rebuilds the logistic posterior with a separate damped-Newton solver,
and recomputes the arm's weights, host density, selected likelihood, posterior
quantiles, bandwidths and weight diagnostics. It also re-derives the cell's
lifecycle classification from the frozen NON_EVALUABLE protocol.

What is verified, and how (the report's ``array_verification`` lists this per stored array; an array
without a declared verification method fails the audit, so the claims cannot silently drift):

* RECONSTRUCTED from raw inputs by this file's own implementation: both grids, every host density
  (independent reflected weighted KDE, bandwidth, normalisation), the selected-likelihood curves, Arm E node
  likelihoods and detection efficiencies, the inclusion-posterior mode/nodes/weights, posterior quantiles,
  bandwidths, weight diagnostics and the frozen-protocol lifecycle classification.
* DECLARATION CHECK only: ``merger_weight_grid`` must be exactly the declared flat merger-rate weight (all
  ones). That is a check against the declared model, not a physical derivation of a merger rate.
* DIAGNOSTIC ONLY (reported, never a pass/fail gate): the analytic ``target_density``, lambda(z) w(z)
  normalised on the grid, recomputed here from the data-generating constants. The worker does not store it;
  the integrated absolute error of each KDE against it measures density accuracy, which is not H0 calibration.

Exit codes: 0 PASS, 3 audit failure (never retried), 5 transient I/O error.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib.util
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.integrate import trapezoid
from scipy.special import expit, logsumexp

_HERE = Path(__file__).resolve().parent
_spec = importlib.util.spec_from_file_location("_dsr_smoke_auditor", _HERE / "audit_quadratic_five_arm_smoke.py")
_smoke = importlib.util.module_from_spec(_spec)
sys.modules.setdefault("_dsr_smoke_auditor", _smoke)
_spec.loader.exec_module(_smoke)

ARMS = ("A_catalogue_only", "B_parent_oracle", "C_known_probability_ipw",
        "D_map_plugin_ipw", "E_uncertainty_integrated_ipw")
CENTER, SCALE = 0.205, 0.195
Z_MIN, Z_MAX, Z_POINTS = 0.01, 0.40, 501
SUPPORTED_RULES = frozenset({"SUPPORT_BOUNDARY_MODE"})
RESULT_KEYS = frozenset({
    "schema_version", "cell_id", "plan_cell_sha256", "inputs_sha256", "key", "status",
    "reason_code", "reason_detail", "evidence", "non_evaluable_protocol", "summary",
    "diagnostics", "bandwidths", "provenance", "fault_injection_active", "files"})
BUNDLE_FILES = frozenset({"cell_result.json", "log_likelihood.npz", "audit_report.json"})


class AuditFailure(AssertionError):
    """The cell bundle, its inputs or its classification fail independent checks."""


def _require(condition: bool, message: str) -> None:
    if not condition:
        raise AuditFailure(message)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def canonical_sha(value) -> str:
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode("utf-8")).hexdigest()


def inputs_dir_name(replicate: int, gamma: float) -> str:
    return f"rep{int(replicate):03d}_g{float(gamma):+g}".replace("+", "p").replace("-", "m")


def load_plan_row(checkpoint_path: Path, cell_id: str) -> dict:
    """Return the frozen plan row for a cell plus its block's validation sizes."""
    checkpoint = json.loads(Path(checkpoint_path).read_text(encoding="utf-8"))
    plan = checkpoint["planned_cells"]
    _require(checkpoint.get("plan_sha256") == canonical_sha(plan), "checkpoint plan hash mismatch")
    rows = [r for r in plan if r["cell_id"] == cell_id]
    _require(len(rows) == 1, f"cell id must appear exactly once in the plan: {cell_id}")
    row = dict(rows[0])
    row["_design_sizes"] = sorted({int(r["validation_size"]) for r in plan
                                   if r["replicate"] == row["replicate"] and r["gamma"] == row["gamma"]})
    return row


def expected_generation(row: dict) -> dict:
    """Generation parameters implied by the frozen plan row (independent of production code)."""
    return {
        "analysis_seed": int(row["analysis_seed"]), "event_seed": int(row["event_seed"]),
        "validation_seed": int(row["validation_seed"]),
        "validation_sample_seed": int(row["validation_sample_seed"]),
        "n_parent": int(row["n_parent"]), "n_detected": int(row["n_detected"]),
        "validation_frame": int(row["validation_frame"]),
        "validation_sizes": [int(n) for n in row["_design_sizes"]],
        "h0_true": float(row["h0_true"]), "sigma_mpc": float(row["sigma_mpc"]),
        "detection_threshold_mpc": float(row["detection_threshold_mpc"]),
        "curvature_gamma": float(row["gamma"]), "curvature_beta": float(row["curvature_beta"]),
    }


def verify_inputs_manifest(inputs_dir: Path) -> str:
    """Re-hash every shared-input file with this auditor's own implementation."""
    inputs_dir = Path(inputs_dir)
    manifest = json.loads((inputs_dir / "inputs_manifest.json").read_text(encoding="utf-8"))
    files = {}
    for relative, meta in manifest["files"].items():
        path = inputs_dir / relative
        _require(path.is_file(), f"shared-input file missing: {relative}")
        _require(path.stat().st_size == int(meta["bytes"]), f"shared-input size mismatch: {relative}")
        _require(sha256_file(path) == meta["sha256"], f"shared-input hash mismatch: {relative}")
        files[relative] = meta["sha256"]
    on_disk = {str(p.relative_to(inputs_dir)).replace("\\", "/") for p in inputs_dir.rglob("*") if p.is_file()}
    _require(on_disk - {"inputs_manifest.json"} == set(files), "shared-input directory has unmanifested or missing files")
    digest = canonical_sha({"schema": 1, "files": dict(sorted(files.items()))})
    _require(digest == manifest.get("inputs_sha256"), "shared-input digest does not match its manifest")
    return digest


def audit_shared_inputs(inputs_dir: Path, row: dict) -> dict:
    """Independently verify the raw simulation inputs; return the arrays cells need."""
    digest = verify_inputs_manifest(inputs_dir)
    _require(digest == row["shared_inputs_sha256"], "shared inputs differ from the immutable plan digest")
    config = json.loads((Path(inputs_dir) / "inputs_config.json").read_text(encoding="utf-8"))
    generation = expected_generation(row)
    _require(config["generation"] == generation, "persisted generation parameters differ from the plan")
    calibration = config["quadratic_calibration"]
    _require(float(calibration["gamma"]) == generation["curvature_gamma"]
             and float(calibration["beta"]) == generation["curvature_beta"],
             "quadratic calibration does not match the planned curvature")

    def read(name: str) -> pd.DataFrame:
        return pd.read_csv(Path(inputs_dir) / name, float_precision="round_trip")

    parent = read("truth/parent_truth.csv")
    catalogue = read("observable/catalogue_observed.csv")
    events = read("observable/gw_events_observed.csv")
    frame_truth = read("truth/validation_frame_truth.csv")
    event_truth = read("truth/gw_event_truth.csv")
    trace = read("truth/gw_generation_trace_truth.csv")
    selected = trace.loc[trace["selected_as_event"] == 1].sort_values("attempt_id")
    threshold, sigma, h0_true = (generation["detection_threshold_mpc"], generation["sigma_mpc"],
                                 generation["h0_true"])
    _require(len(events) == generation["n_detected"] == len(event_truth) == len(selected),
             "detected-event row counts differ")
    _require(len(parent) == generation["n_parent"], "parent row count differs from the plan")
    _require(len(frame_truth) == generation["validation_frame"], "validation-frame size differs from the plan")
    _require(bool(np.all(events["distance_mpc"].to_numpy(float) >= threshold)),
             "an observed event fails the declared GW detection threshold")
    expected_ids = set(parent.loc[parent["retained"] == 1, "object_id"].astype(int))
    _require(set(catalogue["object_id"].astype(int)) == expected_ids and len(catalogue) == len(expected_ids),
             "observable catalogue does not match retained parent IDs")
    _require(np.array_equal(events["event_id"].to_numpy(int), event_truth["event_id"].to_numpy(int)),
             "GW event observable/truth IDs differ")
    _smoke._assert_close(events["distance_mpc"].to_numpy(float), selected["distance_mpc"].to_numpy(float),
                         "observed GW distances versus selected generation trace")
    _require(np.array_equal(event_truth["host_object_id"].to_numpy(int), selected["host_object_id"].to_numpy(int)),
             "GW event host IDs disagree with the selected generation trace")
    joined_events = event_truth.merge(parent[["object_id", "redshift"]], left_on="host_object_id",
                                      right_on="object_id", suffixes=("_event", "_parent"),
                                      validate="many_to_one")
    _smoke._assert_close(joined_events["host_redshift"].to_numpy(float),
                         joined_events["redshift"].to_numpy(float), "GW host-redshift truth join")
    _smoke._assert_close(joined_events["latent_mean_distance_mpc"].to_numpy(float),
                         _smoke.C_KM_S * joined_events["redshift"].to_numpy(float) / h0_true,
                         "GW latent distance truth")
    joined = catalogue.merge(parent[["object_id", "redshift", "inclusion_probability"]], on="object_id",
                             suffixes=("_observed", "_truth"), validate="one_to_one")
    _smoke._assert_close(joined["redshift_observed"].to_numpy(float), joined["redshift_truth"].to_numpy(float),
                         "catalogue redshift join")
    catalogue_z = joined["redshift_observed"].to_numpy(float)

    alpha, beta, gamma = (float(calibration[k]) for k in ("alpha", "beta", "gamma"))
    x2_center = float(calibration["x2_center"])
    z_cal = np.linspace(Z_MIN, Z_MAX, 20001)
    intensity = latent_intensity(z_cal)
    x_cal = (z_cal - CENTER) / SCALE
    norm = float(trapezoid(intensity, z_cal))
    _smoke._assert_close(x2_center, float(trapezoid(intensity * x_cal ** 2, z_cal) / norm),
                         "quadratic parent-law x2 centering")
    rate = float(trapezoid(intensity * expit(alpha + beta * x_cal + gamma * (x_cal ** 2 - x2_center)), z_cal) / norm)
    _smoke._assert_close(rate, float(calibration["target_rate"]), "quadratic retention calibration")
    _smoke._assert_close(rate, float(calibration["achieved_rate"]), "quadratic achieved retention rate")

    def probability(z):
        x = (np.asarray(z, dtype=float) - CENTER) / SCALE
        return expit(alpha + beta * x + gamma * (x ** 2 - x2_center))

    _smoke._assert_close(parent["inclusion_probability"].to_numpy(float), probability(parent["redshift"]),
                         "quadratic parent inclusion probabilities")
    _smoke._assert_close(frame_truth["inclusion_probability"].to_numpy(float),
                         probability(frame_truth["redshift"]), "quadratic validation inclusion probabilities")
    true_probability = probability(catalogue_z)
    _smoke._assert_close(joined["inclusion_probability"].to_numpy(float), true_probability,
                         "catalogue truth inclusion probabilities")

    previous = None
    for size in generation["validation_sizes"]:
        validation = read(f"observable/validation_n{size}.csv")
        _require(len(validation) == size, f"validation size mismatch at n={size}")
        merged = validation.merge(frame_truth[["frame_id", "redshift", "retained"]], left_on="validation_id",
                                  right_on="frame_id", suffixes=("_observable", "_truth"), validate="one_to_one")
        _smoke._assert_close(merged["redshift_observable"].to_numpy(float), merged["redshift_truth"].to_numpy(float),
                             f"validation redshift join n={size}")
        _require(np.array_equal(merged["retained_observable"].to_numpy(int), merged["retained_truth"].to_numpy(int)),
                 f"validation retention join n={size}")
        ids = validation["validation_id"].to_numpy(int)
        _require(previous is None or np.array_equal(previous, ids[:len(previous)]),
                 "validation samples are not nested prefixes")
        previous = ids
    return {"parent": parent, "catalogue_z": catalogue_z, "true_probability": true_probability,
            "distances": events["distance_mpc"].to_numpy(float), "calibration": calibration,
            "sigma": sigma, "threshold": threshold, "h0_true": h0_true, "digest": digest}


def latent_intensity(z: np.ndarray) -> np.ndarray:
    """Latent parent galaxy intensity lambda(z): flat floor plus two Gaussian over-densities."""
    return (1.0 + 2.2 * np.exp(-0.5 * ((z - 0.105) / 0.025) ** 2)
            + 1.6 * np.exp(-0.5 * ((z - 0.275) / 0.040) ** 2))


def analytic_target_density(z_grid: np.ndarray) -> np.ndarray:
    """Host density every correct arm estimates: lambda(z) times the base host weight, normalised on the grid."""
    target = latent_intensity(z_grid) * (1.0 + 1.5 * (z_grid - Z_MIN) / (Z_MAX - Z_MIN))
    return target / float(trapezoid(target, z_grid))


def check_density(stored: np.ndarray, z_grid: np.ndarray, target: np.ndarray, label: str) -> float:
    """Hard gates (finite, positive, unit mass) and the diagnostic IAE against the analytic target."""
    stored = np.asarray(stored, dtype=float)
    _require(stored.shape == z_grid.shape, f"{label}: density has the wrong shape")
    _require(bool(np.all(np.isfinite(stored))) and bool(np.all(stored > 0)), f"{label}: density is not finite and positive")
    mass = float(trapezoid(stored, z_grid))
    _require(abs(mass - 1.0) <= 1e-9, f"{label}: density is not normalised on the redshift grid (mass {mass!r})")
    return float(trapezoid(np.abs(stored - target), z_grid))


ARRAY_VERIFICATION = {
    "H0_grid": "reconstructed",
    "redshift_grid": "reconstructed",
    "merger_weight_grid": "declaration_check_only: exactly the declared flat merger-rate weight (all ones)",
    "log_likelihood": "reconstructed",
    "density": "reconstructed (independent KDE) + normalisation gate; IAE vs analytic target is diagnostic only",
    "density_nodes": "reconstructed (independent KDE per node) + normalisation gate",
    "node_log_likelihood": "reconstructed",
    "node_log_efficiency": "reconstructed",
    "posterior_nodes": "reconstructed (independent damped-Newton inclusion posterior)",
    "posterior_mode": "reconstructed (independent damped-Newton inclusion posterior)",
    "posterior_weights": "reconstructed (independent damped-Newton inclusion posterior)",
}


def _diagnostics(weights: np.ndarray) -> dict:
    scaled = weights / np.max(weights)
    total = float(np.sum(scaled))
    normalized = scaled / total
    ess = total * total / float(np.sum(scaled * scaled))
    positive = normalized[normalized > 0]
    ordered = np.sort(normalized)[::-1]
    n1, n5 = max(1, int(np.ceil(0.01 * weights.size))), max(1, int(np.ceil(0.05 * weights.size)))
    return {"kish_ess": ess, "kish_ess_fraction": ess / weights.size,
            "entropy_ess": float(np.exp(-np.sum(positive * np.log(positive)))),
            "maximum_normalized_weight": float(ordered[0]),
            "top_1_percent_mass": float(np.sum(ordered[:n1])), "top_5_percent_mass": float(np.sum(ordered[:n5]))}


def _expected_arrays(arm: str) -> set:
    base = {"H0_grid", "redshift_grid", "merger_weight_grid", "log_likelihood"}
    return base | {"A_catalogue_only": {"density"}, "B_parent_oracle": {"density"},
                   "C_known_probability_ipw": {"density"},
                   "D_map_plugin_ipw": {"density", "posterior_nodes", "posterior_mode", "posterior_weights"},
                   "E_uncertainty_integrated_ipw": {"density_nodes", "node_log_likelihood", "node_log_efficiency",
                                                    "posterior_nodes", "posterior_mode", "posterior_weights"}}[arm]


def classify(protocol: dict, curve: np.ndarray) -> tuple[str, dict]:
    """Independent NON_EVALUABLE classification from a frozen protocol and a stored curve."""
    rules = list(protocol["enabled_rules"])
    _require(set(rules) <= SUPPORTED_RULES, f"protocol enables an unsupported or forbidden rule: {rules}")
    if "SUPPORT_BOUNDARY_MODE" in rules:
        peak = float(np.max(curve))
        low, high = bool(curve[0] == peak), bool(curve[-1] == peak)
        if low or high:
            return "SUPPORT_BOUNDARY_MODE", {"grid_points": int(curve.size), "peak_at_lower_bound": low,
                                             "peak_at_upper_bound": high}
    return "", {}


def audit_cell(row: dict, inputs_dir: Path, cell_dir: Path, *, allow_fault_injection: bool = False,
               shared: dict | None = None) -> dict:
    cell_dir, arm = Path(cell_dir), str(row["arm"])
    _require(arm in ARMS, f"unknown arm {arm}")
    names = {p.name for p in cell_dir.iterdir()}
    _require({"cell_result.json", "log_likelihood.npz"} <= names and names <= BUNDLE_FILES,
             f"unexpected bundle contents: {sorted(names)}")
    result = json.loads((cell_dir / "cell_result.json").read_text(encoding="utf-8"))
    _require(set(result) == RESULT_KEYS, "cell_result.json has an unexpected field set")
    plain_row = {k: v for k, v in row.items() if not k.startswith("_")}
    _require(result["schema_version"] == 1, "unsupported cell result schema")
    _require(result["cell_id"] == row["cell_id"], "cell id mismatch")
    _require(result["plan_cell_sha256"] == canonical_sha(plain_row), "plan row hash mismatch")
    _require(result["key"] == {"replicate": int(row["replicate"]), "gamma": float(row["gamma"]),
                               "validation_size": int(row["validation_size"]), "arm": arm}, "cell key mismatch")
    _require(result["inputs_sha256"] == row["shared_inputs_sha256"], "inputs hash mismatch")
    _require(bool(result["fault_injection_active"]) is False or allow_fault_injection,
             "cell was produced with test fault injection active")
    protocol = json.loads(row["non_evaluable_protocol_json"])
    _require(result["non_evaluable_protocol"] == protocol, "stored protocol differs from the frozen plan protocol")
    meta = result["files"]
    _require(set(meta) == {"log_likelihood.npz"}, "unexpected files manifest")
    npz_path = cell_dir / "log_likelihood.npz"
    _require(npz_path.stat().st_size == int(meta["log_likelihood.npz"]["bytes"])
             and sha256_file(npz_path) == meta["log_likelihood.npz"]["sha256"], "log_likelihood.npz hash mismatch")
    provenance = result["provenance"]
    _require(len(str(provenance.get("code_sha256", ""))) == 64 and "environment" in provenance,
             "code provenance is missing")

    shared = shared or audit_shared_inputs(inputs_dir, row)
    h0_true, sigma, threshold = shared["h0_true"], shared["sigma"], shared["threshold"]
    catalogue_z, distances, parent = shared["catalogue_z"], shared["distances"], shared["parent"]
    n = int(row["validation_size"])
    prior_min, prior_max = float(row["h0_prior_min"]), float(row["h0_prior_max"])
    _require(prior_min < prior_max and prior_min <= h0_true <= prior_max, "H0 truth outside declared prior support")
    h0_grid = np.linspace(prior_min, prior_max, int(row["h0_points"]))
    z_grid = np.linspace(Z_MIN, Z_MAX, Z_POINTS)
    rate = np.ones_like(z_grid)
    multiplier = float(row["scott_multiplier"])
    degree = int(row["inclusion_model_degree"])
    archive = np.load(npz_path)
    _require(set(archive.files) == _expected_arrays(arm), f"unexpected arrays for {arm}: {sorted(archive.files)}")
    _smoke._assert_close(archive["H0_grid"], h0_grid, "H0 grid")
    _smoke._assert_close(archive["redshift_grid"], z_grid, "redshift grid")
    _smoke._assert_close(archive["merger_weight_grid"], rate, "merger weight grid")
    _require(np.array_equal(archive["merger_weight_grid"], np.ones(Z_POINTS)),
             "merger_weight_grid is not exactly the declared flat merger-rate weight")
    unverified = sorted(set(archive.files) - set(ARRAY_VERIFICATION))
    _require(not unverified, f"stored arrays without a declared verification method: {unverified}")
    target = analytic_target_density(z_grid)
    density_iae = {}

    parent_z = parent["redshift"].to_numpy(float)
    parent_base = 1.0 + 1.5 * (parent_z - 0.01) / 0.39
    catalogue_base = 1.0 + 1.5 * (catalogue_z - 0.01) / 0.39
    expected_bandwidths, diag = {}, {"validation_size": n, "arm": arm}

    def host_density(sample, weights):
        return _smoke._independent_density(z_grid, sample, weights, rate, multiplier)

    def bandwidth(sample, weights):
        return _smoke._independent_bandwidth(sample, weights, Z_MIN, Z_MAX, multiplier)

    if arm in ("D_map_plugin_ipw", "E_uncertainty_integrated_ipw"):
        validation = pd.read_csv(Path(inputs_dir) / f"observable/validation_n{n}.csv", float_precision="round_trip")
        x2c = float(shared["calibration"]["x2_center"]) if degree == 2 else 0.0
        mode_ref, _, nodes_ref, weights_ref = _smoke._independent_inclusion_quadrature(
            validation["redshift"].to_numpy(float), validation["retained"].to_numpy(int),
            order=int(row["quadrature_order"]), center=CENTER, scale=SCALE, degree=degree, quadratic_center=x2c)
        mode, nodes, q = archive["posterior_mode"], archive["posterior_nodes"], archive["posterior_weights"]
        _require(mode.shape == (degree + 1,) and nodes.shape[1] == degree + 1, "unexpected inclusion model dimension")
        _require(bool(np.isclose(np.sum(q), 1.0)) and bool(np.all(q >= 0)), "invalid coefficient quadrature weights")
        _require(bool(np.allclose(mode, mode_ref, rtol=2e-8, atol=2e-9)), "independent inclusion posterior mode mismatch")
        _require(bool(np.allclose(nodes, nodes_ref, rtol=2e-7, atol=2e-8)), "independent quadrature nodes mismatch")
        _require(bool(np.allclose(q, weights_ref, rtol=2e-7, atol=2e-9)), "independent quadrature weights mismatch")
        x = (catalogue_z - CENTER) / SCALE
        features = [np.ones_like(x), x] + ([x * x - x2c] if degree == 2 else [])
        design = np.column_stack(features)

    if arm != "E_uncertainty_integrated_ipw":
        if arm == "A_catalogue_only":
            sample, weights = catalogue_z, catalogue_base
        elif arm == "B_parent_oracle":
            sample, weights = parent_z, parent_base
        elif arm == "C_known_probability_ipw":
            sample, weights = catalogue_z, catalogue_base / shared["true_probability"]
        else:
            p_map = expit(design @ mode)
            _require(bool(np.all(p_map > 0)), "non-positive estimated inclusion probability")
            sample, weights = catalogue_z, catalogue_base / p_map
        density = host_density(sample, weights)
        _smoke._assert_close(archive["density"], density, f"{arm} independently reconstructed KDE")
        density_iae["density"] = check_density(archive["density"], z_grid, target, f"{arm} density")
        reference, _ = _smoke._selected_kde_log_likelihood(h0_grid, z_grid, density, distances, sigma, threshold)
        expected_bandwidths[-1] = bandwidth(sample, weights)
        diag.update(_diagnostics(weights))
    else:
        p_nodes = expit(design @ nodes.T).T
        _require(bool(np.all(p_nodes > 0)), "non-positive estimated inclusion probability")
        densities, node_ll, node_eff, node_diag = [], [], [], []
        for index, probability in enumerate(p_nodes):
            weights = catalogue_base / probability
            expected_bandwidths[index] = bandwidth(catalogue_z, weights)
            density = host_density(catalogue_z, weights)
            densities.append(density)
            ll, eff = _smoke._selected_kde_log_likelihood(h0_grid, z_grid, density, distances, sigma, threshold)
            node_ll.append(ll)
            node_eff.append(eff)
            node_diag.append(_diagnostics(weights))
        node_ll, node_eff = np.asarray(node_ll), np.asarray(node_eff)
        positive = q > 0
        # Joint-likelihood integration BEFORE H0 normalisation (never an average of posteriors).
        reference = logsumexp(node_ll[positive] + np.log(q[positive, None]), axis=0)
        _smoke._assert_close(archive["density_nodes"], np.asarray(densities), "E node KDEs")
        node_iae = [check_density(row_, z_grid, target, f"E node {i} density")
                    for i, row_ in enumerate(archive["density_nodes"])]
        density_iae["density_nodes_mean"] = float(np.mean(node_iae))
        density_iae["density_nodes_max"] = float(np.max(node_iae))
        density_iae["density_nodes_posterior_weighted"] = float(np.sum(q * np.asarray(node_iae)))
        _smoke._assert_close(archive["node_log_likelihood"], node_ll, "E node likelihoods")
        _smoke._assert_close(archive["node_log_efficiency"], node_eff, "E node detection efficiencies")
        diag.update({"quadrature_ess": float(1.0 / np.sum(q * q)),
                     "minimum_node_kish_ess": min(d["kish_ess"] for d in node_diag),
                     "maximum_node_top_5_percent_mass": max(d["top_5_percent_mass"] for d in node_diag),
                     "quadrature_nodes": len(node_diag)})

    stored = archive["log_likelihood"]
    _smoke._assert_close(stored, reference, f"{arm} log likelihood")
    max_difference = float(np.max(np.abs(stored - reference)))

    stored_diag = result["diagnostics"]
    _require(set(stored_diag) == set(diag), f"diagnostic key set differs: {sorted(stored_diag)}")
    for key, value in diag.items():
        if isinstance(value, str) or key in ("validation_size", "quadrature_nodes"):
            _require(stored_diag[key] == value, f"diagnostic {key} mismatch")
        else:
            _require(bool(np.isclose(stored_diag[key], value, rtol=1e-9, atol=1e-12)), f"diagnostic {key} mismatch")
    stored_bw = result["bandwidths"]
    _require(len(stored_bw) == len(expected_bandwidths) and
             {int(b["node"]) for b in stored_bw} == set(expected_bandwidths), "bandwidth table incomplete")
    for entry in stored_bw:
        _require(entry["arm"] == arm and entry["validation_size"] == n, "bandwidth identity mismatch")
        _require(bool(np.isclose(float(entry["realized_bandwidth_redshift"]), expected_bandwidths[int(entry["node"])],
                                 rtol=2e-10, atol=2e-12)), f"realized KDE bandwidth mismatch node={entry['node']}")

    summary = result["summary"]
    expected = {"posterior_median": 0.50, "q025": 0.025, "q05": 0.05, "q16": 0.16, "q84": 0.84,
                "q95": 0.95, "q975": 0.975}
    _require(set(summary) == {"validation_size", "arm", "h0_true", "median_error", *expected}, "summary key set differs")
    _require(summary["arm"] == arm and summary["validation_size"] == n and float(summary["h0_true"]) == h0_true,
             "summary identity mismatch")
    for field, q_level in expected.items():
        value = _smoke._posterior_quantile(h0_grid, reference, q_level)
        _require(bool(np.isclose(float(summary[field]), value, rtol=2e-9, atol=2e-9)),
                 f"posterior summary {field} mismatch")
    _require(bool(np.isclose(float(summary["median_error"]), float(summary["posterior_median"]) - h0_true,
                             rtol=1e-12, atol=1e-12)), "median error mismatch")

    reason, evidence = classify(protocol, stored)
    expected_status = "NON_EVALUABLE" if reason else "SUCCESS"
    _require(result["status"] == expected_status and result["reason_code"] == reason,
             f"lifecycle classification {result['status']}/{result['reason_code']!r} disagrees with the "
             f"frozen protocol, which implies {expected_status}/{reason!r}")
    _require(result["evidence"] == evidence, "NON_EVALUABLE evidence differs from the frozen-rule evidence")
    return {"status": "PASS", "schema_version": 1, "cell_id": row["cell_id"],
            "result_status": expected_status, "reason_code": reason,
            "cell_result_sha256": sha256_file(cell_dir / "cell_result.json"),
            "log_likelihood_sha256": meta["log_likelihood.npz"]["sha256"],
            "inputs_sha256": shared["digest"], "plan_cell_sha256": result["plan_cell_sha256"],
            "maximum_log_likelihood_absolute_difference": max_difference,
            "array_verification": {name: ARRAY_VERIFICATION[name] for name in sorted(archive.files)},
            "density_iae_vs_analytic_target_diagnostic_only": density_iae,
            "scope": "Independent raw-input reconstruction of this one cell; the frozen NON_EVALUABLE "
                     "protocol is re-applied. Lifecycle state of other cells is not consulted."}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--checkpoint", type=Path, required=True)
    parser.add_argument("--cell-id", required=True)
    parser.add_argument("--inputs-dir", type=Path, required=True)
    parser.add_argument("--cell-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--allow-fault-injection", action="store_true")
    args = parser.parse_args()
    import os
    hook = os.environ.get("DSR_TEST_AUDITOR_TRANSIENT_CELLS", "")
    if hook and not args.allow_fault_injection:
        # Fail closed: a stray test-only variable must not be able to steer (or silence) a real audit.
        print(json.dumps({"kind": "audit_failure", "message": "test-only DSR_TEST_AUDITOR_TRANSIENT_CELLS is set "
                          "but --allow-fault-injection was not given; refusing to audit"}), file=sys.stderr)
        return 3
    if args.cell_id in hook.split(","):
        # Test-only hook: simulates an auditor *process* failure (never a PASS), for lifecycle tests.
        print(json.dumps({"kind": "transient", "message": "injected auditor process failure"}), file=sys.stderr)
        return 5
    try:
        row = load_plan_row(args.checkpoint, args.cell_id)
        report = audit_cell(row, args.inputs_dir, args.cell_dir, allow_fault_injection=args.allow_fault_injection)
    except (FileNotFoundError, IsADirectoryError, NotADirectoryError):
        print(json.dumps({"kind": "audit_failure", "message": "required file missing"}), file=sys.stderr)
        return 3
    except (OSError, MemoryError) as exc:
        print(json.dumps({"kind": "transient", "error_class": type(exc).__name__, "message": str(exc)[:500]}),
              file=sys.stderr)
        return 5
    except Exception as exc:  # fail closed: any other defect is an audit failure
        print(json.dumps({"kind": "audit_failure", "error_class": type(exc).__name__, "message": str(exc)[:1500]}),
              file=sys.stderr)
        return 3
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False) + "\n", encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
