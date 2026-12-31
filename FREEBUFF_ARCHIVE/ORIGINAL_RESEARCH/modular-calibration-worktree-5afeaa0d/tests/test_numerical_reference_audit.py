"""P4: independent numerical audit of the five-arm pipeline against brute-force references.

The references live in ``numerical_reference.py`` and import none of the production or auditor code. They re-derive
the target density (adaptive quadrature), the reflected weighted KDE (explicit sums), the selected per-event
likelihood (continuous quadrature and Monte Carlo), the H0 posterior quantiles, the Horvitz-Thompson inclusion
correction and, for Arm E, the *joint* integral over inclusion-coefficient uncertainty on a dense tensor grid.
Nothing in the frozen protocol is changed: where the pipeline differs from a reference the difference is measured
and bounded, never absorbed.
"""
from __future__ import annotations

import importlib.util
import types
from pathlib import Path

import numpy as np
import pytest
from scipy import integrate
from scipy.special import expit, logsumexp, ndtr
from scipy.stats import chi2, norm

import cell_pipeline_helpers as h
import numerical_reference as ref
from dark_siren_robustness import cell_execution as ce
from dark_siren_robustness.catalogue_density import estimate_host_density
from dark_siren_robustness.five_arm_kde_likelihood import _batched_density_likelihood
from dark_siren_robustness.generative_selection import catalogue_inclusion_probability, generate_synthetic_population
from dark_siren_robustness.h0_posterior import normalize_h0_posterior

ARMS = h.ARMS
QUANTILES = (0.025, 0.16, 0.5, 0.84, 0.975)


def _load_script(name):
    spec = importlib.util.spec_from_file_location(name, h.SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


CELL_AUDITOR = _load_script("audit_quadratic_five_arm_cell")
SMOKE_AUDITOR = _load_script("audit_quadratic_five_arm_smoke")


@pytest.fixture(scope="module")
def pipeline(mini_run):
    """The real inputs and plan rows of the frozen design (small catalogue), loaded the way the worker loads them."""
    rows = {r["cell_id"]: r for r in h.checkpoint(mini_run)["planned_cells"]}
    loaded = {}
    for replicate in (0, 1):
        row = rows[h.cell_id(replicate, 1.0, 60, ARMS[0])]
        inputs = ce.load_shared_inputs(mini_run / "inputs" / ce.inputs_directory_name(replicate, 1.0), 60,
                                       row["shared_inputs_sha256"])
        loaded[replicate] = (row, inputs)
    return loaded


def run_arm(pipeline, replicate, arm, **row_overrides):
    row, inputs = pipeline[replicate]
    return ce.compute_cell(inputs, dict(row, arm=arm, **row_overrides), ce.NonEvaluableProtocol())


def event_setup(pipeline, replicate):
    row, inputs = pipeline[replicate]
    return (np.linspace(ref.Z_MIN, ref.Z_MAX, ce.REDSHIFT_GRID_POINTS),
            np.linspace(row["h0_prior_min"], row["h0_prior_max"], int(row["h0_points"])),
            inputs.events["distance_mpc"].to_numpy(float), float(row["sigma_mpc"]),
            float(row["detection_threshold_mpc"]), float(row["scott_multiplier"]))


# --------------------------------------------------------------------------------------------------
# 1. Target-density reconstruction
# --------------------------------------------------------------------------------------------------
def test_the_auditors_analytic_target_matches_adaptive_quadrature_normalisation():
    z = np.linspace(ref.Z_MIN, ref.Z_MAX, ce.REDSHIFT_GRID_POINTS)
    exact = ref.quad_target_density(z)
    assert abs(float(integrate.trapezoid(exact, z)) - 1.0) < 2e-6  # the 501-point grid mass of the exact density
    relative = np.max(np.abs(CELL_AUDITOR.analytic_target_density(z) - exact) / exact)
    assert relative < 2e-6, relative


def test_the_generator_draws_hosts_from_the_density_the_auditor_treats_as_the_target():
    """lambda(z) * w(z) must be what the parent population times the base weights really is."""
    n = 400_000
    population = generate_synthetic_population(seed=11, event_seed=12, n_parent=n, n_detected=4)
    z = population["parent_truth"]["redshift"].to_numpy(float)
    weights = ref.base_weight(z)
    order = np.argsort(z)
    z_sorted, cumulative = z[order], np.cumsum(weights[order]) / np.sum(weights)
    probes = np.linspace(0.03, 0.39, 37)
    empirical = np.interp(probes, z_sorted, cumulative)
    exact = ref.target_cdf(probes)
    n_eff = np.sum(weights) ** 2 / np.sum(weights ** 2)
    assert np.max(np.abs(empirical - exact)) < 2.5 / np.sqrt(n_eff), np.max(np.abs(empirical - exact))


# --------------------------------------------------------------------------------------------------
# 2. KDE accuracy, merger-rate weighting applied exactly once, IPW normalisation invariance
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("seed,n,multiplier", [(1, 60, 0.7), (2, 155, 1.0), (3, 400, 1.5)])
def test_production_and_auditor_kdes_equal_the_brute_force_reflected_kde(seed, n, multiplier):
    rng = np.random.default_rng(seed)
    z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, 501)
    sample = rng.uniform(ref.Z_MIN, ref.Z_MAX, n)
    raw = rng.lognormal(0.0, 0.8, n)
    flat = np.ones_like(z_grid)
    expected = ref.reflected_kde(z_grid, sample, raw, multiplier)
    production = estimate_host_density(z_grid, sample, sample_weights=raw, scott_multiplier=multiplier)
    auditor = SMOKE_AUDITOR._independent_density(z_grid, sample, raw, flat, multiplier)
    assert np.max(np.abs(production - expected)) < 1e-9 and np.max(np.abs(auditor - expected)) < 1e-9
    # Raw weights are only defined up to a common factor: IPW normalisation must not move the density.
    scaled = estimate_host_density(z_grid, sample, sample_weights=raw * 7321.5, scott_multiplier=multiplier)
    assert np.max(np.abs(scaled - production)) < 1e-12
    assert abs(float(integrate.trapezoid(production, z_grid)) - 1.0) < 1e-12
    assert np.isclose(ref.scott_bandwidth(sample, raw, multiplier), SMOKE_AUDITOR._independent_bandwidth(
        sample, raw, ref.Z_MIN, ref.Z_MAX, multiplier), rtol=1e-12)


def test_a_non_flat_merger_rate_is_applied_exactly_once_and_a_double_weighting_would_be_detected():
    rng = np.random.default_rng(5)
    z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, 501)
    sample, raw = rng.uniform(ref.Z_MIN, ref.Z_MAX, 200), rng.lognormal(0.0, 0.5, 200)
    rate = (1.0 + z_grid / 0.2) ** 1.7
    once = ref.reflected_kde(z_grid, sample, raw, 1.0, merger_weight=rate)
    twice = ref.reflected_kde(z_grid, sample, raw, 1.0, merger_weight=rate ** 2)
    production = estimate_host_density(z_grid, sample, sample_weights=raw, merger_weight=rate, scott_multiplier=1.0)
    auditor = SMOKE_AUDITOR._independent_density(z_grid, sample, raw, rate, 1.0)
    assert np.max(np.abs(production - once)) < 1e-9 and np.max(np.abs(auditor - once)) < 1e-9
    assert np.max(np.abs(production - twice)) > 1e-2, "the check could not tell a single from a double weighting"


def test_the_frozen_pipeline_uses_a_flat_merger_rate_and_the_likelihood_applies_the_density_once(pipeline):
    for replicate in (0, 1):
        result = run_arm(pipeline, replicate, ARMS[0])
        assert np.array_equal(result.arrays["merger_weight_grid"], np.ones(ce.REDSHIFT_GRID_POINTS))
        z_grid, h0, distances, sigma, threshold, multiplier = event_setup(pipeline, replicate)
        # Numerator and efficiency both use the *same* single density; no further rate factor enters either.
        recomputed = ref.selected_log_likelihood(h0, z_grid, result.arrays["density"], distances, sigma, threshold)
        assert np.max(np.abs(recomputed - result.log_likelihood)) < 1e-10


def test_ipw_recovers_the_target_with_the_correct_sign_and_is_invariant_to_the_probability_scale():
    rng = np.random.default_rng(2026)
    z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, 501)
    fine = np.linspace(ref.Z_MIN, ref.Z_MAX, 40001)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (ref.latent_intensity(fine)[1:] + ref.latent_intensity(fine)[:-1]) * np.diff(fine))])
    parent = np.interp(rng.random(40_000), cdf / cdf[-1], fine)  # parents ~ lambda(z) as in the generator
    probability = catalogue_inclusion_probability(parent)
    kept = rng.random(parent.size) < probability
    z, p = parent[kept], probability[kept]
    base = ref.base_weight(z)
    target = ref.quad_target_density(z_grid)
    iae = lambda d: float(integrate.trapezoid(np.abs(d - target), z_grid))
    arm_a = estimate_host_density(z_grid, z, sample_weights=base, scott_multiplier=0.7)
    arm_c = estimate_host_density(z_grid, z, sample_weights=base, inclusion_probability=p, scott_multiplier=0.7)
    wrong_sign = estimate_host_density(z_grid, z, sample_weights=base * p, scott_multiplier=0.7)
    assert iae(arm_c) < 0.5 * iae(arm_a), (iae(arm_c), iae(arm_a))
    assert iae(wrong_sign) > iae(arm_a), "multiplying by p instead of dividing must make things worse"
    assert iae(arm_c) < 0.08
    # p is only identified up to a global factor in the *shape* of the density: p -> c p changes nothing.
    rescaled = estimate_host_density(z_grid, z, sample_weights=base, inclusion_probability=p * 0.37,
                                     scott_multiplier=0.7)
    assert np.max(np.abs(rescaled - arm_c)) < 1e-12
    reference = ref.reflected_kde(z_grid, z, base / p, 0.7)
    assert np.max(np.abs(arm_c - reference)) < 1e-9


# --------------------------------------------------------------------------------------------------
# 3. Selection function: direction, normalisation, and the per-event likelihood
# --------------------------------------------------------------------------------------------------
H0_TRUE, SIGMA, THRESHOLD = 70.0, 140.0, 250.0


def _target_sampler(rng, n):
    fine = np.linspace(ref.Z_MIN, ref.Z_MAX, 40001)
    density = ref.quad_target_density(fine)
    cdf = np.concatenate([[0.0], np.cumsum(0.5 * (density[1:] + density[:-1]) * np.diff(fine))])
    return np.interp(rng.random(n), cdf / cdf[-1], fine)


def test_selection_efficiency_and_selected_distance_law_match_the_generative_process_by_monte_carlo():
    """Detected iff the OBSERVED distance >= T. The likelihood's efficiency must be exactly that acceptance rate."""
    rng = np.random.default_rng(77)
    n = 800_000
    z = _target_sampler(rng, n)
    observed = rng.normal(ref.C_KM_S * z / H0_TRUE, SIGMA)
    accepted = observed >= THRESHOLD
    beta, _ = integrate.quad(lambda x: float(ref.quad_target_density(np.array([x]))[0]) *
                             ndtr((ref.C_KM_S * x / H0_TRUE - THRESHOLD) / SIGMA), ref.Z_MIN, ref.Z_MAX,
                             limit=400, epsabs=0, epsrel=1e-11)
    rate, standard_error = accepted.mean(), np.sqrt(beta * (1 - beta) / n)
    assert abs(rate - beta) < 4.0 * standard_error, (rate, beta)
    # The tempting wrong direction (detect nearby events) is excluded with overwhelming significance.
    wrong, _ = integrate.quad(lambda x: float(ref.quad_target_density(np.array([x]))[0]) *
                              ndtr((THRESHOLD - ref.C_KM_S * x / H0_TRUE) / SIGMA), ref.Z_MIN, ref.Z_MAX,
                              limit=400, epsabs=0, epsrel=1e-11)
    assert abs(rate - wrong) > 50.0 * standard_error
    # Law of the accepted distances: p(d | detected) = int f N(d; c z/H0, sigma) dz / beta on d >= T.
    edges = np.concatenate([np.linspace(THRESHOLD, 700.0, 10), [np.inf]])
    z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, 4001)
    density = ref.quad_target_density(z_grid)
    mean = ref.C_KM_S * z_grid / H0_TRUE
    cell_probability = np.array([
        ref.trapz(density * (norm.sf(lo, mean, SIGMA) - (norm.sf(hi, mean, SIGMA) if np.isfinite(hi) else 0.0)), z_grid)
        for lo, hi in zip(edges[:-1], edges[1:])]) / beta
    counts = np.histogram(observed[accepted], bins=edges)[0]
    expected = cell_probability * counts.sum()
    statistic = float(np.sum((counts - expected) ** 2 / expected))
    assert chi2.sf(statistic, df=len(counts) - 1) > 1e-4, (statistic, counts, expected)


def test_production_selected_likelihood_matches_continuous_adaptive_quadrature(pipeline):
    """Grid trapezoid (501 points) versus adaptive quadrature of the continuous integrals, on real events.

    Across the central 95 % of the posterior the two agree to ~5e-4 (a wrong normalisation, direction or Jacobian
    would show up at O(1)). Far in the H0 tails the integrands are dominated by the
    z = z_max end point (events whose distance implies z > z_max), so the O(h^2) trapezoid error reaches ~1e-2 in
    log L; that region carries likelihood weight below e^-20, which the redshift-grid convergence test shows
    does not move any posterior quantile. The tail error is bounded here as a regression guard.
    """
    z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, ce.REDSHIFT_GRID_POINTS)
    density = ref.quad_target_density(z_grid)
    density = density / ref.trapz(density, z_grid)  # the pipeline requires unit mass on its own grid
    function = lambda z: float(ref.quad_target_density(np.array([z]))[0])  # per-event L_j is scale-invariant
    distances = pipeline[0][1].events["distance_mpc"].to_numpy(float)
    sigma, threshold = float(pipeline[0][0]["sigma_mpc"]), float(pipeline[0][0]["detection_threshold_mpc"])
    sigmas = np.full(distances.shape, sigma)
    dense_h0 = np.linspace(30.0, 110.0, 321)
    dense_ll = _batched_density_likelihood(dense_h0, z_grid, density[None, :], distances, sigmas, threshold)[0][0]
    low, high = ref.posterior_quantiles(dense_h0, dense_ll, (0.025, 0.975))
    core = np.linspace(low, high, 6)
    tails = np.array([45.0, 70.0, 110.0])
    for label, h0, tolerance in (("posterior core", core, 2e-3), ("far tails", tails, 5e-2)):
        log_likelihood, log_efficiency = _batched_density_likelihood(h0, z_grid, density[None, :], distances, sigmas, threshold)
        expected_total = np.zeros(h0.size)
        for j, distance in enumerate(distances):
            for k, value in enumerate(h0):
                expected, beta = ref.quad_event_log_likelihood(value, function, distance, sigma, threshold)
                expected_total[k] += expected
                assert abs(float(np.exp(log_efficiency[0, j, k])) - beta) < 2e-6 * beta + 1e-12, label
        error = float(np.max(np.abs(log_likelihood[0] - expected_total)))
        assert error < tolerance, (label, error)


# --------------------------------------------------------------------------------------------------
# 4. Arms A-D equal the brute-force pipeline; H0 posterior construction and grid convergence
# --------------------------------------------------------------------------------------------------
@pytest.mark.parametrize("replicate", [0, 1])
def test_arms_a_to_d_equal_an_independent_brute_force_pipeline(replicate, pipeline):
    row, inputs = pipeline[replicate]
    z_grid, h0, distances, sigma, threshold, multiplier = event_setup(pipeline, replicate)
    catalogue = inputs.catalogue["redshift"].to_numpy(float)
    parent = inputs.parent_truth["redshift"].to_numpy(float)
    merged = inputs.catalogue.merge(inputs.parent_truth[["object_id", "inclusion_probability"]], on="object_id")
    validation = inputs.validation
    X, y = ref.design(validation["redshift"].to_numpy(float)), validation["retained"].to_numpy(float)
    mode, _ = ref.inclusion_mode_and_cov(X, y)
    cases = {
        ARMS[0]: (catalogue, ref.base_weight(catalogue)),
        ARMS[1]: (parent, ref.base_weight(parent)),
        ARMS[2]: (catalogue, ref.base_weight(catalogue) / merged["inclusion_probability"].to_numpy(float)),
        ARMS[3]: (catalogue, ref.base_weight(catalogue) / expit(ref.design(catalogue) @ mode)),
    }
    for arm, (sample, weights) in cases.items():
        production = run_arm(pipeline, replicate, arm)
        density = ref.reflected_kde(z_grid, sample, weights, multiplier)
        expected = ref.selected_log_likelihood(h0, z_grid, density, distances, sigma, threshold)
        assert np.max(np.abs(production.arrays["density"] - density)) < 1e-10, arm
        assert np.max(np.abs(production.log_likelihood - expected)) < 1e-10, arm
        expected_quantiles = ref.posterior_quantiles(h0, expected, QUANTILES)
        summary = [production.summary[k] for k in ("q025", "q16", "posterior_median", "q84", "q975")]
        assert np.max(np.abs(np.array(summary) - expected_quantiles)) < 1e-9, arm
    assert np.allclose(run_arm(pipeline, replicate, ARMS[3]).arrays["posterior_mode"], mode, rtol=1e-9, atol=1e-10)


def test_h0_posterior_construction_and_grid_convergence(pipeline):
    """Flat-prior posterior on the grid; the numerical error must vanish as the H0 grid is refined."""
    z_grid, _, distances, sigma, threshold, _ = event_setup(pipeline, 0)
    density = ref.quad_target_density(z_grid)
    density = density / ref.trapz(density, z_grid)
    sigmas = np.full(distances.shape, sigma)
    levels = (41, 81, 161, 321, 641, 1281)
    summary = {}
    for points in levels:
        grid = np.linspace(30.0, 110.0, points)
        log_likelihood = _batched_density_likelihood(grid, z_grid, density[None, :], distances, sigmas, threshold)[0][0]
        production = normalize_h0_posterior(grid, log_likelihood, prior_min=30.0, prior_max=110.0)
        brute = ref.posterior_quantiles(grid, log_likelihood, QUANTILES)
        assert np.max(np.abs(np.array([production.quantile(q) for q in QUANTILES]) - brute)) < 1e-9
        assert abs(float(integrate.trapezoid(production.density, grid)) - 1.0) < 1e-12
        summary[points] = brute
    error = {p: float(np.max(np.abs(summary[p] - summary[1281]))) for p in levels[:-1]}
    assert error[41] > error[161] > error[641] or error[641] < 1e-6, error
    assert error[161] < 0.05 and error[641] < 0.005, error
    assert error[41] / max(error[161], 1e-300) > 4.0 or error[161] < 1e-6, "second-order trapezoid convergence"


def test_redshift_grid_convergence_of_the_selected_likelihood_and_posterior(pipeline):
    _, _, distances, sigma, threshold, _ = event_setup(pipeline, 0)
    h0 = np.linspace(30.0, 110.0, 321)
    results = {}
    for points in (251, 501, 1001, 2001, 4001):
        z_grid = np.linspace(ref.Z_MIN, ref.Z_MAX, points)
        density = ref.quad_target_density(z_grid)
        density = density / ref.trapz(density, z_grid)  # unit mass on this very grid, as the pipeline requires
        results[points] = _batched_density_likelihood(h0, z_grid, density[None, :], distances,
                                                      np.full(distances.shape, sigma), threshold)[0][0]
    centered = {p: v - v.max() for p, v in results.items()}
    drift = {p: float(np.max(np.abs(centered[p] - centered[4001]))) for p in (251, 501, 1001, 2001)}
    # Trapezoid error is O(h^2): every halving of the spacing must cut the error by about four.
    assert drift[251] / drift[501] > 3.5 and drift[501] / drift[1001] > 3.5 and drift[1001] / drift[2001] > 3.5, drift
    quantiles = {p: ref.posterior_quantiles(h0, results[p], QUANTILES) for p in (251, 501, 1001, 4001)}
    width = quantiles[4001][-1] - quantiles[4001][0]
    effect = {p: float(np.max(np.abs(quantiles[p] - quantiles[4001]))) / width for p in (251, 501, 1001)}
    # What matters scientifically is the shift of the posterior summaries relative to the posterior width.
    assert effect[501] < 5e-4 and effect[251] > effect[501] > effect[1001], effect


# --------------------------------------------------------------------------------------------------
# 5. Arm E: joint marginalisation against a dense independent integral; D versus E propagation
# --------------------------------------------------------------------------------------------------
# (max |d centred logL|, max |d quantile| as a fraction of the 95 % posterior width), set per order from the
# expected geometric convergence of tensor Gauss-Hermite quadrature; 5 is the runner's default order.
ORDER_TOLERANCE = {3: (5e-2, 2e-3), 5: (2e-2, 5e-4), 7: (1e-3, 2e-4), 15: (1e-4, 1e-4)}


@pytest.mark.parametrize("replicate", [0, 1])
def test_arm_e_equals_the_dense_independent_joint_integral_and_converges_with_quadrature_order(replicate, pipeline):
    row, inputs = pipeline[replicate]
    z_grid, h0, distances, sigma, threshold, multiplier = event_setup(pipeline, replicate)
    catalogue = inputs.catalogue["redshift"].to_numpy(float)
    X = ref.design(inputs.validation["redshift"].to_numpy(float))
    y = inputs.validation["retained"].to_numpy(float)
    nodes, mass, _ = ref.dense_inclusion_grid(X, y, half_width_sd=7.0, points=31)
    assert abs(mass.sum() - 1.0) < 1e-12
    dense, _ = ref.dense_arm_e_log_likelihood(h0, z_grid, catalogue, nodes, mass, distances, sigma, threshold, multiplier)
    dense_q = ref.posterior_quantiles(h0, dense, QUANTILES)
    errors = {}
    for order, (tolerance_ll, tolerance_q) in ORDER_TOLERANCE.items():
        production = run_arm(pipeline, replicate, ARMS[4], quadrature_order=order)
        centered = (production.log_likelihood - production.log_likelihood.max()) - (dense - dense.max())
        quantile_error = np.max(np.abs(ref.posterior_quantiles(h0, production.log_likelihood, QUANTILES) - dense_q))
        errors[order] = (float(np.max(np.abs(centered))), float(quantile_error / (dense_q[-1] - dense_q[0])))
        assert errors[order][0] < tolerance_ll and errors[order][1] < tolerance_q, (order, errors)
    assert errors[3][0] > errors[5][0] > errors[7][0] > errors[15][0], f"no convergence in order: {errors}"


def test_arm_e_collapses_to_arm_d_when_the_inclusion_posterior_is_a_point_mass(pipeline, monkeypatch):
    real = ce.fit_inclusion_posterior_quadrature

    def point_mass(*args, **kwargs):
        posterior = real(*args, **kwargs)
        fields = {name: getattr(posterior, name) for name in posterior.__dataclass_fields__}
        fields.update(nodes=posterior.mode[None, :], weights=np.array([1.0]), quadrature_ess=1.0)
        return types.SimpleNamespace(**fields)

    monkeypatch.setattr(ce, "fit_inclusion_posterior_quadrature", point_mass)
    arm_d = run_arm(pipeline, 0, ARMS[3])
    arm_e = run_arm(pipeline, 0, ARMS[4])
    assert np.max(np.abs(arm_e.log_likelihood - arm_d.log_likelihood)) < 1e-12
    assert np.max(np.abs(arm_e.arrays["density_nodes"][0] - arm_d.arrays["density"])) < 1e-13


def test_arm_e_is_the_joint_integral_equivalently_the_evidence_weighted_mixture_of_node_posteriors(pipeline):
    """L_E = sum_k q_k L_k(H0) is a mixture of the normalised node posteriors with weights q_k Z_k (not q_k)."""
    for replicate in (0, 1):
        production = run_arm(pipeline, replicate, ARMS[4], quadrature_order=7)
        node_ll, q = production.arrays["node_log_likelihood"], production.arrays["posterior_weights"]
        z_grid, h0, distances, sigma, threshold, multiplier = event_setup(pipeline, replicate)
        joint = logsumexp(node_ll + np.log(q)[:, None], axis=0)
        assert np.max(np.abs(production.log_likelihood - joint)) < 1e-12
        # The product over events sits inside the quadrature: node curves are rebuilt from scratch.
        inside = np.array([ref.selected_log_likelihood(h0, z_grid, d, distances, sigma, threshold)
                           for d in production.arrays["density_nodes"]])
        assert np.max(np.abs(inside - node_ll)) < 1e-10
        shifted = node_ll - node_ll.max()
        evidence = np.array([ref.trapz(np.exp(row), h0) for row in shifted])
        posteriors = np.exp(shifted) / evidence[:, None]
        weights = q * evidence
        weights = weights / weights.sum()
        mixture = weights @ posteriors
        direct = np.exp(production.log_likelihood - production.log_likelihood.max())
        direct = direct / ref.trapz(direct, h0)
        assert np.max(np.abs(mixture - direct)) < 1e-10, "Arm E is not the evidence-weighted node-posterior mixture"
        # Mixture quantiles are convex combinations of component CDFs: they cannot leave the node-wise range.
        node_q = np.array([ref.posterior_quantiles(h0, row, QUANTILES) for row in node_ll])
        e_q = ref.posterior_quantiles(h0, production.log_likelihood, QUANTILES)
        assert np.all(e_q >= node_q.min(axis=0) - 1e-9) and np.all(e_q <= node_q.max(axis=0) + 1e-9)


# --------------------------------------------------------------------------------------------------
# 6. A forged scientific array cannot pass even when every hash is refreshed
# --------------------------------------------------------------------------------------------------
VICTIM = h.cell_id(1, 1.0, 60, ARMS[3])


def _rewrite_arrays(out: Path, mutate) -> None:
    directory = out / "cells" / VICTIM
    with np.load(directory / "log_likelihood.npz") as archive:
        arrays = {name: archive[name] for name in archive.files}
    mutate(arrays)
    ce.write_deterministic_npz(directory / "log_likelihood.npz", arrays)
    new_sha = h.sha256_bytes((directory / "log_likelihood.npz").read_bytes())
    size = (directory / "log_likelihood.npz").stat().st_size
    h.rewrite_json(directory / "cell_result.json", lambda r: r["files"].__setitem__(
        "log_likelihood.npz", {"bytes": size, "sha256": new_sha}))
    result_sha = h.sha256_bytes((directory / "cell_result.json").read_bytes())
    h.rewrite_json(directory / "audit_report.json", lambda r: r.update(
        cell_result_sha256=result_sha, log_likelihood_sha256=new_sha))
    h.refresh_aggregate_manifest(out)


def _non_flat_rate(arrays):
    arrays["merger_weight_grid"] = 1.0 + arrays["redshift_grid"]


def _flat_rate_off_by_one_ulp_scale(arrays):
    arrays["merger_weight_grid"] = arrays["merger_weight_grid"] * (1.0 + 1e-13)


def _density_replaced_by_the_analytic_oracle(arrays):
    arrays["density"] = ref.quad_target_density(arrays["redshift_grid"])
    arrays["density"] = arrays["density"] / ref.trapz(arrays["density"], arrays["redshift_grid"])


def _density_nudged_but_renormalised(arrays):
    z = arrays["redshift_grid"]
    bump = arrays["density"] * (1.0 + 1e-6 * np.sin(40.0 * z))
    arrays["density"] = bump / ref.trapz(bump, z)


@pytest.mark.parametrize("attack,fragment", [
    (_non_flat_rate, "merger weight grid differs"),
    (_flat_rate_off_by_one_ulp_scale, "merger_weight_grid is not exactly the declared flat merger-rate weight"),
    (_density_replaced_by_the_analytic_oracle, "independently reconstructed KDE differs"),
    (_density_nudged_but_renormalised, "independently reconstructed KDE differs"),
], ids=lambda value: value.__name__.strip("_") if callable(value) else None)
def test_a_forged_array_with_refreshed_hashes_is_rejected_by_the_independent_reconstruction(
        attack, fragment, mini_run, tmp_path):
    out = h.copy_run(mini_run, tmp_path / "forged_array")
    _rewrite_arrays(out, attack)
    proc = h.run_audit(out)
    assert proc.returncode != 0, "a forged scientific array was accepted"
    assert f"{VICTIM}: independent re-audit rejected the committed cell:" in proc.stderr and fragment in proc.stderr, \
        proc.stderr[-700:]
