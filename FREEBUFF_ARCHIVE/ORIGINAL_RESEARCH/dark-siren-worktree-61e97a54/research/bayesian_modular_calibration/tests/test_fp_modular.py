import math, sys, pathlib
import numpy as np, pytest
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / "code"))
from fp_modular import *
from scipy.special import gammaln, betaln

D = Stratum(c=40, v=30, r=12)

@pytest.mark.parametrize("prior", [Prior(2, 3, 0, 0), Prior(2, 3, 2.0, 0.05), Prior(.7, 1.3, 0.5, 0.2)])
def test_all_pmfs_normalise(prior):
    for f in (posterior_u_joint, posterior_u_cut, posterior_u_plugin):
        pmf, tail = f(prior, D, umax=20000)
        assert abs(pmf.sum() + tail - 1) < 1e-9 or abs(pmf.sum() - 1) < 1e-9

def test_scale_invariant_joint_equals_cut():           # Theorem 2
    pj, _ = posterior_u_joint(Prior(2, 3, 0, 0), D, 20000); pc, _ = posterior_u_cut(Prior(2, 3, 0, 0), D, 20000)
    assert np.max(np.abs(pj - pc)) < 1e-12

def test_feedback_nonzero_with_proper_prior():          # Theorem 2(ii): joint != cut when rho>0
    pr = Prior(2, 3, 2.0, 0.05)
    pj, _ = posterior_u_joint(pr, D, 5000); pc, _ = posterior_u_cut(pr, D, 5000)
    assert np.abs(pj - pc).sum() > 1e-2

def test_closed_form_moments_match_pmf():               # Theorem 3
    pmf, _ = posterior_u_cut(Prior(2, 3, 0, 0), D, 200000)
    m, v = pmf_moments(pmf); cm, cv = scale_invariant_cut_moments(D.c, 2 + D.r, 3 + D.v - D.r)
    assert abs(m - cm) / cm < 1e-6 and abs(v - cv) / cv < 1e-4

def test_jensen_ordering_mean_and_variance():           # Theorem 3(iii)
    pr = Prior(2, 3, 0, 0)
    cm, cv = scale_invariant_cut_moments(D.c, 2 + D.r, 3 + D.v - D.r)
    pm, pv = plugin_scale_invariant_moments(D.c, (2 + D.r) / (5 + D.v))
    assert cm > pm and cv > pv

def test_plugin_matches_horvitz_thompson_form():
    pmf, _ = posterior_u_plugin(Prior(2, 3, 0, 0), D, 20000)
    m, v = pmf_moments(pmf); pm, pv = plugin_scale_invariant_moments(D.c, 14 / 35)
    assert abs(m - pm) < 1e-8 and abs(v - pv) < 1e-6

def test_integrability_boundary_alpha_le_1():           # Theorem 3(ii): alpha=1 -> infinite mean; pmf has power-law tail
    pmf, tail = posterior_u_cut(Prior(1, 1, 0, 0), Stratum(c=10, v=5, r=0), umax=20000)
    assert tail > 1e-4 or pmf[-1] > 1e-9       # heavy tail still carries mass at 20000

def test_quadrature_matches_adaptive_integration():
    from scipy import integrate
    from scipy.stats import beta
    pr = Prior(2, 3, 2.0, 0.3); al, be = beta_posterior_params(pr, D)
    pmf, _ = posterior_u_cut(pr, D, 300, n_quad=300)
    for u in (0, 10, 60):
        ref = integrate.quad(lambda p: beta.pdf(p, al, be) * math.exp(gammaln(u + pr.s + D.c) - gammaln(pr.s + D.c) - gammaln(u + 1)
              + (pr.s + D.c) * math.log((pr.rho + p) / (1 + pr.rho)) + u * math.log1p(-(pr.rho + p) / (1 + pr.rho))), 0, 1, epsrel=1e-12)[0]
        assert abs(pmf[u] - ref) / ref < 1e-9

def test_bayes_coverage_joint_near_nominal_and_plugin_worse():
    pr = Prior(2, 3, 2.0, 0.2)
    cj, mass = bayes_coverage(pr, 6, "joint", cmax=140, umax=140); cp, _ = bayes_coverage(pr, 6, "plugin", cmax=140, umax=140)
    assert mass > 0.999 and cj >= 0.95 - 1e-3 and cp < cj - 0.02

def test_frame_proportion_fpc_exact():                  # Theorem 4
    for a, b, n, M, r in [(1, 1, 4, 12, 1), (2, 3, 6, 20, 2), (1, 2, 10, 10, 3)]:
        assert abs(frame_proportion_variance(a, b, n, M)(r) - frame_proportion_variance_bruteforce(a, b, n, M, r)) < 1e-12

def test_census_validation_has_zero_variance():         # n = M
    assert frame_proportion_variance(2, 3, 10, 10)(4) == 0.0

def test_invalid_inputs():
    with pytest.raises(ValueError): Prior(1, 1, 1.0, 0.0)
    with pytest.raises(ValueError): Stratum(1, 3, 4)
    with pytest.raises(ValueError): posterior_u_joint(Prior(1, 1, 0, 0), Stratum(0, 5, 2))   # c=0 with scale-invariant prior
    with pytest.raises(ValueError): posterior_u_plugin(Prior(1, 1, 0, 0), Stratum(3, 5, 0), estimator="mle")
