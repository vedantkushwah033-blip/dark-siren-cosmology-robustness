import importlib.util
from pathlib import Path
import numpy as np

SCRIPT=Path(__file__).parents[1]/"scripts"/"run_paper3_exact_shared_latent_ppp.py"
spec=importlib.util.spec_from_file_location("paper3_exact",SCRIPT)
m=importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)

def test_partition_counts_bell_numbers():
    expected=[1,1,2,5,15,52]
    for n,b in enumerate(expected):
        assert sum(1 for _ in m.partitions(tuple(range(n))))==b

def test_ppp_coefficient_has_no_extra_mu_power():
    # For r=1 and large mu, the coefficient remains an expectation of a
    # denominator power; it must not grow like mu.
    c1=m.coefficient_C(20.0,8,4,1)
    c2=m.coefficient_C(20.0,8,4,2)
    assert 0<c1<1/9**4
    assert 0<c2<c1

def test_exact_shared_latent_likelihood_is_positive_and_finite():
    d=m.simulate(20261206)
    zq=np.linspace(m.Z_MIN,m.Z_MAX,160,endpoint=False)+(m.Z_MAX-m.Z_MIN)/320
    val=m.exact_shared_ppp_likelihood(d["d_obs"],d["sigma"],d["z_obs"],
                                      70.0,m.ALPHA_TRUE,m.BETA_TRUE,zq)
    assert np.isfinite(val) and val>0

def test_exact_shared_catalogue_marginal_matches_direct_monte_carlo():
    d=m.simulate(20261206)
    check=m.mc_check(d,seed=77123,draws=120000)
    assert abs(check["z_score"])<5.0
    assert abs(check["relative_difference"])<0.08

def test_reproducible_simulation_and_partition_support_for_shared_hosts():
    a=m.simulate(3333)
    b=m.simulate(3333)
    assert np.array_equal(a["z_parent"],b["z_parent"])
    assert np.array_equal(a["host_idx"],b["host_idx"])
    assert np.all(a["host_idx"]>=0)
    assert np.all(a["host_idx"]<a["n_parent"])
    # The partition expansion must include cases where multiple events share
    # the same missing galaxy, independent of whether this random draw repeats.
    assert any(len(block)>1 for part in m.partitions((0,1,2)) for block in part)
