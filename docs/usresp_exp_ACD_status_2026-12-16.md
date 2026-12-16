# Experiments A (pilot), C, D and literature checks — status 2026-12-16

Branch `research/usresp-darksiren-hiddenhost-20261215`. New files only. Code: `usresp_darksiren/exp2/` (`core.py`, `detect_boot.py`, `prior_avg.py`, `run_CD.sh`). Results: `usresp_darksiren/results/expA_pilot/`, `expC/`, `expD/`. Same generator/likelihood as `hh_model.py`/`mc_multi.py` (truth-tied sigma, sigma treated as known; hidden host z=0.035 unless stated).

## A — fitted-null parametric bootstrap (PILOT ONLY, preliminary)
Design: truth 70, hidden host 0.035, noise 5%/10%, f=0 and 0.30, n=5,10,30,100, 20 replicates, B=200 bootstrap data sets, seed 4001, alpha=0.05; statistics: KS and Cramer-von Mises of PIT values at the posterior-mode of the omitted model (coarse grid 0.1); standard-interval coverage on the same data (grid 0.025).
Cost: 12.6 s wall for 20 reps x 4 n x B=200 (4 jobs on 2 cores) = about 0.64 s per replicate summed over n (n=100: 0.45 s). 2,000 reps ~ 21 min per cell.
Preliminary (SE up to 0.11 — NOT evidence): false-positive rate at f=0: KS 0.05, 0.00, 0.05, 0.05 for n=5,10,30,100 (5% noise). Power at f=0.30, KS: 5% noise 0.30/0.50/0.95/1.00; 10% noise 0.30/0.25/0.65/1.00 (n=5/10/30/100). Standard 95% coverage in the same data: 0.50/0.35/0.00/0.00 (5%), 0.80/0.65/0.15/0.00 (10%). Power is similar to the earlier oracle-calibrated KS run (0.33/0.58/0.95/1.00 and 0.23/0.38/0.77/1.00).

## C and D — prior-averaged coverage, completed (one seed per cell; 4,000 reps for prior [50,90], 4,800 for [40,100]; truths stratified-uniform over the prior; hidden host 0.035; n=1,5,10,30,100)
Seeds: C 5000+i, D 6000+i (cell order in `run_CD.sh`). sigma modes: `fixed` (sigma at truth 70; matched model for oracle) and `tied` (repo convention). Max Monte-Carlo SE of a prior average ~0.0035; per-bin SE ~0.01–0.016.
Prior-averaged 95% coverage, f=0.30 (n=1,5,10,30,100):
- 5% noise, fixed, omitted: C 0.751/0.390/0.200/0.029/0.005; D 0.821/0.389/0.214/0.028/0.005. Oracle: C 0.954/0.948/0.952/0.950/0.952.
- 10% noise, fixed, omitted: C 0.885/0.724/0.582/0.275/0.054; D 0.893/0.701/0.573/0.292/0.077.
- 20% noise, fixed, omitted: C 0.949/0.938/0.928/0.897/0.819; D 0.944/0.923/0.898/0.833/0.699. With tied sigma at 20%: ~0.95 at all n (both priors).
- f=0 omitted: 0.942–0.958 everywhere (nominal).
- Check: C fixed 5% n=1 gives 0.751 vs exact quadrature 0.750 (Table 3 of the manuscript).
**Consequence:** the prior-averaged coverage of the omitted analysis collapses with n at 5% and 10% noise (0.005 and 0.05 at n=100). It stays near nominal only at 20% noise (all n for tied sigma; n<=10 for fixed sigma). The earlier manuscript wording implying that prior-averaged checks look acceptable under omission is NOT supported beyond 20% noise/n=1 and must be removed.
Boundary vs misspecification: oracle fixed-truth coverage by truth bin (10% noise, f=0.30): n=1 edge bins 0.86/0.84 (prior [50,90]) and 0.84/0.79 (prior [40,100]), interior 0.96-0.99; at n=10 and 100 every bin is 0.94-0.97 (D n=10 has one bin 0.99). So the oracle's fixed-truth variation is a small-n prior-boundary effect. The omitted analysis is far below nominal at all truths for n>=10 (D, 5%: <=0.32 for n=10; 0.00-0.06 for n=100), so the omission effect is not a boundary effect. Widening the prior raises the omitted n=1 prior average (0.751->0.821 at 5%) but not n=100.

## Literature checks (this session)
See `docs/usresp_literature_verification_2026-12-16.md`.
