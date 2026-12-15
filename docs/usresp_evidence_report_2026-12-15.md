# USRESP dark-siren hidden-host paper: evidence report (15 Dec 2026)

Branch `research/usresp-darksiren-hiddenhost-20261215`, created from source revision `ecb26088`. Only new files were added. All code is in `usresp_darksiren/`.
Status: **evidence is partly verified; the paper is NOT ready.** Raw-archive verification, the official rules, and the 2/3-event and larger-n evidence are still open (section 8).

## 1. Verified results and what "verified" means
| Item | Result | Strength |
|---|---|---|
| Independent likelihood reimplementation (`hh_model.py`, no import of repo code) vs `posterior_h0`/`posterior_summary` | 1,200 random (truth, noise, f, z_h, arm) draws: max |density diff| 2.8e-16, max interval-endpoint diff 4e-14 | Strong |
| Regeneration of the surface experiment at seed 20261029, 200 reps | 86,400 fits, 21,600 observations, 432 cell-arm summaries, 1,296 contrasts reproduced; equal-cell means match the 26-Oct table to the printed 3 decimals | Verifies code and seed, **not** the archived raw files |
| Raw GitHub artifacts 12696905126, 12696226361, 12695694723 | **Not downloaded.** The sandbox gets HTTP 403 from the Azure blob host. They expire 2027-01-24 | Blocked: user must upload the zips |
| Assumption-sensitivity and prior-support experiments | Not yet regenerated | Open |

The 38,400 observations and 278,400 fits figures come from the earlier checkpoint. Only the surface part (21,600 and 86,400) has been reproduced here.
Unresolved: the oracle (`hidden_host_modelled`) arm regenerated at `ecb26088` equals the 26-Oct table, which is marked superseded for arms with missing_weight>0. My independent likelihood agrees with the code at `ecb26088`, and the exact quadrature agrees with the simulated oracle arm (section 5). So the current numbers are internally consistent. Why a pre-correction table matches is **not explained**.

## 2. Pseudo-true H0 (omitted-host model)
Setting: listed hosts z=(0.02,0.04), weights (0.7,0.3), hidden host z_h with fraction f, truth H0*. Let ell(H0;d) be the log-likelihood of the omitted-host model and g the true mixture (with hidden host). The pseudo-true value is H0† = argmax E_g[ell], the Kullback–Leibler projection (Kleijn–van der Vaart 2012; White 1982).
Derivation (well-separated, Gaussian limit, u=1/H0, sigma fixed): a listed host k contributes -½(c z_k (u−u*)/σ)² with weight (1−f)v_k. The hidden observation is attributed to the nearest listed host j and contributes -½(c(z_h u* − z_j u)/σ)². Stationarity in u gives

  H0† = H0* · [(1−f)Z + f z_j²] / [(1−f)Z + f z_j z_h],  Z = 0.7·0.02² + 0.3·0.04²,

with j=z1 (0.02) if z_h<0.03 and j=z2 (0.04) if z_h>0.03. At z_h=0.03 the attribution is ambiguous and there is no closed form.
Independent check: numerical maximisation of E_g[ell] by quadrature (`pseudotrue.py`, 54 non-tie cells and 9 tie cells):
- 5% noise: median |numeric − closed| = 0.007 Mpc/km/s per Mpc, max 0.021.
- 10% noise: median 0.20, max 0.30.
- 20% noise: median 3.0, max 6.0. The separated-host approximation is **not** valid at 20% noise (σ comparable to host spacing).
- Tie z_h=0.03: numerical shifts of +0.2% to +19% (e.g. truth 70, 5% noise, f=0.3 → 79.25). Reported as numerical only.
Caveat: for one event per replicate the posterior is not concentrated, so H0† describes a tilt, not where posteriors sit. Use exact coverage (section 5) for claims about intervals.

## 3. Marginal coverage identity and bound
Identity. With theta ~ pi, Y | theta ~ p, and a credible set built from the posterior under the same pi and p, P(theta ∈ CI(Y)) = a. Fubini gives ∫ c(theta) pi(dtheta) = a, where c(theta) = P_theta(theta ∈ CI(Y)) is fixed-truth coverage.
Bound. Since E[c−a]=0, E[(a−c)+] = E[(c−a)+] ≤ 1−a. Markov gives pi{c < a−δ} ≤ (1−a)/δ. For a=0.95, δ=0.25 the bound is 0.2.
If marginal coverage is a_m<a (a misspecified analysis), the same argument gives pi{c < a_m − δ} ≤ (1−a_m)/δ.
Is it new? **Almost certainly not.** The identity is the foundation of Cook–Gelman–Rubin (2006) and SBC (Talts et al. 2018); the marginal-vs-conditional distinction underlies the local coverage test (Zhao et al. 2021) and TARP (Lemos et al. 2023). I did not find the Markov bound written down, but it is a two-line argument and must not be presented as a contribution.
Numerical check (`identity.py`; sigma held fixed so the analysis model matches the generator; 80 midpoint truths on [50,90]; equal-tailed intervals):
- Oracle arm, f=0.3, z_h=0.035: marginal coverage 0.680/0.951 (5% noise), 0.680/0.951 (10%), 0.679/0.949 (20%). Nominal 0.68/0.95. The identity holds to about 0.002.
- f=0 omitted arm (correct model): 0.680/0.953, 0.680/0.951, 0.680/0.951.
- Omitted base arm, f=0.3: 0.512/0.750 (5% noise), 0.585/0.880 (10%), 0.670/0.948 (20%). Marginal coverage fails.
- Even for the oracle, fixed-truth 95% coverage ranges 0.0006 to 0.998 across truths (20% noise); the fraction of truths with c<0.70 is 2.5–5%, against the bound's allowance of 20%. The bound holds for every correctly specified case checked (oracle arm and f=0 base arm, 6 configurations × 3 deltas) but is loose. It does not apply with a=0.95 to the omitted arm: there the fraction of truths with c<0.70 is 55% at 5% noise (bound 20%), because marginal coverage is only 0.75. That failure is the point of the bound with a_m in place of a.
- 68% coverage falls to 0 for truths near the prior edge (equal-tailed interval inside a hard prior); the design truths 60/70/80 are interior.
Caveat: in the repo generator sigma depends on the true H0, so the analysed model is not the joint model used to generate. The identity applies to the fixed-sigma version only.

## 4. Literature (text-extracted, grep plus selected passages, not page-by-page)
None of the five papers appears to test fixed-truth credible-interval coverage against marginal calibration under hidden-host omission. This is "not found", not proof of absence.
- 2305.10488 (Mastrogiovanni et al., "A novel approach to infer population and cosmological properties with gravitational waves standard sirens and galaxy surveys"): completeness correction; wrong Schechter modelling flagged as a bias source; no coverage test. (The earlier assessment doc gave the wrong title.)
- 2308.02281 (Gray et al.): pixelated incompleteness, empty-catalogue scenario; no coverage or SBC analysis found.
- 2503.18887 (Alfradique et al.): closest partial analogue. Single-event posterior peaks offset by up to ~40 km/s/Mpc under wrong weighting; its "PP plot" compares posterior CDFs under correct vs incorrect weighting (30 realisations × 100 events), which is not fixed-truth coverage.
- 2511.04786 (VanWyngarden et al.): states H0 is unbiased only if the GW redshift distribution matches the galaxy distribution (pseudo-true-type statement, not named).
- 2609.04991 (Gray, Williams, Papadopoulos): infers host weighting jointly; method/data paper.
Novelty risk: high for the identity/bound (known), moderate for the quantified fixed-truth coverage of hidden-host omission in a small controlled model. The defensible contribution is a transparent exact-calculation case study, not a new theorem.

## 5. Exact one-event coverage vs the 200-replicate simulation
`exact_n1.py`: for each of 108 cells × 4 arms, coverage = Σ_k w_k ∫ 1{truth ∈ CI(d)} g_k(d) dd, using the repo's 4,001-point grid and its interval rule.
- Quadrature error: steps of σ/100 versus σ/200 differ by at most 0.0013 in coverage (so the exact values below are good to about ±0.001).
- Equal-cell exact averages (68%/95%): f=0 base 0.788/0.980; f=0.15 base 0.745/0.941, oracle 0.823/0.985; f=0.30 base 0.703/0.902, oracle 0.837/0.987; f=0.45 base 0.661/0.864, oracle 0.827/0.987.
- Simulated vs exact over 432 cell-arms: z-score SD 0.97 (68%) and 0.92 (95%); mean simulated−exact +0.003. z above 3 in magnitude: 1 for 68% (max 3.29), 2 for 95% (max 3.37). Expected by chance for 864 comparisons is about 2. **No systematic disagreement.** The reversed- and equal-weight arms share observations with the base arm, so their z-scores are correlated.
- Fixed-truth coverage is far from nominal in individual cells: base arm minimum 0.378 (68%) and 0.548 (95%) at 5% noise, f=0.45. Over-coverage also occurs: f=0 gives 0.79/0.98 with the correct model, and oracle 95% reaches 0.999 at 20% noise.
- The simulations at n=1 add nothing the quadrature does not give with zero Monte Carlo error.

## 6. Exact coverage for 1, 2 and 3 events (`multi.py`)
Cell: truth 70, f=0.3, z_h=0.035. Quadrature convergence: n=1 400 vs 1,600 points differ ≤0.002; n=2 100 vs 160 points ≤0.01 for the base arm; n=3 60 vs 80 points ≤0.005 at 95%. The interval grid here is 0.1 wide on [50,90] (decimated), a tiny difference from the repo grid at n=1 (0.6347 vs 0.6360 here, quadrature-limited).
| noise | arm | n=1 (68/95) | n=2 | n=3 |
|---|---|---|---|---|
| 10% | omitted (base) | 0.636 / 0.993 | 0.529 / 0.874 | 0.458 / 0.805 |
| 10% | oracle | 0.864 / 0.989 | 0.718 / 0.975 | 0.691 / 0.962 |
| 5% | omitted (base) | 0.477 / 0.691 | 0.348 / 0.552 | 0.264 / 0.466 |
| 5% | oracle | 0.677 / 0.955 | 0.673 / 0.948 | 0.676 / 0.949 |
Omission produces coverage that falls with the number of events; the oracle returns to nominal. Cost: seconds per cell (n=3 about 4 s). The numbers are for one cell: sweep the other cells before quoting a pattern.

## 7. Prioritised primary simulation configurations (NOT started; approval needed)
Reruns at n=1 are unnecessary because quadrature is exact. Simulation is genuinely needed only for n ≥ 4 events (quadrature infeasible), for the confirmation of the exact n=2,3 values by an independent route, and for the sigma-dependent-on-truth generator.
Cost basis (estimates): the 200-replicate surface run took 107.9 s for 86,400 fits, about 1.25 ms per single-event fit. A 2,000-replicate rerun of the same design is about 18 min compute (plus bootstrap, which I would drop).
Monte Carlo standard error at 2,000 replicates: 0.5 points at coverage 0.95, 1.0 point at 0.68, 1.1 points at 0.5.
Proposed priority:
1. Truth 70, noise {5,10,20}%, f {0, 0.30}, z_h 0.035, arms base and oracle, n ∈ {5, 10, 30, 100} events: coverage versus n. About 2,000 × 2 arms × 3 noise × 2 f × 4 n = 96,000 posterior evaluations, each costing about n times a single-event fit; I estimate roughly an hour on one core.
2. Same, with f ∈ {0.15, 0.45} and z_h 0.025: sensitivity.
3. Truths 60 and 80.
Nothing has been run. I am waiting for your approval and for the cost and error figures above to be accepted or changed.

## 8. Remaining blockers
- Raw-archive verification: need the three artifact zips uploaded (or the Azure blob host allowed).
- Official current USRESP rules and any AI-use disclosure rule; sponsor details; eligibility; submission time.
- Assumption-sensitivity and prior-support experiments not yet regenerated or checked.
- Literature read by extraction and grep; full reading is still required before any novelty statement.
- Phase 8 branch unreachable (not pushed); not touched, as instructed.
- No manuscript yet. Realistic assessment: the exact-coverage case study is well supported and feasible by 17 Dec only if the n ≥ 4 simulations are approved today and the rules are supplied; the paper cannot be described as ready until those checks pass.

## Recommended figures and tables
1. Exact fixed-truth coverage versus true H0 for oracle and omitted arms (identity illustration; mean equals nominal for the oracle).
2. Exact n=1 coverage table by noise, f and arm (equal-cell and worst-cell).
3. Coverage versus number of events n (exact for n ≤ 3, simulation above).
4. Pseudo-true H0 shift: closed form versus numeric, showing where the approximation fails (20% noise, tie).
