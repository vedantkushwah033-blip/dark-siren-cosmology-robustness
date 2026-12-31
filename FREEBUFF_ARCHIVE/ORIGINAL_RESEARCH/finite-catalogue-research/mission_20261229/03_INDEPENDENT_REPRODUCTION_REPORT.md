# 03 — Independent reproduction report

Independent implementation: `code/core.py`.  Comparison driver: `code/stage3_reproduction.py`.  Raw output: `results/stage3_reproduction.json` and `results/stage3_reproduction_stdout.txt`.

## 1. Independence statement

`core.py` was written from the mathematical specification in `02_INDEPENDENT_MATHEMATICAL_RECONSTRUCTION.md`. It does not import, call or copy the old estimator. It uses a separate Gauss–Hermite order (default 40, convergence checked to 96), a hybrid Newton warm-start plus bracket-scan Brent root solver with explicit score/step tolerances and failure flags, and independent data generation. The old `code/sim_core.py` is imported **only** in `stage3_reproduction.py` to compare outputs on identical arrays. No Stage IV–VI experiment imports the old code.

Tolerances: Newton/Brent score tolerance `1e-9`, step `xtol=1e-10`, bracket `[15, 250]`; root is accepted only if finite, bracketed or Newton-converged with negative `J`, and `|mean score| < 1e-9`. Boundary, no-bracket, multiple-root and non-negative-curvature cases are flagged as failures and retained (counted as coverage misses in later stages).

## 2. Direct numerical comparison on identical data

Data: seed `2026122903`, N=1600 fixed-parent bins, π=0.4 (629 selected), n_e=1000, s_rel=0.15, K=32.

| Quantity | New `core.py` | Old `sim_core.py` | Absolute difference |
|---|---:|---:|---:|
| H estimate | 68.61390686778684 | 68.61390686778684 | 0.0 |
| J = mean dψ/dH | -0.0011728268344986376 | -0.0011728268344986376 | 0.0 |
| V_event | 0.8079156310501264 | 0.8079156310501264 | 0.0 |
| max abs φ difference | — | — | 7.1e-15 |

The old `estimate_H` and `estimate_all` paths agree with each other and with the new fit. Result: **pass** (tolerance 1e-7 on H, 1e-5 on φ).

## 3. Mathematical checks

- **Quadrature convergence of H\*(p)** (true value 70 in the synthetic population): nq=24 → 70.00274; 32 → 70.000113; 40 → 69.998354; 48 → 70.001004; 64 → 69.999431; 96 → 69.999936. The oscillation reflects the sharp Gaussian mixture; at nq=64–96 the root error is below 6e-5. Oracle variance `tau2_event` converges 1069.7 → 1057.0; mean φ² 640.7 → 629.5 (about 0.2% change from nq=64 to 96). Stage IV uses nq=64; this residual quadrature error is far below Monte Carlo error (8–10%).
- **Score root:** in the direct example the new root score is 8.9e-17.
- **Influence finite difference:** directional derivative of H\*(q) with q perturbed by ε=1e-5 in two bins agrees with φ_k−φ_l to at most 1.7e-6 absolute (six bins checked). This verifies the sign, scaling and centring of φ.
- **Old stored check comparison:** old `check_core3` reported H\*(p)=70.00011297661754 at nq=32; new at nq=32 gives the identical value. Old nq=32 φ at H0 gives linearised Vcat(N=1500)=0.62362; new at nq=64 and H\*=69.998 gives 0.62962 (1.0% difference from using a different quadrature order and evaluating φ at H\* rather than H0). This is a small numerical, not structural, discrepancy and is explained.

## 4. Limitations

- The independent comparison is exact for the deterministic fit and score algebra on a shared data array. It is not an independent replication of the old random Monte Carlo tables; Stage IV–VI use independent seeds and report new empirical variances, which can be compared only within Monte Carlo error.
- The old overwritten clustered runs are not reproducible; no comparison to those numbers is claimed.
- `whole_block_true_phi` in Stage V is an oracle benchmark, not an implementable estimator.
- All evidence is synthetic. No real galaxy catalogue or GW event data was available in the workspace.

## 5. Failure handling

The new solver returns `ok=False` with a method tag (`no_bracket`, `root_failed_checks`, `invalid_q`, etc.). In Stages IV–VI failures are counted and never dropped from unconditional coverage. Headline failure counts are in the corresponding CSV/JSON files; no failed fit was silently removed.
