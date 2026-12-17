# Claim-versus-evidence table (2026-12-17). Status: S supported, P provisional, U unsupported. All numbers verified by manuscript/audit_numbers.py. "Indep." = independently reproduced.
| # | Claim | Evidence (eq/exp/table, output) | Indep.? | Uncertainty | Assumptions / limits | Status |
|---|---|---|---|---|---|---|
| 1 | One-event 95% omitted-host coverage 0.864 (f=0.45), oracle ≈0.987 equal-cell average | exact quadrature, results/primary_nf*, Table I | Cross-checked vs 200-rep MC (diff ≤0.0056) | quadrature accuracy ≈±0.005 | known σ, toy model | S |
| 2 | Fixed-truth coverage can be far below prior average (worst cell 0.548 at 95%) | exact_one cells, Fig 3 | cross-checked | as above | grid step 0.025 | S |
| 3 | Coverage at f=0.3, 5% noise: 0.691/0.548/0.458 (n=1,2,3 exact); 0.344/0.144/0.005/0.000 (n=5,10,30,100) | exact_multi.json; mc_multi | MC single seed, one second run agrees | SE ≤0.011 | truth 70, z_h 0.035 | S |
| 4 | Decay holds for truths 60/70/80 and z_h=0.025 (bias ±) | Exp B | no | 2,000 reps | single seed/cell | S (coverage only) |
| 5 | Prior-averaged omitted coverage also collapses at 5–10% noise (C: 0.751→0.005) | Exp C/D | no | MC SE | fixed σ at truth-70 value | S |
| 6 | Bootstrap KS test has correct size (0.039–0.051) | Exp A f=0 | replicate: 0.044–0.055 | Wilson CIs in Table 8 | fitted-null bootstrap, B=200 | S |
| 7 | Power at f=0.30, 5% noise: 0.318/0.547/0.934/1.000 (n=5,10,30,100) | Exp A | replicate agrees ≤0.017 | Wilson CIs | truth 70, z_h 0.035 only | S (for this cell only) |
| 8 | Joint "miss and not detected" 0.320 at n=10, 5% noise; 0.374 at n=5 | Exp A | replicate ≤0.025 | Wilson CIs | as above | S |
| 9 | At 20% noise intervals stay near nominal while detection is poor | Exp A | single run | MC SE | — | S |
| 10 | Bootstrap power within 0.037 of oracle-calibrated rule; CvM up to ~0.06 higher | Exp A | single run | — | KS/CvM only | S |
| 11 | Sandwich/tempered intervals recover pseudo-true value not truth | remedies, Table IV/Fig 4 | no | n=100: 0.945–0.947 H† vs 0.000–0.013 truth | simple tempering, not SafeBayes | S |
| 12 | Free-f volume-uniform missing part under-covers (0.07/0.003 at n=100) | freef | no | — | one implementation | S (not general) |
| 13 | Eq.(3) coverage formula predicts MC (max gap 0.031) | Table VII | no | MC SE | regularity unchecked; not tested at 20% noise/tie | P |
| 14 | Separated-host pseudo-true closed form | Table VI | numerical comparison | 66.92 vs 66.90 etc. | fails at 20% noise and tie | P (heuristic) |
| 15 | "Diagnostic lag" for any diagnostic | — | — | — | only KS/CvM tested | U beyond KS/CvM |
| 16 | Results show bias in real GW measurements | — | — | — | synthetic toy model | U, and manuscript says it does not claim this |
