# 09 — Model misspecification and robustness
Table: scenario → estimand, true mechanism, estimator, expected failure, available theory, evidence needed, evidence existing.
| Scenario | Estimand | Expected failure | Theory | Existing evidence |
|---|---|---|---|---|
| Correct logistic | β_F / β* | none | Lemma 4, Prop 5 | Exp A case a, b (n≥300 well calibrated; n=100 degree-2 deficit 6–20% variance) |
| Wrong functional form (degree-1 fitted to quadratic truth) | pseudo-true β* | model-based variance wrong direction (B≠A); sandwich still first-order valid | M6 | Exp A case c: model-based and sandwich both ≈ nominal — misspecification too mild to separate them |
| Omitted nonlinearity (stronger) | β* | large B−A | M6 | none |
| Rare inclusion | β* | tiny A directions, large δ, separation | Lemma 4 constants blow up | none |
| Strong selection imbalance / poor overlap | β*, weights | extreme weights, Hájek variance inflation | Theorem 7: ‖g‖≤2h̄b and (1−π)/π growth | none |
| High f (0.7) | E1 vs E2 | choice dominates | M3, M5 | Exp A (f up to 0.7) |
| Low f (0.1) | | choice immaterial | closed forms | Exp A f=0.1 |
| Small n (100) | | variance underestimate, HC3 helps | O(n^{-1/2}) remainder | Exp A |
| Large n (1000) | | negligible | | Exp A |
| Weak identification | | A near singular | Lemma 4 needs A⪰λI | none |
| Penalisation | | bias O(1/n) | Lemma 4 | none |
| Outcome-model misspecification | downstream Ĥ | not about inclusion; Hájek consistent if π correct | Theorem 7 does not use an outcome model | none |
**Positivity.** Inverse weights require π bounded away from 0. The simulations did not stress near-zero π; claims about extreme-weight behaviour are UNSUPPORTED. **Diagnostics recommended (not implemented):** weight distribution summaries, effective sample size, comparison of model-based vs sandwich covariance (a large discrepancy flags misspecification), influence of the largest weights. **Principle:** uncertainty propagation does not repair a wrong inclusion model.
