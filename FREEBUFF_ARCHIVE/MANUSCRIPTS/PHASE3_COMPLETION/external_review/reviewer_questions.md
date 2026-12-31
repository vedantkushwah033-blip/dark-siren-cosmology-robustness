# Questions for Reviewers

Please answer with specific reference to equations, tables or code.

1. **Reproduction.** Does the independent implementation reproduce the historical estimators to the stated precision, and is the Shapley attribution correctly interpreted?
2. **H0 discrepancy.** Is the rejection of a pure power-law tilt convincing? Is there any other specification choice that could explain the 170.91 km/s/Mpc value?
3. **Finite-catalogue variance.** Is the fixed-catalogue variance formula and the `1+(m-1)rho` clustering explanation correct?
4. **Clustered inference.** Are the cluster HT, jackknife and bootstrap results correctly implemented? Do you agree that the informative-selection case remains an open limitation and that no general repair is claimed?
5. **Studentized bootstrap.** Phase 3 finds mean coverage 0.952 but a minimum of 0.898. Would you recommend reporting it as a diagnostic, removing it, or adding a larger simulation?
6. **Contamination bounds.** Is the Horowitz-Manski application stated with enough precision and correctly distinguished from a new theorem? Are the bounds useful enough for a specialist paper?
7. **SDSS provenance.** Is the program breakdown and the 47.9% faint-tail finding correct? Does it justify the conclusion that the extract is not a uniform main-sample catalogue?
8. **Novelty.** Is the contribution adequately differentiated from Borghi et al. (2026), Datrier & Hendry (2026), Cross-Parkin et al. (2026) and Kalomenopoulos et al. (2026)?
9. **Journal fit.** Is this suitable for MNRAS as a methods/diagnostic paper, or would another venue fit better?
10. **Red lines.** Are any claims still overstated (in particular H0, general theorem, selection-corrected inference, or external review status)?
