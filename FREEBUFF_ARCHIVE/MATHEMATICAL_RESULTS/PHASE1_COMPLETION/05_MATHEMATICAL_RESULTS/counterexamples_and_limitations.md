# Counterexamples and Limitations

Date: 2026-12-31.

## 1. Boundary value delta = 1

If delta = 1, the observed catalogue carries no information about q and any distribution on [a, b] is admissible. The quantile interval is [a, b]. For the real data this gives the full redshift support and a very wide H0 interval. Bounds are vacuous. Proposition 6 assumes delta_max < 1.

## 2. Non-ignorable completeness

The contamination model assumes the observed part is a representative draw from q_obs and only a fraction delta is missing. If inclusion depends on redshift (or luminosity) within the observed component, then q_obs is already biased and the bound does not cover the truth. Counterexample: let q be uniform on {0,1}, let inclusion probability be 1 for z=1 and 0.1 for z=0. Then q_obs puts mass 1/11 on z=0 and 10/11 on z=1, and the true median (1) is not near the observed median; no delta < 0.5 contamination around q_obs reproduces the true distribution. This is a real limitation for SDSS spectroscopic selection.

## 3. Unknown delta_max

The bound is conditional on a chosen delta_max. The data do not identify delta_max. Reporting several values (0.05 to 0.75) is a sensitivity analysis, not a confidence interval.

## 4. Ratio with random distance

The H0 pair estimator uses H0 = c z / dL with random dL. The median of a ratio is not the ratio of medians. Counterexample: let z and dL be independent, z in {0.1, 0.2}, dL in {100, 400}. The ratio median can differ from c * median(z)/median(dL). Corollary 6.1 applies exactly only at fixed dL (or conditionally); the real-data table uses the plug-in median distance and is therefore a sensitivity illustration, not a sharp bound for the full ratio estimator.

## 5. Unbounded support

If z is unbounded above (or dL unbounded below), the upper bound on H0 is infinite. The finite sharp interval relies on a finite support [z_min, z_max].

## 6. Event-level likelihood uses low-z approximation

The event-level likelihood uses H0 = c z / dL, not flat-LCDM distances. At z ~ 0.1 the difference is small but not zero; the result is an exploratory low-z diagnostic.

## 7. Cluster-jackknife validity

The stage-V calibration is for one-stage equal clusters with constant influence within a cluster. Unbalanced cluster sizes, unequal inclusion probabilities, spatial correlation and multi-stage designs are not covered by the Proposition 5.1 argument or by the simulation evidence.

## 8. Small-sample bias

The fixed-quota N=400 bias decomposition shows a deterministic mean-allocation component. The asymptotic theory is first-order and does not cover this finite-sample bias.
