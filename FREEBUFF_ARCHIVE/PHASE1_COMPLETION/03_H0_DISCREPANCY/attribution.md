# Order-Averaged Attribution

Date: 2026-12-31. Full derivation and table in `discrepancy_report.md`; numbers in `shapley_decomposition.json` and `shapley_corners.csv`.

## Shapley values

| Factor | Meaning | Shapley contribution (km/s/Mpc) |
|---|---|---:|
| Z | host-galaxy redshift instead of PE redshift | +48.6725 |
| D | full pair distribution instead of plug-in medians | +25.8016 |
| W | flat-prior H0/dL^3 weight instead of raw weight | +30.7538 |
| Sum | total 65.6797 -> 170.9076 | +105.2278 |

## Interactions

| Pair | At remaining factor = 0 | At remaining factor = 1 |
|---|---:|---:|
| Z x D | -7.959 (W=0) | -19.320 (W=1) |
| Z x W | 0.000 (D=0) | -11.361 (D=1) |
| D x W | +69.081 (Z=0) | +57.721 (Z=1) |

## Order dependence

Sequential marginal ranges: Z 37.12 to 56.44; D -8.93 to 68.11; W 0.00 to 69.08. Because of this strong order dependence, the Shapley average is the reported attribution.

## Residual

The Shapley sum equals the total change to machine precision. No numerical residual remains. The unresolved item is the physical SDSS selection function, not arithmetic.
