# Mechanism Tests: Power Tilt and Associated Checks

Date: 2026-12-31. Detailed results in `discrepancy_report.md`; raw numbers in `../02_INDEPENDENT_REPRODUCTION/independent_reproduction.json`.

## Tested mechanism

Proposed: p(H0) -> H0^k p(H0). The flat-prior pair weight in the pilot is
  w_flat = w_sky * H0 / dL^3,   w_raw = w_sky,
so the weight ratio is H0 / dL^3, not H0^k.

## Numerical results

| k applied to raw host-z pairs | H0 median |
|---:|---:|
| -2 | 73.91 |
| -1 | 94.45 |
| 0 | 113.19 |
| 0.5 | 122.43 |
| 1 | 131.94 |
| 1.5 | 141.58 |
| 2 | 150.84 |
| 3 | 167.70 |

Effective k to match the flat-prior median 170.91: 3.210.

Regression of log(w_flat/w_raw) on log H0 (200,000 random pairs): slope 2.158, correlation 0.786, so a pure power law leaves large scatter.

PE self-pairing: support maximum 67.569; power tilt k in [-2,3] changes median only from 65.667 to 65.705. No finite k reaches 170.91.

## Other checks

- Event-level likelihood gives 171.624; KDE variant 171.604; pair weighting 170.908. All agree.
- Sky region 90%: 171.19; 50%: 170.51; uniform weights: 169.79.
- Bright hosts r<17: 165.94; faint hosts r>=17: 172.85.
- Classification: host-redshift mismatch + flat-prior weight, not coding error, not pure power tilt.
