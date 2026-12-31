# Tests

Date: 2026-12-31. Script: `run_tests.py`.

## Checks (9)

1. PE self-pairing median reproduces 65.68 within 0.05 km/s/Mpc.
2. Flat-prior pair median reproduces 170.91 within 0.05 km/s/Mpc.
3. Event-level likelihood median reproduces 171.62 within 0.05 km/s/Mpc.
4. KDE alternative agrees with histogram likelihood within 0.5 km/s/Mpc.
5. Shapley values sum to the total change within 1e-6.
6. Total change is 105.23 within 0.05 km/s/Mpc.
7. Flat/raw weight ratio is not a pure power tilt.
8. Sharp-bound simulation coverage is 1.0.
9. Bounds widen with completeness uncertainty.

## Result observed

```
9/9 checks passed
exit code 0
```

## What the tests do not cover

- They do not test a full cosmological likelihood.
- They do not validate the real-data H0 as a measurement.
- They do not test Type I error of the bounds under non-ignorable selection.
- They do not re-verify stage V.
