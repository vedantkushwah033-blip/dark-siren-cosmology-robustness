# Paper 2 — fourth independent frame set with exact sharp logistic derivative constant

This is a fresh 360,000-attempt validation of the sharpened sample-Hessian MLE certificate. It uses six newly generated finite frames:
- five rare-event frames with generator coefficients (-4.5, 0.9), seeds 20261224–20261228;
- one reference frame with generator coefficients (-3.0, 0.9), seed 20261229.

Frozen design: M=1500; n=100, 300, 600, 1000, 1200, 1350; 10,000 independent SRSWOR draws per frame/size; 36 design groups.

The exact global derivative constant is c=sqrt(3)/18, derived analytically in the Paper 2 mathematical note. It replaces the prior loose 1/4 bound; all other certificate constants and thresholds are unchanged. The raw ledger stores both old and sharpened L values, so the independent auditor checks the exact factor 2*sqrt(3)/9 rather than trusting the sharp value alone.

This is a fresh independently seeded validation, not a reclassification of prior data. No threshold or constant has been tuned to previous simulation outcomes.
