# Rare-event Paper 2 one-step comparison

This output batch reruns the two fixed-frame rare-event scenarios and records both:
- the nonlinear unpenalized logistic MLE when it exists, with explicit fit-failure status; and
- the one-step estimator for every SRSWOR draw, including draws where the nonlinear MLE does not exist.

The run generated 60,000 validation draws and committed 60,000 raw rows across the two scenario subdirectories. The independent audit recomputed the nonlinear-MLE success-only summaries and all-draw one-step covariance summaries, checked status totals, and verified file checksums.

See the Paper 2 execution record at ../../execution_record_rare_event_srswor_2026-12-05.md and the mathematical note at ../../mathematical_linearization_remainder_note_2026-12-05.md.
