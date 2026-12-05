# Paper 2 — five-frame rare-event sensitivity batch

This pre-specified batch uses five independent realizations of the same rare-event parent-frame generator (logistic coefficients -4.5, 0.9), plus a 6.2% prevalence reference frame. Every frame has M=1500. For each frame, 10,000 independent SRSWOR validation draws are simulated at n=100, 300, and 600.

The archive stores the full attempted-fit ledger, including all-zero and complete-separation cases, and the all-draw one-step estimate. It separately reports nonlinear MLE covariance only among successful fits. An independent program reconstructs covariance summaries, mean errors, sample counts, fit-status totals, and checksums.

The design targets frame-to-frame sensitivity: each realized frame has its own finite-frame logistic MLE target and information matrix. Results are conditional on each generated frame; they are not an unconditional-population variance study and not a reproduction of the missing original simulation.


## Paired success-conditioning audit

A post-hoc script also reconstructs the nonlinear MLE and one-step covariance matrices on the **same successful validation draws** and compares that success-only one-step distribution with the all-draw one-step design covariance. The resulting `selection_conditioning_audit.csv` and `selection_conditioning_audit.json` are committed alongside the raw ledgers. The audit covers 18 frame/design groups and reconstructs all 180,000 raw rows.

See the Paper 2 execution record: `research/paper2/execution_record_five_frame_rare_event_2026-12-05.md`.
