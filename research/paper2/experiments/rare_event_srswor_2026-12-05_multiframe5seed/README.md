# Paper 2 — five-frame rare-event sensitivity batch

This pre-specified batch uses five independent realizations of the same rare-event parent-frame generator (logistic coefficients -4.5, 0.9), plus a 6.2% prevalence reference frame. Every frame has M=1500. For each frame, 10,000 independent SRSWOR validation draws are simulated at n=100, 300, and 600.

The archive stores the full attempted-fit ledger, including all-zero and complete-separation cases, and the all-draw one-step estimate. It separately reports nonlinear MLE covariance only among successful fits. An independent program reconstructs covariance summaries, mean errors, sample counts, fit-status totals, and checksums.

The design targets frame-to-frame sensitivity: each realized frame has its own finite-frame logistic MLE target and information matrix. Results are conditional on each generated frame; they are not an unconditional-population variance study and not a reproduction of the missing original simulation.
