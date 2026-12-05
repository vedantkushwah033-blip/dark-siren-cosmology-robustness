# Paper 2 rare-event SRSWOR: extended validation fraction

This new batch repeats the six finite-frame scenarios from the five-frame rare-event study and adds validation sample size n=1000 (validation fraction 2/3) alongside n=100, 300, and 600.

It runs 10,000 SRSWOR draws for every frame/size combination:
- six realized frames;
- four validation sample sizes;
- 24 design groups;
- 240,000 attempted nonlinear logistic-MLE fits.

All attempted fits, including separation/all-zero/numerical failure statuses, and all-draw one-step estimates are saved. An independent auditor reconstructs covariance entries, means, fit statuses, and SHA-256 checksums before the workflow commits the results.

This is a new exploratory finite-frame design, not a reproduction of the original unavailable simulation. Output is written separately from the previously committed 180,000-row batch.
