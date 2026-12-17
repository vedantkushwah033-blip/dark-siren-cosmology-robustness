# Bayesian Analysis paper: plan (2026-12-17). PLAN ONLY. No experiment has been run. Needs user approval before any run.

## Target
Full journal paper for *Bayesian Analysis* (ISBA). Author guidelines (projecteuclid.org/journals/bayesian-analysis, author-guidelines) were NOT read in detail; page limit, template, blinding and AI-disclosure rules are UNVERIFIED. Read them before drafting the final text.

## Honest gap versus the USRESP paper
USRESP paper = toy model, coverage vs detection lag. A journal needs more: (a) a general result, (b) a method or diagnostic that works, (c) evidence beyond one toy design. Existing work supplies (c) partly; (a) and (b) do not yet exist and must not be claimed.

## Candidate contribution (hypotheses, not results)
H1. The lag is a property of omnibus goodness-of-fit tests (KS/CvM on PIT), and a targeted likelihood-ratio test against a flexible hidden-host model detects omission earlier. If it does not, that is the finding.
H2. Raw posterior-predictive p-values are conservative, so calibrated tests are needed.
H3. Unknown noise absorbs misfit: coverage rises, power falls.
Any outcome is reported; weakening outcomes are stated in the paper.

## Proposed structure
1 Introduction and related work (dark-siren incompleteness; misspecified Bayes: Kleijn-van der Vaart, Grunwald-van Ommen, Syring-Martin; calibration: Cook, Talts). 2 Model and exact coverage (existing). 3 Diagnostics compared: KS/CvM, LR vs flexible hidden host, calibrated PPC. 4 Robustness (truth, z_h, f). 5 Unknown noise. 6 Limits: synthetic data, no selection effects, no real GW data. Appendix: reproducibility and independent re-implementation.

## Experiment 1 (first to run, after approval): LR test vs flexible hidden host
- Spec: H0: f=0 vs H1: free f in [0,0.6], z_h on a grid; statistic = max log-likelihood ratio; null calibrated by fitted-null parametric bootstrap (boundary f=0, so no chi-square).
- Design: same grid as Experiment A (3 truths x z_h x f x noise), new independent seeds, Wilson CIs, primary metric P(95% interval misses truth AND test does not reject).
- Pilot cost (estimate, unmeasured): 500 replicates, B=100, coarse grid, about 20 min per cell. Full run about 4-5 h per cell.
- Validation before any run: unit test of the LR statistic against a brute-force evaluation; size check under f=0 (should be about 0.05); agreement with an independent implementation on shared seeds.
- Outcome that weakens the claim: power above 0.9 by n=5-10, meaning the lag disappears for a targeted test.
- Needs: your approval of the pilot, and a separate approval for the full run.

## Next steps
1. You approve or edit this plan. 2. I read the Bayesian Analysis author guidelines fully and note limits. 3. Pilot of Experiment 1 only on your go-ahead. 4. Then Experiments 2-4 in the agreed order.

## Needed from you
Which BA article type you target; target date; whether the USRESP paper is submitted (so overlap and prior-posting rules can be checked); any extra papers to cite.
