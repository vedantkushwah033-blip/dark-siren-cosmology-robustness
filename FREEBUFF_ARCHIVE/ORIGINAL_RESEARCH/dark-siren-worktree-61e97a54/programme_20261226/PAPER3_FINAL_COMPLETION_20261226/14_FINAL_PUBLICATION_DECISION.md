# 14 — Final publication decision

Date: 2026-12-26.

## Decision: C — NO-GO

Paper 3, in its proposed form as a methods paper on estimated inclusion
probabilities, misspecification and weak overlap with a dark-siren
application and a new limiting theorem, should **not** proceed to a
manuscript, submission, journal communication, public upload or Git commit.

## Reasons

### 1. Provenance failure: the original Paper 3 material is missing

- `MASTER_THREE_PAPER_COMPLETION/FINAL_COMPLETION_20261224/PAPER3/` was not
  found in the workspace, in any Git ref or object, or in any remote branch
  name.
- `p3_estimator_limits.py` was not found anywhere in the workspace or Git
  history.
- No original manuscript, generators, raw outputs, configurations, seeds or
  reports were found.
- The original reported 75/4000 weak-overlap result therefore cannot be
  checked, audited, reproduced, or cited. The new four-stratum design gives
  81/4000 saturated plug-in failures at `pi_min = 0.01` (MC 0.02025, exact
  0.01789); that is a coincidence of design, not a reproduction, and it is
  labelled as such in 07 and 11.

A paper cannot be completed or submitted when its original theorem
statement, code, and evidence are absent. Any reconstructed text would be a
new paper, not the completion of Paper 3.

### 2. No original theorem is established

The available derivations (03–05) reduce to standard results:

- HT and Hájek limits are laws of large numbers applied to weighted sums and
  ratios (standard; 09 R1, R2, R14).
- Misspecified inclusion models converge to a pseudo-true curve with `O(1)`
  target bias (White 1982; Newey and McFadden 1994; standard).
- The nonlinear dark-siren limit is the standard extremum/argmax theorem
  applied to the selected event likelihood (Newey and McFadden 1994,
  Theorem 2.1). The audit states it with high-level assumptions, not
  primitive ones.
- The weak-overlap results are standard positivity, empty-cell, and
  trimming-target facts (Crump et al. 2009; Haziza and Beaumont 2017;
  Ma and Wang 2020).

No new theorem, identification result, or estimating-equation class was
found. The audit also refutes the stronger claim that correct inclusion-model
specification is necessary for Hájek parent-target recovery (04, 12). If that
claim is in the original manuscript, it must be withdrawn.

### 3. The evidence is synthetic and uses a toy model

The independent dark-siren experiments use the repository's low-redshift toy
model: a simple logistic inclusion curve, a fixed base host weight, Gaussian
distance error with fixed `sigma = 140 Mpc`, and a hard detection threshold.
There is no real gravitational-wave data, no real galaxy catalogue, no full
detector likelihood, no GW population model, and no account of shared hosts.
Synthetic evidence cannot establish observational validity or a real
cosmological measurement.

### 4. Remaining "new" pieces are not enough for a methods paper

The audit does produce some useful applied content:

- a detection-normalised dark-siren score and a reproducible pseudo-target
  diagnostic for the repository toy model;
- a clean mean-preserving perturbation counterexample;
- a four-stratum weak-overlap design with exact empty-cell probabilities,
  pre-specified fallback comparisons, and ESS diagnostics.

These are at the level of an internal methods note or a simulation appendix,
not an original methods paper. They do not rescue Paper 3 under the original
claim.

### 5. Literature comparison is incomplete for a novelty claim

Full-text reading was done for only a few sources (Ma and Wang 2020; Newey
and McFadden 1994 relevant sections; CHIMERA 2026 relevant sections;
Saegusa and Wellner 2013 abstract/snippets). Many other references are based
on search snippets. A novelty claim cannot be defended on that basis. The
question in the mission — does the result go beyond standard IPW/M-estimation
and survey theory? — has the answer **no on current evidence**.

## What is missing for a GO or CONDITIONAL GO

1. **Recover the original Paper 3 files** (manuscript, `p3_estimator_limits.py`,
   generators, raw outputs, configs, seeds, reports) with preserved
   provenance, or confirm permanently that they are lost and authorise a new
   paper.
2. **State a distinct theorem** with primitive assumptions, including
   uniform convergence/rates, existence, uniqueness, and the outcome-dependent
   identification result (13).
3. **Realistic validation**: real or realistically simulated detector
   likelihood, real catalogue selection, host-galaxy correlations, GW
   population model.
4. **Full-text prior-art comparison** for Saegusa & Wellner (2013),
   Ma & Wang (2020), CHIMERA (2026) and the dark-siren selection papers.
5. **Correct the necessity claim** (if present) and use the exact Hájek
   orthogonality condition instead.
6. **Report unconditional failure probabilities** and stop conditioning on
   successful estimation; report trimming target changes explicitly.
7. **Withdraw the 75/4000 claim** unless the original script and seed are
   recovered and the failure event is defined identically.

## What may remain publishable as an applied study

Even without the original files, the following could be developed into a
short, honest applied-methodology note or an internal technical report
(not a submission under the current evidence):

- **Title direction:** "Target distortion and weak-overlap failure in
  estimated inclusion-weighted dark-siren inference: a toy-model audit."
- **Scope:** the repository toy model only; independent simulations; explicit
  pseudo-targets; counterexamples; weak-overlap failure probabilities; no
  claim of observational validity.
- **Required conditions:**
  - Label all evidence as independent audit, not a reproduction of Paper 3.
  - Withdraw any claim to a new theorem; frame the results as an application
    of standard IPW/M-estimation/survey theory.
  - Include the three-stratum counterexamples showing correct specification
    is not necessary for Hájek and total-weight calibration is not sufficient.
  - Report the mean-preserving perturbation and the S5 outcome-dependent
    distortion.
  - Report weak-overlap failure probabilities unconditionally, with conditional
    bias shown next to success probabilities.
  - State clearly that the dark-siren evidence is synthetic and does not
    validate real detector inference.
  - Get author authorisation for the new scope; it is a different paper from
    Paper 3.

That note is a possible fallback, not the Paper 3 completion.

## Decision record

- **A GO:** rejected.
- **B CONDITIONAL GO:** rejected; the missing originals and standard-theorem
  issue are not small revisions, and the dark-siren evidence is toy-only.
- **C NO-GO:** selected.

No manuscript `.docx` or `.tex` was produced (15). No submission, journal
communication, public upload, commit, merge, rebase or push was made. The
detached worktree remains as found, with new untracked audit files only.
