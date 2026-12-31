# T0-05 — Provenance Audit of the Reported 0.9669 Cut-Coverage Value

Date: 2026-12-28. Tier 0 (deterministic; no Monte Carlo).
**Outcome: 0.9669 is formally WITHDRAWN as unsourced from the modular-calibration
corpus. No source code, configuration, or stored result in the corpus produces
it as cut coverage.**

## 1. Mathematical specification and audit question

The mission quotes a cut-coverage value `0.9669` together with a plug-in value
`0.6745` and a first-order plug-in limit `0.8342` (nominal 95%). The audit must
either recover the exact generating configuration or formally withdraw 0.9669.

For an exact candidate under D-B K=1 (same-frame SRSWOR, flat prior on N,
`theta~Beta(1,1)`, target `U=N−M`), cut coverage is:
- `theta | a ~ Beta(1+a, 1+n-a)`,
- `d = U-(n-a) | theta ~ NB(b+1, theta)`, equivalently
  `d ~ BNB(b+1; 1+a, 1+n-a)`,
- equal-tailed 95% interval on integers; coverage summed over the complete data
  space `(a,b)` with `P(a,b)=Bin(a;n,theta)Bin(b;N−n,theta)`.

For D-A independent validation the stored frequentist row at
`N=60, pi=0.6, v=10, Beta(2,3)` gives cut `0.9628187` and plug-in
`0.6744786`.

## 2. Exact input configuration and search commands

Script: `scripts/t0_9669_audit.py`.
Command (from `tier0_exact_verification_20261228/`):
```
python scripts/t0_9669_audit.py
```
It scans the workspace text files (≤25 MB, excluding `.git`, `__pycache__`) for
literal `0.9669` and for decimals in `[0.9668, 0.9670]`; scans every JSON under
`research/bayesian_modular_calibration/` for numbers within 0.002 of 0.9669;
computes exact candidate coverages; and reads the saved Git-history evidence.

Git-history commands and outputs: `results/t0_9669_git_history.txt` (commands
were run from the worktree root with `git log --all --oneline -S0.9669`):
```
git log --all --oneline -S0.9669 -- research/bayesian_modular_calibration
  (no output: zero commits)
git log --all --oneline -S0.9669 -- research/fpc_replication_A
  a436c7a3 Replication A' results: two runs (seeds 20261221, 20261210), manifests, comparison, README (raw on separate branch)
git log --all --oneline -S0.9669 -- research/paper1 research/paper2
  (outputs only Paper 1 and Paper 2 archive commits; see history file)
```
Detail of the one relevant historical file:
```
git show a436c7a3:research/fpc_replication_A/results_A2_seed20261210/cells.csv
NCOL 114, NROWS 36
row 17 tag correct_g0_deg1_n100_f0.1_M1000 column fixE1_HC3_95 value 0.9669249999999998
row 36 tag correct_g1_deg2_n300_f0.7_M429 column ratio_HC3 value 0.9669704053468569
0.6745 in same rows: [('correct_g0_deg1_n100_f0.1_M1000', []), ('correct_g1_deg2_n300_f0.7_M429', [])]
```
Note: `fixE1_HC3_95` is a 95% coverage column in a different (Paper 1 / FPC
replication A) study; `ratio_HC3` is a ratio, not coverage. Neither is a cut
posterior calibration; neither row contains 0.6745.

## 3. Numerical output

### 3.1 Stored modular-corpus hits
- Literal `0.9669` in workspace files: total 16 lines, all in the previous
  accepted audit folder (14) and this T0 folder (2). **Zero** literal hits in
  historical modular-calibration files outside these audit folders.
- Numeric window `[0.9668, 0.9670]` in non-audit workspace files: only
  `gate8/g8_ws_priors_coverage_results.json` (0.9668004069875873,
  0.9668004098426797, 0.966795597269805), `gate8/g8_boundary_and_identifiability_results.json`
  (0.9668, 0.967), and `docs/18` (0.9668, 0.967).
- Exact numeric match `|value - 0.9669| < 5e-5` in modular JSON: **none**.
- Nearest stored JSON values: `exact_coverage_K1.N100_n90_th0.5_*.cut` =
  0.9668004 (flat/NB) and 0.9667956 (NB(2,300)), and
  `boundary_exact_coverage[3].cut.coverage` = 0.9668. Distance ≥ 9.96e-5.

### 3.2 Exact candidate configurations

| DGP / conditioning | Prior / procedure | Exact cut | Other | Distance from 0.9669 | Plug-in |
|---|---|---|---|---|---|
| D-B K1 flat, N=100, n=90, theta=0.5 | flat; marginal complete data space | **0.9668004070** (rounds 0.9668) | joint 0.9643522; naive 1.0000 | −9.959e-5 | 0.9564584 |
| D-B K1 flat, N=300, n=60, theta=0.1 | flat; marginal | **0.9531267562** (rounds 0.9531) | joint 0.9358625; naive 0.9706336 | −0.013773 | 0.6316643 |
| D-B K1 flat, N=300, n=60, theta=0.1 | flat; conditional on a≥3 | **0.9670435863** (rounds 0.9670) | joint 0.9720341; naive 0.9945320; excluded mass 0.0530451 | +1.436e-4 | 0.6316643 (marginal) |
| D-A frequentist, N=60, pi=0.6, v=10 | Beta(2,3), scale-invariant N | **0.9628187479** | joint = cut | −0.004081 | **0.6744786469** |
| D-A frequentist, N=60, pi=0.3, v=10 | same | 0.9729122666 | joint = cut | +0.006012 | 0.6846526921 |

No single configuration pairs cut `0.9669` with plug-in `0.6745`. The only
stored row with plug-in 0.6745 (D-A N=60, pi=0.6, v=10) has cut 0.9628. The
Gate 8 (300,60,0.1) conditional cut 0.9670 is from a conditioning scheme
(a≥3 exclusion) that docs/21 says must not be used as overall coverage, and its
plug-in is 0.6317 marginal.

## 4. Independent reproduction and error assessment

- Candidate exact values were produced by `t0_coverage_db.py` (independent
  implementation) and match the stored Gate 8 flat table to ≤2.4e-15 and the
  stored 4-decimal boundary table within 4.8e-5 (rounding). The D-A value
  0.6744786469 was reproduced to 1.1e-16 in `t0_coverage_da.py`.
- The literal/numeric scans and Git history commands are deterministic. The
  full history search was path-limited; earlier whole-repo pickaxe showed hits
  only in Paper 1/FPC/Paper 2 archives. A remote branch not present locally or
  an uncommitted file elsewhere could still contain 0.9669; that does not make
  it sourced in this corpus. The claimant can supply such a source.
- Error assessment: no numerical error affects the withdrawal decision; the
  nearest modular candidate is 0.0001 away and has the wrong plug-in partner.

## 5. Interpretation and formal withdrawal

- 0.9669 is **not** a stored Gate 8 exact cut value. The closest values are
  produced by two different configurations and two different conditioning
  schemes; they cannot be silently rounded to 0.9669. The value 0.9670
  (conditional a≥3) is also explicitly non-marginal (docs/21 correction).
- The only literal `0.9669...` values in Git history are unrelated Paper 1/FPC
  outputs (0.966925 coverage cell and 0.966970 ratio). They are not modular
  cut-posterior coverage and do not pair with 0.6745.
- **Formal decision:** 0.9669 is withdrawn as an unsupported cut-coverage
  claim. It must not appear in any table or statement until a claimant supplies
  the generating script, DGP, prior, estimand, conditioning and run output.
  No historical file was edited; this report is the controlling statement for
  Tier 0.

## 6. Pass/fail verdict

- Provenance investigation: **COMPLETE**.
- 0.9669: **WITHDRAWN (UNSOURCED)**.
- If a later source is found, this decision must be revisited.

## 7. Per-run record

- Mathematical specification: §1.
- Exact input configuration: §2 (target value, scan scope, Git paths, candidate
  configurations N/n/theta/prior).
- Script and command: `scripts/t0_9669_audit.py`; `python scripts/t0_9669_audit.py`;
  Git commands in `results/t0_9669_git_history.txt`.
- Numerical output: `results/t0_9669_audit.json`,
  `results/t0_9669_audit_stdout.txt`, `results/t0_9669_git_history.txt`.
- Independent reproduction: exact candidate values reproduce stored
  Gate 8/D-A values; scans repeated in prior audit and now agree.
- Error assessment: §4.
- Interpretation: §5.
- Pass/fail verdict: provenance audit complete; value withdrawn.
