# Deliverable 2: Track B model specification, verified from code (2026-12-14)
Source: branch `research/strict-inclusion-posterior-mode-20261120` (tip 4c512e03), read only. Files: `src/dark_siren_robustness/generative_selection.py`, `shared_inclusion_likelihood.py`, `inclusion_posterior.py`, `scripts/run_independent_validation_inclusion_h0_smoke.py`, design document of 2026-11-08. Nothing was modified.

## 1. Data generation (as coded)
* Frame: U_N = {1..N}, N = `n_parent`. z_i i.i.d. from a fixed density on [z_min, z_max] (`_sample_from_density`). So U is a **random** frame (superpopulation draw).
* Retention: R_i = 1{u_i < p(z_i)}, u_i ~ U(0,1) drawn from the same generator but **independently of hosts and events**; p(z) = floor + (1 - floor)/(1 + exp((z - mid)/w)). Given z, R_i independent across i. The catalogue is C = {i : R_i = 1}; **fixed once drawn**, random across replicates.
* Event hosts: candidate hosts J drawn **with replacement** from all N parent objects, P(J = i) proportional to w(z_i) = 1 + 1.5 (z_i - z_min)/(z_max - z_min). Selection depends on z only, **not on R**. Measured distance d ~ N(c z_J / H0_true, sigma^2); an event is detected iff d >= threshold; the first `n_detected` detected candidates are kept. Uncatalogued hosts can host events. No host is removed from the catalogue.
* Validation: a separately seeded frame of M objects (z, R) with the same law (seeds must differ; enforced), then an SRS without replacement of size n_val. Independent of the analysis population; the pairs are exchangeable and, given the validation frame being i.i.d., i.i.d.
* Observed: catalogue redshifts {z_i : i in C}; event distances d_e; validation pairs (z, R). Truth files are kept out of inference.
## 2. Answers to the required questions
| Question | Answer from code |
|---|---|
| How is the finite population generated? | i.i.d. redshifts, random frame of size N |
| How are event hosts selected? | with replacement, P proportional to w(z), then detection by distance threshold |
| How are retention indicators generated? | independent Bernoulli(p(z_i)) |
| Event-host selection and retention independent given the frame? | **Yes.** Host choice uses only z; R uses only z and its own uniforms; detection uses d only |
| Is the validation sample independent? | Yes (independent frame and seed) |
| With or without replacement? | hosts with replacement; validation SRS without replacement from its own frame |
| Catalogue fixed or random? | fixed within a dataset, random across datasets |
| Shared latent variables among events? | The frame U and the catalogue C (shared across events); H0_true |
| How are inclusion probabilities estimated? | logistic polynomial (degree d) fitted to validation labels, Gaussian prior, adaptive Gauss-Hermite quadrature nodes with importance weights |
| How is uncertainty propagated? | see section 4 |
The four dependence notions: (1) conditional independence given the realised frame: events, retention and validation are mutually independent given U (exact, by construction); (2) marginal dependence through the random frame: E and C share U only; (3) shared sampling indicators: none (event selection does not use R); (4) design-based finite-population dependence: absent, because hosts are drawn with replacement and not removed from C, so no (1 - n/N) factor arises from the event sampling.
## 3. Model specification
Parameters: theta (logistic coefficients, Gaussian prior, degree d in {1, 2}), H0 (uniform prior on [30, 110] grid). Module 1: Bernoulli logistic likelihood of the validation labels. Module 2 (selected event likelihood): with host weights g_i(theta) proportional to w(z_i) / pi(z_i; theta) over i in C, normalised to sum 1,
 L(E | h, theta) = prod_e [ sum_{i in C} g_i(theta) phi(d_e; c z_i / h, sigma) ] / beta(h; theta)^{n_e},  beta(h; theta) = sum_{i in C} g_i(theta) P(d >= threshold | z_i, h).
This is a proper density of the observed detected distances **given the catalogue-plug-in host law**; the catalogue is a plug-in and has no likelihood.
Estimand: **H0 (scalar)**. The repository has no finite-population mean mu_N = N^-1 sum_i Y_i because no outcome Y_i exists; the finite objects enter only through the host law. mu_N is **not** substituted; defining one would be a new estimand (for example Y_i = g(z_i)) requiring approval.
## 4. What the implementation actually computes (finding)
`shared_inclusion_selected_log_likelihood` returns node log-likelihoods and `marginal_log_likelihood = logsumexp_k( log w_k + node_log_selected_k(h) )`, and `normalize_h0_posterior` normalises this **once** over the H0 grid. Hence
 p_repo(h | E, V) proportional to pi(h) sum_k w_k L(E | h, theta_k) ≈ pi(h) integral p(theta | V) L(E | h, theta) dtheta.
This is exactly the h-marginal of the joint posterior pi(h) pi(theta) p(V | theta) L(E | h, theta) (V and E conditionally independent given theta): **events feed back on theta**. A cut posterior is p_cut(h) = integral p(h | E, theta) p(theta | V) dtheta, with p(h | E, theta) = pi(h) L(E | h, theta) / m(theta), m(theta) = integral pi L dh. The two differ in the theta-weights: w_k (cut) versus w_k m_k / sum_j w_j m_j (repo). They coincide iff m(theta) is constant on the support of p(theta | V).
The design document (sections 5-6) states the construction is "an explicitly modular/cut posterior ... GW data do not feed back into theta". That statement is **incorrect for the marginal likelihood actually coded**; the code is a joint posterior of the pseudo-model. Consequently my earlier statements (docs/08, 09 and the status tables) that "the full joint posterior is not implemented in Track B" and that Track B "implements the cut posterior" are **wrong**; the implemented method is the joint (in the pseudo-model) and a true cut would be a different, easily computed, object. Logged BMC-024.
**Exploratory evidence (one dataset, not a study):** seed defaults, n_parent 1200, n_det 30, n_val 300, degree 1, quadrature order 15 (225 nodes; importance ESS about 20), uniform H0 prior on the saved 81-point grid. Posterior mean / sd / 95% interval: repo (joint) 73.79 / 4.59 / [64.11, 82.08]; cut (per-node normalised) 73.27 / 4.63 / [63.55, 81.67]; plug-in at the node nearest the posterior mean 73.12 / 4.27 / [64.18, 80.93]. Total-variation distance between theta-weights (cut vs joint) 0.117. Files: `trackb_diagnostic/`. One draw, coarse grid and coarse quadrature: it shows that the two constructions differ numerically, not by how much in general.
