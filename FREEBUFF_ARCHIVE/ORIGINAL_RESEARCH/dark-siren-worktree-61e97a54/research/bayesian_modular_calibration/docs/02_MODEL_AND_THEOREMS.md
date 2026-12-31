# Model specification, theorems and proofs (Phase 2)

Status of everything below: **derived and proved here; each statement checked numerically by an independent script
(`verification/verify_independent.py`) and by the automated tests. No originality is claimed (Section 7).**
Evidence labels: [P] proof given below; [N] numerically verified; [E] exploratory exact computation (not confirmatory).

## 1. Setting and notation (one stratum; strata are a priori independent, so K-stratum functionals are sums)

* **Analysis frame.** A finite frame has an unknown number N of units in the stratum. Each unit is *catalogued*
  independently with selection probability pi in (0,1); c = number catalogued (observed), u = N - c = number
  uncatalogued (unobserved). The finite-population target is the census total tau = g (c + u) (g a known stratum value);
  equivalently u.
* **Independent validation sample.** A separate sample of v units drawn independently of the catalogue; r of them are
  catalogued, r | pi ~ Bin(v, pi). (Superpopulation form. The finite-validation-frame form is Theorem 4.)
* **Priors.** pi ~ Beta(a,b); N | lambda ~ Poisson(lambda); lambda ~ Gamma(shape s, rate rho). The case s = rho = 0 is the
  improper scale-invariant prior p(lambda) proportional to 1/lambda and requires c >= 1.
* **Thinning fact.** Given (lambda, pi): c ~ Pois(lambda pi), u ~ Pois(lambda(1-pi)), independent.

## 2. The three posteriors for u

* **Plug-in.** Replace pi by a point estimate pihat (default: posterior mean (a+r)/(a+b+v)); use p(u | c, pihat) of Prop. 1.
* **Modular (cut).** p_cut(u|data) = integral p(u | c, pi) Beta(pi; a+r, b+v-r) dpi. Information flows validation -> catalogue only.
* **Full joint.** p_joint(u|data) = integral p(u | c, pi) p(pi | c, r) dpi, with p(pi|c,r) proportional to
  Beta(pi; a+r, b+v-r) * L_c(pi), L_c(pi) = integral Pois(c; lambda pi) Gamma(lambda; s, rho) dlambda.

## 3. Results

**Proposition 1 (conditional law).** [P][N] For s + c > 0, given (c, pi), u ~ NegBin with size s + c and success
probability p = (rho + pi)/(1 + rho): P(u) = Gamma(u+s+c)/(Gamma(s+c) u!) p^(s+c) (1-p)^u.
*Proof.* p(lambda | c, pi) proportional to Pois(c; lambda pi) Gamma(lambda; s, rho) proportional to lambda^(s+c-1) exp(-(rho+pi) lambda),
i.e. Gamma(s+c, rho+pi). By the thinning fact u | lambda, c, pi ~ Pois(lambda(1-pi)). A Gamma(m, rate q) mixture of
Pois(lambda(1-pi)) is NegBin(size m, prob q/(q+1-pi)); here q = rho+pi so prob = (rho+pi)/(1+rho). QED

**Theorem 1 (closed-form joint posterior).** [P][N] For proper priors,
P(c, r, u) = C(v,r) Gamma(s+c+u) rho^s / (c! u! Gamma(s) (1+rho)^(s+c+u)) * B(a+r+c, b+v-r+u)/B(a,b),
hence p_joint(u | c, r) is proportional to Gamma(s+c+u)/u! * (1+rho)^(-u) * B(a+r+c, b+v-r+u) (normalised over u >= 0).
*Proof.* Integrate lambda: integral Pois(c; lambda pi) Pois(u; lambda(1-pi)) Gamma(lambda; s, rho) dlambda
= pi^c (1-pi)^u rho^s Gamma(s+c+u) / (c! u! Gamma(s) (1+rho)^(s+c+u)). Multiply by Beta(pi; a,b) Bin(r; v, pi) and integrate pi
using the Beta integral. The posterior is the ratio of P(c,r,u) to its sum over u. QED

**Theorem 2 (feedback; when cut = joint).** [P][N]
(i) p(pi | c, r) proportional to Beta(pi; a+r, b+v-r) * pi^c (rho+pi)^(-(s+c)). In the scale-invariant case s = rho = 0
(c >= 1) L_c(pi) = 1/c is constant, so p(pi | c, r) = Beta(a+r, b+v-r) and **p_joint(u | data) = p_cut(u | data) exactly**.
(ii) If s, rho > 0 then p_joint(u | data) differs from p_cut(u | data) for every data set.
*Proof.* (i) integral Pois(c; lambda pi) lambda^(-1) dlambda = Gamma(c)/(c! ) = 1/c, free of pi. (ii) d/dpi log L_c = c/pi - (s+c)/(rho+pi)
= (c rho - s pi)/(pi (rho+pi)); for s, rho > 0 this is not identically zero (the numerator vanishes at one point at most), so L_c is
non-constant and p(pi | c, r) is a non-trivial reweighting of the cut Beta. By Proposition 1, p(u | data) is a mixture over pi of
NegBin pmfs, which are polynomial in (1-p)=(1-pi)/(1+rho) for each fixed u; the pmf sequence over all u >= 0 therefore determines the
moments E[(1-pi)^u (rho+pi)^(s+c)] of a measure on [0,1], and a measure on a bounded interval is determined by its moments
(Hausdorff). Different mixing measures therefore give different pmfs. QED
*Remark.* The no-feedback identity is the statement that the catalogue count c is ancillary for pi under scale-invariant priors.
It is elementary conjugate algebra; it is a *clean sufficient and necessary condition inside this model*, not a general theorem.

**Theorem 3 (closed-form cut moments, integrability, ordering).** Let s = rho = 0, c >= 1, pi | V ~ Beta(alpha, beta)
(alpha = a+r, beta = b+v-r). [P][N]
(i) p_cut(u) = Gamma(u+c)/(Gamma(c) u!) * B(alpha+c, beta+u)/B(alpha, beta) (beta-negative-binomial); its tail is ~ u^(-alpha-1).
(ii) E[u] = c beta/(alpha-1) is finite iff alpha > 1; Var[u] = c beta (alpha+beta-1)(alpha+c-1)/((alpha-1)^2 (alpha-2)) is finite iff alpha > 2.
(iii) With any deterministic pihat equal to the posterior mean alpha/(alpha+beta): E_cut[u] > E_plug[u] and Var_cut[u] > Var_plug[u],
where E_plug = c(1-pihat)/pihat, Var_plug = c(1-pihat)/pihat^2 (the Horvitz-Thompson form).
(iv) Var_cut[u] - Var_plug[u] = c (E f(pi) - f(pihat)) + c^2 Var(1/pi) with f(pi) = (1-pi)/pi^2, both terms >= 0, and
Var(1/pi) = (alpha+beta-1) beta/((alpha-1)^2 (alpha-2)). The "estimated-weight" term c^2 Var(1/pi) divided by the plug-in variance tends to
c/(pi0 v) as v -> infinity with r/v -> pi0.
*Proof.* (i) Mix the NegBin of Prop. 1 (size c, prob pi) over Beta(alpha,beta): integral pi^c (1-pi)^u Beta(pi; alpha,beta) dpi = B(alpha+c, beta+u)/B(alpha,beta).
Stirling gives the tail exponent. (ii) E[u | pi] = c(1-pi)/pi and E[pi^(-1)] = B(alpha-1,beta)/B(alpha,beta) = (alpha+beta-1)/(alpha-1), finite iff alpha > 1, so E[u] = c(E pi^(-1) - 1) = c beta/(alpha-1).
E[pi^(-2)] = (alpha+beta-1)(alpha+beta-2)/((alpha-1)(alpha-2)), finite iff alpha > 2. By total variance, Var u = E[Var(u|pi)] + Var(E[u|pi]) = c(E pi^(-2) - E pi^(-1)) + c^2 (E pi^(-2) - (E pi^(-1))^2). With A = alpha-1, S = alpha+beta-1:
first bracket = (S/A)((S-1)/(A-1) - 1) = S beta/(A(A-1)); second = S/(A^2 (A-1)) (A(S-1) - S(A-1)) = S beta/(A^2 (A-1)).
Sum = c S beta (A + c)/(A^2 (A-1)), which is the stated formula. (iii) x -> (1-x)/x is strictly convex on (0,1), so Jensen gives E[(1-pi)/pi] > (1-pihat)/pihat when pihat = E pi and pi is non-degenerate; f(pi) = (1-pi)/pi^2 has f'' = 2(3-pi)/pi^4 > 0, so E f(pi) > f(pihat), and the second term c^2 Var(1/pi) > 0. (iv) is the decomposition just proved; the limit uses alpha ~ v pi0, beta ~ v(1-pi0). QED

**Consequence (boundary case) [P][N].** With a uniform prior Beta(1,1) and zero validation hits (r = 0), alpha = 1: E[1/pi] diverges logarithmically
(verified by quadrature, check V10), so the cut and joint posteriors of the census total have **infinite mean** whenever c > 0.
A weakly informative prior with a > 2 (or enough validation hits) is needed for a finite posterior variance.

**Theorem 4 (Bayesian finite-population correction for a frame proportion).** [P][N, exact rational arithmetic]
Let the validation frame have M exchangeable units, each a success with probability pi ~ Beta(a,b), S the number of successes,
pi_F = S/M. An SRSWOR (or any non-informative design) of n units shows r successes. Then S = r + S', S' ~ BetaBin(M-n; a+r, b+n-r) and
Var(pi_F | r) = (1 - n/M)(1 + (a+b)/M) * Var(pi | r), where Var(pi | r) = alpha beta/((alpha+beta)^2 (alpha+beta+1)), alpha = a+r, beta = b+n-r.
*Proof.* Given pi the units are iid Bernoulli(pi); the design is ignorable, so pi | r ~ Beta(a+r, b+n-r) and, given pi, the M-n unsampled units are
iid Bernoulli(pi): S' | pi ~ Bin(M-n, pi), hence S' ~ BetaBin(M-n; alpha, beta) with variance m alpha beta (alpha+beta+m)/((alpha+beta)^2 (alpha+beta+1)), m = M-n.
Since alpha+beta+m = a+b+M and pi_F = (r+S')/M, Var(pi_F | r) = m (a+b+M)/M^2 * Var(pi | r) = (1-n/M)(1+(a+b)/M) Var(pi | r). QED
*Interpretation.* The frequentist factor (1-n/M) appears for the finite-frame target; it is absent for the superpopulation target pi (consistent with the
earlier FPC rule), and it is multiplied by a prior-sample-size correction (1+(a+b)/M). At n = M the posterior is a point mass.

**Proposition 5 (FPC inside the count model).** [P][N] For s = rho = 0, Var(u | c, pi) = c(1-pi)/pi^2 and the superpopulation posterior variance
of lambda | c, pi ~ Gamma(c, rate pi) is c/pi^2; their ratio is exactly (1 - pi): the catalogue's selection fraction plays the role of the sampling fraction.

**Proposition 6 (exact Bayesian calibration of the joint posterior).** [P][E] For any interval rule I(c, r), P(u in I) = E[ P_joint(u in I | c, r) ]
(tower property). Hence the joint equal-tailed interval, chosen to have posterior mass >= level, has Bayesian coverage >= level, and any other method has Bayesian
coverage equal to the average *joint* posterior mass of its intervals. Exploratory exact values are in `verification/exact_calibration_results.json`.

## 4. Identifiability and regularity conditions

* pi is identified by the validation sample (v >= 1; consistent as v -> infinity). Given pi, N is identified through c; lambda is not separately identified and
  not needed. The catalogue count carries no information on pi under the scale-invariant prior (Thm 2).
* Existence conditions: s + c > 0 (so c >= 1 when s = 0); finite posterior mean needs alpha > 1, finite variance needs alpha > 2.
* Prior-predictive exactness (Prop. 6) needs proper priors (s, rho > 0).

## 5. Explicit limits of what is proved

* Everything is for a **single-stratum count model with independent Bernoulli selection**; no covariate-dependent logistic model, no continuous outcome functional,
  no weighted (Hajek) ratio estimator, no H0 likelihood.
* **No frequentist-coverage theorem is proved.** The exploratory exact tables are calculations at chosen parameter values, not theorems.
* The finite-validation-frame result (Thm 4) is for a proportion, and is not yet connected to the count posterior of Section 2.

## 6. Counterexamples and boundary cases checked

c = 0 under scale-invariant prior (undefined; code raises); r = 0 with a <= 1 (infinite mean); r = 0 and MLE plug-in (weights undefined; code raises);
n = M in Thm 4 (zero variance; tested); heavy-tailed pmf truncation reports the tail mass.

## 7. Originality status

**Not established.** Propositions 1 and Theorems 2-3 are elementary Poisson-Gamma-Beta calculations, and the identity "Bayes with a scale-invariant prior reproduces the
Horvitz-Thompson form" is plausibly known. What may be new is the combination (validation-sample selection probabilities, exact cut vs joint comparison, closed-form
estimated-weight term, finite-frame FPC); that must be tested against the literature in Phase 7 and not asserted here.
