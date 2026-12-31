# 10 — Literature and novelty audit
**Method and limits.** I read the official journal pages and page-level summaries of the papers in file 02; I did **not** perform a systematic search. Everything classified below as "established" rests on textbook/classical knowledge or on the papers I actually summarised; novelty confidence is therefore capped at LOW–MEDIUM for every item. "First ever" must not be claimed.

| Proposed contribution | Closest prior result | Exact difference | Evidence | Novelty confidence |
|---|---|---|---|---|
| FPC for sample means (fixed frame) | Cochran 1977; Särndal–Swensson–Wretman 1992 | none | textbook | Clearly established prior result |
| Superpopulation vs finite-population variance; FPC disappears in total variance | Isaki & Fuller 1982; Särndal et al. 1992; Abadie–Athey–Imbens–Wooldridge 2020 (sampling vs design-based regression SEs) | restated for validation-fitted inclusion models | listing-level reading | Known result, new application |
| Two-phase variance with FPC (1−n/N) | Särndal et al. 1992 (two-phase chapter); Binder 1983 | exact enumeration check on tiny cases | textbook + my check | Clearly established prior result |
| Design-based linearisation of estimating-equation estimators | Binder 1983 | logistic inclusion model with FPC on the score covariance | classical | Known result with a new application |
| FPC on sandwich, not Hessian, under misspecification | White 1982; Binder 1983 | explicit statement and B−A identity | classical + algebra | Known result with a new application (low novelty) |
| Variance propagation from estimated response/inclusion probabilities into weighted estimators | Juillard–Chauvet 2018 (SM); Hasler 2023 (arXiv); nonresponse-weighting literature | separate validation sample independent of the catalogue; explicit cross term; finite-frame FPC for the coefficient layer | summaries read | **Known result with a new application / potentially useful extension** |
| Estimated vs oracle weights efficiency | Robins–Rotnitzky–Zhao 1994; Hirano–Imbens–Ridder 2003 | opposite sign of the effect under independence | memory/listing | Potentially useful extension (needs verification) |
| Penalised-MAP moments/bias/sandwich expansion under bounded design | general M-estimation/ridge-logistic theory | explicit constants-free bound, written proof | my proof | Novelty not established |
| Non-vanishing cross term in Hájek variance | none found | — | my derivation | Plausibly novel but unverified; likely minor |
| Reported (not reproduced) coverage study | none found | — | Exp A | Not a theoretical novelty |

**Most serious novelty risk:** a referee in survey statistics will see the manuscript as a restatement of classical FPC and sandwich results plus a variance-propagation formula that resembles the estimated-propensity literature. Dependence on the independence of validation data and catalogue indicators is what differentiates it, and that needs motivation from a real design.
