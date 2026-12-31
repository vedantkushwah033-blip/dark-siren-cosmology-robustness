"""Replication of the two |z|>2.5 comparisons in prediction_vs_simulation.json with 4x the replicates and new seeds. Pre-registered here before running:
(correct, f=0.2) naive_joint/pbar predicted 0.910 ; (correct, f=0.5) cut/Rbar predicted 0.950.  Nothing in the model or the prediction was changed."""
import json, numpy as np, posterior_coverage as P, analyze_predictions as A
out = []
for f, key in ((0.2, ("naive_joint", "pbar")), (0.5, ("cut", "Rbar"))):
    r = P.one_study("correct", f, "fixed", 12000, 1000, seed=777+int(100*f))
    s = r[key[0]][key[1]]["cov"]; pr = A.predict("correct", f)[key]; se = np.sqrt(s*(1-s)/12000)
    out.append(dict(f=f, method=key[0], target=key[1], predicted=pr, simulated=s, mc_se=se, z=(s-pr)/se)); print(out[-1])
json.dump(out, open("replicate_borderline_results.json", "w"), indent=1)
