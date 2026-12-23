import json, numpy as np
C = json.load(open("results/rev_discrim.json", encoding="utf-8"))["cells"]
NEST = dict(power={"power", "power_state"}, state={"state", "power_state"}, count={"count"}, mixed={"power_state"})
out = {}
for cn, c in C.items():
    truth = cn.split("__")[1]
    reps = c["per_rep"]; n = len(reps)
    row = {}
    for crit in ("sel_bic", "sel_aic", "sel_holdout"):
        sel = [r[crit] for r in reps]
        exact = sum(s == truth for s in sel); nest = sum(s in NEST[truth] and s != truth for s in sel)
        row[crit] = dict(exact=exact, nesting=nest, wrong=n - exact - nest)
    # LR for the redundant term: 2*(loglik_full - loglik_true) from BIC differences
    lr = []
    for r in reps:
        m = r["models"]; t, f = m[truth], m["power_state"]
        if truth in ("power", "state"):
            lr.append((t["bic"] - f["bic"]) + (f["p"] - t["p"]) * np.log(float(np.exp(1))) * 0 + (f["p"] - t["p"]) * 0)
    # recompute properly: LR = (bic_t - bic_f) + (p_f - p_t) * log(n_rows); n_rows from AIC/BIC difference
    lrs = []
    for r in reps:
        m = r["models"]; t, f = m.get(truth), m["power_state"]
        if truth in ("power", "state"):
            dp = f["p"] - t["p"]
            logn = ((t["bic"] - t["aic"]) / t["p"]) + 2 / 1  # bic - aic = p (log n - 2)
            lrs.append((t["aic"] - f["aic"]) + 2 * dp)
    if lrs:
        row["LR_redundant_median"] = float(np.median(lrs)); row["LR_redundant_q"] = np.percentile(lrs, [25, 75]).round(1).tolist()
        row["chi2_df"] = 4
    if truth == "state":
        z = np.array([[v for v in r["wald_z_power_terms"].values()] for r in reps], float)
        row["wald_any_power_term_|z|>1.96"] = float(np.mean(np.any(np.abs(z) > 1.96, axis=1)))
        row["wald_|z|>1.96_per_term"] = float(np.mean(np.abs(z) > 1.96))
    out[cn] = row
    print(cn.ljust(26), {k: (v if not isinstance(v, float) else round(v, 3)) for k, v in row.items()})
json.dump(out, open("results/rev_discrim_analysis.json", "w"), indent=1)
