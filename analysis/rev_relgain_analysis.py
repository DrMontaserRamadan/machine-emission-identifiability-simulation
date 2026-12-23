"""rev_relgain: standard (unit-gain) vs blind relative-calibration estimator on identical datasets."""
import json, numpy as np
R = json.load(open("results/rev_relgain.json", encoding="utf-8"))["cells"]
rng = np.random.default_rng(7)
out = {}
for cn, c in R.items():
    s, r = c["summary"], c["summary_rel"]
    names = c["raw"]["names"]
    Es, Er, T = np.array(c["raw"]["est"]), np.array(c["raw_rel"]["est"]), np.array(c["raw"]["true"])
    M = sum(1 for n in names if n[0] == "e")
    row = dict(n=s["n_reps"], conv_std=s["n_converged"], conv_rel=c["n_converged_rel"], iters=c["mean_n_iter_rel"])
    for kind in "ei":
        idx = [names.index(f"{kind}{m+1}") for m in range(M)]
        es, er = (Es[:, idx] - T[idx]) / T[idx], (Er[:, idx] - T[idx]) / T[idx]
        row[f"{kind}_rmse_std"] = np.sqrt((es ** 2).mean(0)).round(3).tolist()
        row[f"{kind}_rmse_rel"] = np.sqrt((er ** 2).mean(0)).round(3).tolist()
        # common-scale component vs residual (machine-specific) error under relgain
        com = er.mean(1, keepdims=True)
        row[f"{kind}_rel_machine_specific_rmse"] = np.sqrt(((er - com) ** 2).mean(0)).round(3).tolist()
        row[f"{kind}_std_machine_specific_rmse"] = np.sqrt(((es - es.mean(1, keepdims=True)) ** 2).mean(0)).round(3).tolist()
        # paired bootstrap of worst-machine RMSE difference
        idxb = rng.integers(0, len(es), (2000, len(es)))
        d = np.sqrt((er[idxb] ** 2).mean(1)).max(1) - np.sqrt((es[idxb] ** 2).mean(1)).max(1)
        row[f"{kind}_worst_diff_rel_minus_std"] = [round(float(np.sqrt((er**2).mean(0)).max() - np.sqrt((es**2).mean(0)).max()), 3), round(float(d.std()), 3)]
    row["share_rmse_std"] = np.round(c["share_std_rmse"], 4).tolist()
    row["share_rmse_rel"] = np.round(c["share_rel_rmse"], 4).tolist()
    row["share_relrmse_std"] = np.round(c["share_std_rel_rmse"], 3).tolist()
    row["share_relrmse_rel"] = np.round(c["share_rel_rel_rmse"], 3).tolist()
    row["gain_ratio_log_err_sd"] = np.round(c["gain_ratio_log_error_sd"], 4).tolist()
    row["gain_ratio_log_err_mean"] = np.round(c["gain_ratio_log_error_mean"], 4).tolist()
    row["coverage_std_e"] = s["mean_coverage_e"]; row["coverage_rel_e_conditional"] = r["mean_coverage_e"]
    row["anchor_informed_cov"] = {k: round(float(np.mean([v for n, v in d.items() if n[0] == "e"])), 3)
                                  for k, d in c["anchor_informed_coverage_rel"].items()}
    out[cn] = row
    print(f"\n== {cn}  n={row['n']} conv std/rel {row['conv_std']}/{row['conv_rel']} iters {row['iters']:.1f}")
    for k in ("e_rmse_std", "e_rmse_rel", "e_std_machine_specific_rmse", "e_rel_machine_specific_rmse",
              "i_rmse_std", "i_rmse_rel", "e_worst_diff_rel_minus_std", "i_worst_diff_rel_minus_std",
              "share_relrmse_std", "share_relrmse_rel", "gain_ratio_log_err_sd", "gain_ratio_log_err_mean",
              "coverage_std_e", "coverage_rel_e_conditional", "anchor_informed_cov"):
        print(f"  {k}: {row[k]}")
json.dump(out, open("results/rev_relgain_analysis.json", "w"), indent=1)
