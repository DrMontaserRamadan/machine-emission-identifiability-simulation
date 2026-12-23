"""rev_relgain2 / rev_relgain3: unit-gain vs relative calibration per cell, read from the cell cache
(results/_partial_v2/<exp>/*.json) so finished cells can be analysed before the experiment completes.
Writes results/rev_relgain23_analysis.json and prints a compact table."""
import glob
import io
import json
import os

import numpy as np

MON = {"full": [0, 1, 2, 3], "ffnf_01": [0, 1], "ffnf_0": [0], "ff_only": [], "nfonly_0123": [0, 1, 2, 3],
       "grid_full": [0, 1, 2, 3]}


def load(exp):
    return {os.path.basename(p)[:-5]: json.load(io.open(p, encoding="utf-8"))
            for p in sorted(glob.glob(f"results/_partial_v2/{exp}/*.json"))}


def analyse(cell, net):
    names = cell["raw"]["names"]
    T = np.array(cell["raw"]["true"])
    M = sum(1 for n in names if n[0] == "e")
    out = dict(n=cell["n_rep"], conv_std=cell["summary"]["n_converged"], conv_rel=cell.get("n_converged_rel"),
               beta_upper_std=cell["summary"].get("frac_beta_at_upper_bound"))
    for tag, raw in (("std", cell["raw"]), ("rel", cell["raw_rel"])):
        E = np.array(raw["est"])
        for k in "ei":
            idx = [names.index(f"{k}{m + 1}") for m in range(M)]
            r = (E[:, idx] - T[idx]) / T[idx]
            rm = np.sqrt((r ** 2).mean(0))
            spec = np.sqrt(((r - r.mean(1, keepdims=True)) ** 2).mean(0))
            out[f"{k}_{tag}_worst"] = round(float(rm.max()), 3)
            out[f"{k}_{tag}_mean"] = round(float(rm.mean()), 3)
            out[f"{k}_{tag}_spec_mean"] = round(float(spec.mean()), 3)
    mon = list(range(M)) if net in ("full", "nfonly_0123", "grid_full") else MON.get(net, list(range(M)))
    for tag in ("std", "rel"):
        sh = np.array(cell[f"share_{tag}_rel_rmse"])
        out[f"share_{tag}_mon"] = round(float(sh[mon].mean()), 3) if mon else None
        un = [m for m in range(M) if m not in mon]
        out[f"share_{tag}_unmon"] = round(float(sh[un].mean()), 3) if un else None
    if "anchor_informed_coverage_rel_log" in cell:
        for key, lab in (("anchor_informed_coverage_rel", "covadd"), ("anchor_informed_coverage_rel_log", "covlog")):
            d = cell[key]
            out[lab] = {sg: round(float(np.mean([v for n, v in d[sg].items() if n[0] == "e"])), 3) for sg in d}
        out["cov_rel_e_unaugmented"] = cell["summary_rel"]["mean_coverage_e"]
    if "gain_ratio_coverage" in cell:
        out["gain_ratio_cov"] = [round(x, 2) for x in cell["gain_ratio_coverage"][1:]]
        out["gain_ratio_se_median"] = [round(x, 3) for x in cell["gain_ratio_median_se"][1:]]
        out["n_logg_at_bound"] = cell.get("n_logg_at_bound")
    out["gain_ratio_err_sd"] = [round(x, 3) for x in cell["gain_ratio_log_error_sd"][1:]]
    pk = cell["params_rel"].get("k") or {}
    out["k_rel_mean"] = round(pk.get("mean_est", float("nan")), 3)
    pb = cell["params_rel"].get("beta") or {}
    out["beta_rel_median_over_true"] = round(pb.get("median_est", float("nan")) / pb.get("true", float("nan")), 3) if pb else None
    return out


res = {}
for exp in ("rev_relgain2", "rev_relgain3"):
    res[exp] = {}
    for cn, cell in load(exp).items():
        net = cn.split("__")[0]
        res[exp][cn] = analyse(cell, net)
json.dump(res, open("results/rev_relgain23_analysis.json", "w"), indent=1)
for exp, cells in res.items():
    print(f"\n=== {exp}")
    print(f"{'cell':30s} conv s/r | e worst s/r  | e mean s/r   | e spec s/r   | i mean s/r   | share mon s/r | share unmon s/r | k_rel beta/true")
    for cn, o in cells.items():
        print(f"{cn:30s} {o['conv_std']}/{o['conv_rel']} | {o['e_std_worst']:.3f}/{o['e_rel_worst']:.3f} | {o['e_std_mean']:.3f}/{o['e_rel_mean']:.3f} | "
              f"{o['e_std_spec_mean']:.3f}/{o['e_rel_spec_mean']:.3f} | {o['i_std_mean']:.3f}/{o['i_rel_mean']:.3f} | "
              f"{o['share_std_mon']}/{o['share_rel_mon']} | {o['share_std_unmon']}/{o['share_rel_unmon']} | {o['k_rel_mean']} {o['beta_rel_median_over_true']}")
        if "covlog" in o:
            print(f"   coverage e (rel calib): unaugmented {o['cov_rel_e_unaugmented']:.3f}; additive {o['covadd']}; log {o['covlog']}")
            print(f"   gain-ratio coverage {o['gain_ratio_cov']} median SE {o['gain_ratio_se_median']} err SD {o['gain_ratio_err_sd']} at bound {o['n_logg_at_bound']}")
