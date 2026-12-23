"""Summarise replication_raw.json into replication_summary.json (+ printed table). Bootstrap MCSE over replicates."""
import json, os
import numpy as np
from rsim import E_TRUE, I_TRUE

HERE = os.path.dirname(os.path.abspath(__file__))
TR = np.r_[E_TRUE, I_TRUE]
B = 2000
rng = np.random.default_rng(7)


def stats(est, se):
    """est, se: (n, 8). Returns worst-machine median relSE (e, i), worst relRMSE (e, i), coverage."""
    rse = np.median(se / TR, axis=0)
    rmse = np.sqrt(np.mean((est - TR) ** 2, axis=0)) / TR
    cov = np.mean(np.abs(est - TR) <= 1.96 * se, axis=0)
    return dict(max_med_relSE_e=rse[:4].max(), max_med_relSE_i=rse[4:].max(),
                max_relRMSE_e=rmse[:4].max(), max_relRMSE_i=rmse[4:].max(),
                cov_e=cov[:4].mean(), cov_i=cov[4:].mean())


def boot(est, se):
    n = est.shape[0]
    base = stats(est, se)
    reps = [stats(est[ix], se[ix]) for ix in rng.integers(0, n, (B, n))]
    return {k: (float(v), float(np.std([r[k] for r in reps]))) for k, v in base.items()}


raw = {}
nfail = {}
for line in open(os.path.join(HERE, "replication_raw.jsonl")):
    o = json.loads(line)
    if "failed" in o:
        nfail[o["cell"]] = nfail.get(o["cell"], 0) + 1
        continue
    raw.setdefault(o["cell"], []).append(o)
summary = {}
for cell, reps in raw.items():
    est = np.array([r["est"] for r in reps])
    out = dict(n=len(reps), n_failed=nfail.get(cell, 0))
    for m in ("iid", "blk30", "blk120", "blk480"):
        se = np.array([r["se_" + m] for r in reps])
        out[m] = boot(est, se)
        out[m]["med_relSE_logbeta"] = float(np.median([r["se_" + m + "_logbeta"] for r in reps]))
    se_iid = np.array([r["se_iid"] for r in reps])
    oe = np.array([r["oaat_e"] for r in reps])
    oi = np.array([r["oaat_i"] for r in reps])
    out["vif_e_median"] = np.median(se_iid[:, :4] / oe, axis=0).tolist()  # joint SE / one-at-a-time SE
    out["vif_i_median"] = np.median(se_iid[:, 4:] / oi, axis=0).tolist()
    out["oaat_relSE_e_median"] = np.median(oe / E_TRUE, axis=0).tolist()
    out["oaat_relSE_i_median"] = np.median(oi / I_TRUE, axis=0).tolist()
    out["corr_Ps_mean"] = np.mean([r["corr_Ps"] for r in reps], axis=0).tolist()
    out["beta_median"] = float(np.median([r["beta"] for r in reps]))
    out["beta_relRMSE"] = float(np.sqrt(np.mean((np.array([r["beta"] for r in reps]) / 3.5 - 1) ** 2)))
    out["placed_mean"] = float(np.mean([r["placed"] for r in reps]))
    out["requested"] = reps[0]["requested"]
    out["frac_dropped_mean"] = float(np.mean([r["frac_dropped"] for r in reps]))
    out["secs_mean"] = float(np.mean([r["secs"] for r in reps]))
    summary[cell] = out
json.dump(summary, open(os.path.join(HERE, "replication_summary.json"), "w"), indent=1)

f = lambda t: f"{t[0]:.3f} ({t[1]:.3f})"
print("cell | n | maxmed relSE e | maxmed relSE i | max relRMSE e | max relRMSE i | cov e | cov i  [blk120]")
for c, o in summary.items():
    s = o["blk120"]
    print(c, o["n"], f(s["max_med_relSE_e"]), f(s["max_med_relSE_i"]), f(s["max_relRMSE_e"]), f(s["max_relRMSE_i"]),
          f(s["cov_e"]), f(s["cov_i"]), sep=" | ")
print()
for c, o in summary.items():
    print(c, "iid e/i", round(o["iid"]["max_med_relSE_e"][0], 4), round(o["iid"]["max_med_relSE_i"][0], 4),
          "blk30", round(o["blk30"]["max_med_relSE_e"][0], 4), round(o["blk30"]["max_med_relSE_i"][0], 4),
          "blk480", round(o["blk480"]["max_med_relSE_e"][0], 4), round(o["blk480"]["max_med_relSE_i"][0], 4),
          "logbeta SE", round(o["blk120"]["med_relSE_logbeta"], 4), "beta med", round(o["beta_median"], 2),
          "VIF e", np.round(o["vif_e_median"], 2), "VIF i", np.round(o["vif_i_median"], 2),
          "oaat relSE e/i", np.round(np.max(o["oaat_relSE_e_median"]), 4), np.round(np.max(o["oaat_relSE_i_median"]), 4),
          "corrPs", np.round(np.mean(o["corr_Ps_mean"]), 3), "placed", o["placed_mean"], "/", o["requested"],
          "drop", round(o["frac_dropped_mean"], 3), "t", round(o["secs_mean"]))
