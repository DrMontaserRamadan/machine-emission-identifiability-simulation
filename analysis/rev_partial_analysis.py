"""rev_partial: (1) prospective validation of the frozen FIM predictions; (2) per-machine monitored vs
unmonitored effects relative to the FF-only cell, paired by replicate (common random numbers)."""
import json, numpy as np
from scipy.stats import spearmanr
R = json.load(open("results/rev_partial.json", encoding="utf-8"))["cells"]
P = json.load(open("analysis/prereg/fim_predictions.json"))["cells"]
rng = np.random.default_rng(20261121)
out = {"validation": {}, "per_machine": {}}
for g in ("0.15", "0"):
    xs, ys, xa, ya, cls = [], [], [], [], []
    for sub in P:
        cell = R[f"{sub}__gain{g}"]
        for n, p in P[sub].items():
            q = cell["params"][n]
            xs.append(p["P1_relse"]); ys.append(q["median_rel_se"])
            xa.append(p["P2_relrmse"]); ya.append(q["rel_rmse"])
            cls.append((p["P2_relrmse"] < 0.25, q["rel_rmse"] < 0.25))
    c = np.array(cls)
    out["validation"][g] = dict(spearman_P1_relse=spearmanr(xs, ys)[0], spearman_P2_relrmse=spearmanr(xa, ya)[0],
                               median_relse_over_P1=float(np.median(np.array(ys) / np.array(xs))),
                               TP=int((c[:, 0] & c[:, 1]).sum()), FP=int((c[:, 0] & ~c[:, 1]).sum()),
                               FN=int((~c[:, 0] & c[:, 1]).sum()), TN=int((~c[:, 0] & ~c[:, 1]).sum()))
    print("gain", g, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in out["validation"][g].items()})


def relerr(cell):
    raw = cell["raw"]; E = np.array(raw["est"]); T = np.array(raw["true"]); names = raw["names"]
    return {n: (E[:, j] - T[j]) / T[j] for j, n in enumerate(names) if n[0] in "ei"}


B = 2000
for g in ("0.15", "0"):
    base = relerr(R[f"ffnf_none__gain{g}"])
    rows = []
    for sub in P:
        if sub == "ffnf_none":
            continue
        mon = set(int(c) for c in sub.split("_")[1])
        cur = relerr(R[f"{sub}__gain{g}"])
        for n in cur:
            m = int(n[1:]) - 1
            a, b = cur[n] ** 2, base[n] ** 2
            idx = rng.integers(0, len(a), (B, len(a)))
            d = np.sqrt(a[idx].mean(1)) - np.sqrt(b[idx].mean(1))
            rows.append(dict(sub=sub, param=n, monitored=m in mon, rmse=float(np.sqrt(a.mean())),
                             rmse_ffonly=float(np.sqrt(b.mean())), diff=float(np.sqrt(a.mean()) - np.sqrt(b.mean())),
                             se=float(d.std(ddof=1))))
    out["per_machine"][g] = rows
    for kind in ("e", "i"):
        for monv in (True, False):
            sel = [r for r in rows if r["param"][0] == kind and r["monitored"] == monv]
            z = np.array([r["diff"] / r["se"] for r in sel]); d = np.array([r["diff"] for r in sel])
            print(f"gain {g} {kind} {'monitored  ' if monv else 'unmonitored'} n={len(sel)} mean diff {d.mean():+.3f} "
                  f"range [{d.min():+.3f},{d.max():+.3f}] #z>2: {(z > 2).sum()} #z<-2: {(z < -2).sum()}")
json.dump(out, open("results/rev_partial_analysis.json", "w"), indent=1)
