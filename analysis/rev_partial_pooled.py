"""Pooled unmonitored/monitored relRMSE change vs FF only over all partial subsets (rev_partial), with a paired
bootstrap over replicates that resamples the same replicate indices in every cell (keeps the dependence
between the 28 contrasts)."""
import json, numpy as np
R = json.load(open("results/rev_partial.json", encoding="utf-8"))["cells"]
rng = np.random.default_rng(11)
def rel(c):
    r = c["raw"]; E = np.array(r["est"]); T = np.array(r["true"]); n = r["names"]
    return {x: (E[:, j] - T[j]) / T[j] for j, x in enumerate(n) if x[0] in "ei"}
out = {}
for g in ("0.15", "0"):
    base = rel(R[f"ffnf_none__gain{g}"]); n = len(next(iter(base.values())))
    groups = {("e", True): [], ("e", False): [], ("i", True): [], ("i", False): []}
    for cn, c in R.items():
        if not cn.endswith(f"gain{g}") or cn.startswith("ffnf_none") or cn.startswith("ffnf_0123"):
            continue
        mon = set(int(x) for x in cn.split("__")[0].split("_")[1])
        cur = rel(c)
        for p in cur:
            groups[(p[0], int(p[1:]) - 1 in mon)].append((cur[p], base[p]))
    for (k, m), pairs in groups.items():
        def stat(idx):
            return np.mean([np.sqrt((a[idx] ** 2).mean()) - np.sqrt((b[idx] ** 2).mean()) for a, b in pairs])
        est = stat(np.arange(n)); bs = [stat(rng.integers(0, n, n)) for _ in range(1000)]
        out[f"gain{g}|{k}|{'monitored' if m else 'unmonitored'}"] = dict(mean_change=round(float(est), 4), se=round(float(np.std(bs, ddof=1)), 4), n_contrasts=len(pairs))
for k, v in out.items(): print(k, v)
json.dump(out, open("results/rev_partial_pooled.json", "w"), indent=1)
