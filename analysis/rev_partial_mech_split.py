"""rev_partial_mech: unmonitored-machine relRMSE change vs the FF-only network in the SAME error condition,
paired by replicate. Tests which error source drives the unmonitored penalty."""
import json, numpy as np
C = json.load(open("results/rev_partial_mech.json", encoding="utf-8"))["cells"]
rng = np.random.default_rng(3)
out = {}
def rel(cell):
    r = cell["raw"]; E = np.array(r["est"]); T = np.array(r["true"]); n = r["names"]
    return {x: (E[:, j] - T[j]) / T[j] for j, x in enumerate(n) if x[0] in "ei"}
for cond in ("default", "gain0", "tracer0", "gain0_tracer0", "clean"):
    base = rel(C[f"nfnone__{cond}"])
    for net, mon in (("nf0", {0}), ("nf01", {0, 1}), ("nf23", {2, 3})):
        cur = rel(C[f"{net}__{cond}"])
        for kind in "ei":
            un = [f"{kind}{m+1}" for m in range(4) if m not in mon]
            a = np.array([cur[p] for p in un]).T; b = np.array([base[p] for p in un]).T
            d = np.sqrt((a**2).mean(0)).mean() - np.sqrt((b**2).mean(0)).mean()
            bs = []
            for _ in range(2000):
                i = rng.integers(0, len(a), len(a))
                bs.append(np.sqrt((a[i]**2).mean(0)).mean() - np.sqrt((b[i]**2).mean(0)).mean())
            se = float(np.std(bs, ddof=1))
            out[f"{cond}|{net}|{kind}"] = dict(d=round(float(d), 4), se=round(se, 4))
    print(cond.ljust(14), "  ".join(f"{net}: e {out[f'{cond}|{net}|e']['d']:+.3f}±{out[f'{cond}|{net}|e']['se']:.3f} "
                                    f"i {out[f'{cond}|{net}|i']['d']:+.3f}±{out[f'{cond}|{net}|i']['se']:.3f}"
                                    for net in ("nf0", "nf01", "nf23")))
json.dump(out, open("results/rev_partial_mech_split.json", "w"), indent=1)
