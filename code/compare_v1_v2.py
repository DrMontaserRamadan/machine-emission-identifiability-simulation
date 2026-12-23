"""Compare v1 (results_v1/) with v2 (results/) headline numbers, with Monte Carlo error.

Replicate r uses the same seed (hence the same synthetic dataset) in v1 and v2, so differences come
from the estimator revision. For metrics computed from per-replicate estimates, the standard error of
each version is a bootstrap over replicates, and the SE of the v2 - v1 difference is a PAIRED bootstrap
(the same replicate indices are resampled in both versions). |z| > 3 is flagged as larger than Monte
Carlo error. Discrimination accuracies use binomial SEs (per-replicate choices are not paired in the
v1 files). Writes results/v1_vs_v2.json.
"""
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
V1, V2 = os.path.join(ROOT, "results_v1"), os.path.join(ROOT, "results")
B = 400
SEED = 20261121


def load(d, name):
    fp = os.path.join(d, name + ".json")
    return json.load(open(fp, encoding="utf-8")) if os.path.exists(fp) else None


def _idx(names, par):
    return [j for j, n in enumerate(names) if n[0] == par and n[1:].isdigit()]


def metric(raw, kind, par, rows=None):
    E, S, T = np.array(raw["est"], float), np.array(raw["se"], float), np.array(raw["true"], float)
    if rows is not None:
        E, S = E[rows], S[rows]
    j = _idx(raw["names"], par)
    t = np.abs(T[j])
    if kind == "max_median_rel_se":
        return float(np.max(np.median(S[:, j] / t, axis=0)))
    if kind == "max_rel_rmse":
        return float(np.max(np.sqrt(np.mean((E[:, j] - T[j]) ** 2, axis=0)) / t))
    if kind == "mean_coverage":
        return float(np.mean(np.abs(E[:, j] - T[j]) <= 1.96 * S[:, j]))
    raise KeyError(kind)


def compare_cell(c1, c2, kind, par, rng):
    r1, r2 = c1["raw"], c2["raw"]
    n = min(len(r1["est"]), len(r2["est"]))
    v1, v2 = metric(r1, kind, par), metric(r2, kind, par)
    b1, b2, bd = [], [], []
    for _ in range(B):
        rows = rng.integers(0, n, n)
        a, b = metric(r1, kind, par, rows), metric(r2, kind, par, rows)
        b1.append(a)
        b2.append(b)
        bd.append(b - a)
    se_d = float(np.std(bd, ddof=1))
    z = (v2 - v1) / se_d if se_d > 0 else (0.0 if v2 == v1 else float("inf"))
    return dict(v1=v1, v2=v2, se_v1=float(np.std(b1, ddof=1)), se_v2=float(np.std(b2, ddof=1)),
                diff=v2 - v1, se_diff_paired=se_d, z=z, beyond_mc_error=bool(abs(z) > 3))


HEADLINE = [
    ("nodes", "full", "max_rel_rmse", "e"), ("nodes", "full", "mean_coverage", "e"),
    ("nodes", "full", "max_median_rel_se", "e"),
    ("sensor", "full__gain0", "max_rel_rmse", "e"), ("sensor", "full__gain0.15", "max_rel_rmse", "e"),
    ("sensor", "full__gain0.25", "max_rel_rmse", "e"), ("sensor", "full__gain0", "mean_coverage", "e"),
    ("sensor", "full__gain0.15", "mean_coverage", "e"),
    ("nodes", "ff_only", "max_median_rel_se", "e"), ("nodes", "ff_only", "max_median_rel_se", "i"),
    ("excitation", "ff_only__sync_exc0", "max_median_rel_se", "i"),
    ("excitation", "ff_only__sync_exc16", "max_median_rel_se", "i"),
    ("excitation", "ff_only__sync_exc0", "max_median_rel_se", "e"),
    ("excitation", "ff_only__sync_exc16", "max_median_rel_se", "e"),
    ("beta", "full__betacv0.3_common", "max_rel_rmse", "e"),
    ("beta", "full__betacv0.3_permachine", "max_rel_rmse", "e"),
]
MC_EXPS = ["nodes", "excitation", "duration", "tracer", "machines", "logging", "sensor", "beta", "species"]


def main():
    rng = np.random.default_rng(SEED)
    out = dict(description=__doc__, bootstrap_B=B, seed=SEED, headline=[], screen={})
    for exp, cell, kind, par in HEADLINE:
        a, b = load(V1, exp), load(V2, exp)
        if not (a and b and cell in a["cells"] and cell in b["cells"]):
            continue
        d = compare_cell(a["cells"][cell], b["cells"][cell], kind, par, rng)
        d.update(experiment=exp, cell=cell, metric=f"{kind}_{par}")
        out["headline"].append(d)
    a, b = load(V1, "discrimination"), load(V2, "discrimination")
    if a and b:
        for cell in ("full__truth_state", "full__truth_power", "ff_only__truth_state"):
            p1, p2 = a["cells"][cell]["sel_bic_accuracy"], b["cells"][cell]["sel_bic_accuracy"]
            n = b["cells"][cell]["n_reps"]
            se = np.sqrt(max(p1 * (1 - p1), 1e-9) / n + max(p2 * (1 - p2), 1e-9) / n)
            out["headline"].append(dict(experiment="discrimination", cell=cell, metric="BIC selection accuracy",
                                        v1=p1, v2=p2, diff=p2 - p1, se_diff_binomial=float(se),
                                        z=float((p2 - p1) / se), beyond_mc_error=bool(abs((p2 - p1) / se) > 3)))
    # screen every Monte Carlo cell present in both versions
    flagged, total = [], 0
    for exp in MC_EXPS:
        a, b = load(V1, exp), load(V2, exp)
        if not (a and b):
            continue
        for cell in b["cells"]:
            if cell not in a["cells"]:
                continue
            for kind, par in (("max_median_rel_se", "e"), ("max_median_rel_se", "i"), ("max_rel_rmse", "e"),
                              ("max_rel_rmse", "i")):
                if not _idx(b["cells"][cell]["raw"]["names"], par):
                    continue
                d = compare_cell(a["cells"][cell], b["cells"][cell], kind, par, rng)
                total += 1
                if d["beyond_mc_error"]:
                    flagged.append(dict(experiment=exp, cell=cell, metric=f"{kind}_{par}", **d))
    out["screen"] = dict(n_comparisons=total, n_beyond_mc_error=len(flagged), flagged=flagged)
    with open(os.path.join(V2, "v1_vs_v2.json"), "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    return out


if __name__ == "__main__":
    o = main()
    for h in o["headline"]:
        print(h["experiment"], h["cell"], h["metric"], round(h["v1"], 4), round(h["v2"], 4), "z", round(h["z"], 2))
    print("screen", o["screen"]["n_comparisons"], "flagged", o["screen"]["n_beyond_mc_error"])
