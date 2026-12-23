"""Uniform summary of every revision experiment (and selected v2 experiments) from per-replicate estimates.

For each cell: n, converged, beta at upper bound; per-machine relRMSE / median relSE / coverage for e and i;
worst-machine and mean-over-machines values with bootstrap MC SEs (2000 resamples of replicates).
For each experiment: paired contrasts of every cell against the experiment's reference cell (same replicate
indices = same seeds), for the mean-over-machines relRMSE of e and of i, and for the worst-machine values.
Writes results/rev_tables.json and prints a compact table.
Usage: python analysis/rev_tables.py [experiment ...]"""
import json
import sys

import numpy as np

B = 2000
RNG = np.random.default_rng(20261121)
REF = dict(rev_partial_mech="nfnone__default", rev_vnf=None, rev_scale=None, rev_combo="ff_only__w4_default",
           rev_ffsens="ff_only__default", rev_logger=None, rev_relgain=None, rev_gainsens=None,
           rev_partial="ffnf_none__gain0.15")


def per_rep(cell):
    raw = cell["raw"]
    names = raw["names"]
    E, S = np.array(raw["est"], float), np.array(raw["se"], float)
    T = np.array(raw["true"], float)
    T = np.broadcast_to(T, E.shape) if T.ndim == 1 else T
    out = {}
    for kind in "ei":
        idx = [j for j, n in enumerate(names) if n[0] == kind and n[1:].isdigit()]
        if not idx:
            continue
        rel = (E[:, idx] - T[:, idx]) / T[:, idx]
        rse = S[:, idx] / np.abs(T[:, idx])
        cov = np.abs(E[:, idx] - T[:, idx]) <= 1.96 * S[:, idx]
        out[kind] = dict(rel=rel, rse=rse, cov=cov)
    return out


def stats(rel, rse, cov, idx=None):
    if idx is None:
        idx = np.arange(rel.shape[0])
    r, s, c = rel[idx], rse[idx], cov[idx]
    rm = np.sqrt((r ** 2).mean(0))
    return dict(rmse=rm, worst_rmse=rm.max(), mean_rmse=rm.mean(), worst_relse=np.median(s, 0).max(),
                mean_relse=np.median(s, 0).mean(), cov=c.mean(0), mean_cov=c.mean(), bias=r.mean(0))


def boot(rel, rse, cov):
    n = rel.shape[0]
    bs = [stats(rel, rse, cov, RNG.integers(0, n, n)) for _ in range(B)]
    return {k: float(np.std([b[k] for b in bs], ddof=1)) for k in ("worst_rmse", "mean_rmse", "worst_relse", "mean_cov")}


def summarise(cells, ref_name):
    res = {}
    pr = {cn: per_rep(c) for cn, c in cells.items()}
    for cn, c in cells.items():
        s = c.get("summary", {})
        row = dict(n=c.get("n_rep"), conv=s.get("n_converged"), beta_upper=s.get("frac_beta_at_upper_bound"))
        for kind, d in pr[cn].items():
            st = stats(d["rel"], d["rse"], d["cov"])
            mc = boot(d["rel"], d["rse"], d["cov"])
            row[kind] = dict(rmse=st["rmse"].round(3).tolist(), bias=st["bias"].round(3).tolist(),
                             cov=st["cov"].round(3).tolist(), worst_rmse=round(float(st["worst_rmse"]), 4),
                             worst_rmse_mcse=round(mc["worst_rmse"], 4), mean_rmse=round(float(st["mean_rmse"]), 4),
                             mean_rmse_mcse=round(mc["mean_rmse"], 4), worst_relse=round(float(st["worst_relse"]), 4),
                             worst_relse_mcse=round(mc["worst_relse"], 4), mean_relse=round(float(st["mean_relse"]), 4),
                             mean_cov=round(float(st["mean_cov"]), 3), mean_cov_mcse=round(mc["mean_cov"], 3))
        res[cn] = row
    if ref_name and ref_name in pr:
        ref = pr[ref_name]
        for cn in cells:
            if cn == ref_name:
                continue
            for kind in pr[cn]:
                if kind not in ref or pr[cn][kind]["rel"].shape != ref[kind]["rel"].shape:
                    continue
                a, b = pr[cn][kind], ref[kind]
                n = a["rel"].shape[0]
                d_mean, d_worst = [], []
                for _ in range(B):
                    i = RNG.integers(0, n, n)
                    sa, sb = stats(a["rel"], a["rse"], a["cov"], i), stats(b["rel"], b["rse"], b["cov"], i)
                    d_mean.append(sa["mean_rmse"] - sb["mean_rmse"])
                    d_worst.append(sa["worst_rmse"] - sb["worst_rmse"])
                sa, sb = stats(a["rel"], a["rse"], a["cov"]), stats(b["rel"], b["rse"], b["cov"])
                res[cn][kind]["vs_ref"] = dict(
                    ref=ref_name, d_mean_rmse=round(float(sa["mean_rmse"] - sb["mean_rmse"]), 4),
                    d_mean_rmse_se=round(float(np.std(d_mean, ddof=1)), 4),
                    d_worst_rmse=round(float(sa["worst_rmse"] - sb["worst_rmse"]), 4),
                    d_worst_rmse_se=round(float(np.std(d_worst, ddof=1)), 4))
    return res


def main(names):
    try:
        allres = json.load(open("results/rev_tables.json", encoding="utf-8"))
    except FileNotFoundError:
        allres = {}
    for e in names:
        cells = json.load(open(f"results/{e}.json", encoding="utf-8"))["cells"]
        cells = {k: v for k, v in cells.items() if isinstance(v, dict) and "raw" in v}
        if not cells:
            continue
        allres[e] = summarise(cells, REF.get(e))
        print(f"\n=== {e}")
        print(f"{'cell':38s} {'conv':>7s} {'bUp':>5s} | {'e worst':>13s} {'e mean':>13s} {'e relSE':>7s} {'e cov':>5s} | "
              f"{'i worst':>13s} {'i mean':>13s} | {'d e mean (ref)':>16s} {'d i mean':>16s}")
        for cn, r in allres[e].items():
            e_, i_ = r.get("e", {}), r.get("i", {})
            ve, vi = e_.get("vs_ref"), i_.get("vs_ref")
            bu = r["beta_upper"]
            print(f"{cn:38s} {str(r['conv']):>3s}/{str(r['n']):<3s} {('%.2f' % bu) if bu is not None else '  -':>5s} | "
                  f"{e_.get('worst_rmse', 0):.3f}±{e_.get('worst_rmse_mcse', 0):.3f} {e_.get('mean_rmse', 0):.3f}±{e_.get('mean_rmse_mcse', 0):.3f} "
                  f"{e_.get('worst_relse', 0):7.4f} {e_.get('mean_cov', 0):5.2f} | "
                  f"{i_.get('worst_rmse', 0):.3f}±{i_.get('worst_rmse_mcse', 0):.3f} {i_.get('mean_rmse', 0):.3f}±{i_.get('mean_rmse_mcse', 0):.3f} | "
                  + (f"{ve['d_mean_rmse']:+.3f}±{ve['d_mean_rmse_se']:.3f}" if ve else " " * 12) + "  "
                  + (f"{vi['d_mean_rmse']:+.3f}±{vi['d_mean_rmse_se']:.3f}" if vi else ""))
    json.dump(allres, open("results/rev_tables.json", "w", encoding="utf-8"), indent=1)


if __name__ == "__main__":
    main(sys.argv[1:] or ["rev_partial_mech", "rev_vnf", "rev_scale", "rev_combo", "rev_ffsens", "rev_logger"])
