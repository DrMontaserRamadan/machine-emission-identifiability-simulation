"""Figures from results/*.json: 600 dpi PNG + PDF, sans-serif, Okabe-Ito colour-blind-safe palette,
no titles inside plots (panel letters only; descriptors live in axis labels and legends).

Main figures: Fig_main1 (network + gain), Fig_main2 (excitation + duration), Fig_main3 (machines + tracer).
The single figures fig01..fig12 are kept as supplementary figures.
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
OI = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]
NETLAB = {"full": "FF + NF node at every machine", "ff_only": "single FF node"}
NODELAB = {"ff_only": "FF only", "ff_nf1": "FF + NF at M1", "ff_nf2_hi": "FF + NF at M1-M2",
           "ff_nf2_lo": "FF + NF at M3-M4", "full": "FF + NF at all", "nf_all": "NF at all, no FF",
           "nf2": "NF at M1-M2, no FF", "grid_ff1": "2x2 grid: 1 FF", "grid_ff4": "2x2 grid: 4 FF",
           "grid_ff1_nfall": "2x2 grid: 1 FF + NF at all"}
SPECLAB = {"co2_ndir_kknown": "CO2-like (NDIR), k known", "co2_ndir_kest": "CO2-like (NDIR), k estimated",
           "conservative_pmnoise_kknown": "k = 0, PM sensor, k known", "pm0.5_kknown": "PM, k = 0.5, known",
           "pm0.5_kest": "PM, k = 0.5, estimated", "pm0.1_kest": "PM, k = 0.1, estimated",
           "pm1.0_kest": "PM, k = 1.0, estimated", "pm0.5_kassumed0.25": "PM, k = 0.5, assumed 0.25"}
PROFLAB = {"full__realistic": "FF + NF at all, realistic schedule", "ff_only__realistic": "FF only, realistic schedule",
           "ff_only__sync_exc0": "FF only, synchronous, 0 events/week",
           "ff_only__sync_exc8": "FF only, synchronous, 8 events/week"}
FIMLAB = {"default_full": "FF + NF at all", "ff_only": "FF only, realistic", "ff_nf2_hi": "FF + NF at M1-M2",
          "ff_only_sync_exc8": "FF only, sync, 8 events/wk", "ff_only_sync_exc0": "FF only, sync, 0 events/wk"}
PARTEX = {"e": "$e_m$", "i": "$i_m$"}

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})


def load(name):
    fp = os.path.join(RES, name + ".json")
    if not os.path.exists(fp):
        return None
    with open(fp, encoding="utf-8") as fh:
        return json.load(fh)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=600, bbox_inches="tight")
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight")
    plt.close(fig)


def letter(ax, s):
    ax.text(-0.13, 1.04, f"({s})", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def S(cell, key):
    v = cell["summary"].get(key) if cell else None
    return np.nan if v is None else v


def ident_line(ax):
    ax.axhline(0.25, color="0.4", lw=0.7, ls=":")


def sweep_axes(ax, res, xs, cell_of, par, xlabel, logx=False, nets=("full", "ff_only")):
    for c, net in enumerate(nets):
        cells = [res["cells"].get(cell_of(net, x)) for x in xs]
        ax.plot(xs, [S(cl, f"max_median_rel_se_{par}") for cl in cells], "-o", color=OI[c], ms=3, lw=1.2)
        ax.plot(xs, [S(cl, f"max_rel_rmse_{par}") for cl in cells], "--s", color=OI[c], ms=3, lw=1.0, mfc="none")
    ax.set_yscale("log")
    if logx:
        ax.set_xscale("log")
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{x:g}" for x in xs])
        ax.minorticks_off()
    else:
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{x:g}" for x in xs])
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"worst-machine relative error, {PARTEX[par]}")
    ident_line(ax)


def sweep_legend(fig, nets=("full", "ff_only"), y=-0.02):
    h = []
    for c, net in enumerate(nets):
        h.append(Line2D([], [], color=OI[c], marker="o", ms=3, lw=1.2, label=f"{NETLAB[net]}: median relative SE"))
        h.append(Line2D([], [], color=OI[c], marker="s", ms=3, mfc="none", ls="--", lw=1.0,
                        label=f"{NETLAB[net]}: relative RMSE"))
    h.append(Line2D([], [], color="0.4", ls=":", lw=0.7, label="25 % criterion"))
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, y), ncol=3, frameon=False)


def sweep_figure(res, xs, cell_of, xlabel, name, logx=False):
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
    for ax, par, lt in zip(axes, ("e", "i"), "ab"):
        sweep_axes(ax, res, xs, cell_of, par, xlabel, logx)
        letter(ax, lt)
    fig.tight_layout(w_pad=2.0)
    sweep_legend(fig)
    save(fig, name)


# ---------------- individual (supplementary) figures ----------------
def fig_fim():
    r = load("fim")
    if not r:
        return
    keys = [k for k in ("default_full", "ff_only", "ff_only_sync_exc0") if k in r["cells"]]
    fig, axes = plt.subplots(1, len(keys), figsize=(2.5 * len(keys) + 0.8, 2.9))
    for ax, k, lt in zip(np.atleast_1d(axes), keys, "abc"):
        F = r["cells"][k]["fim"]
        im = ax.imshow(np.array(F["corr"]), vmin=-1, vmax=1, cmap="PuOr_r")
        lab = [("β" if n == "logbeta" else ("$k$" if n == "k" else f"${n[0]}_{n[1:]}$")) for n in F["names"]]
        ax.set_xticks(range(len(lab)))
        ax.set_xticklabels(lab, rotation=90)
        ax.set_yticks(range(len(lab)))
        ax.set_yticklabels(lab)
        ax.set_xlabel(f"{FIMLAB.get(k, k)}\ncondition number {F['cond']:,.0f}")
        letter(ax, lt)
    fig.colorbar(im, ax=axes, shrink=0.8, label="Cramer-Rao correlation (dimensionless)")
    save(fig, "fig01_fim_correlation")


def nodes_axes(ax, r):
    names = list(r["cells"].keys())
    x = np.arange(len(names))
    w = 0.2
    spec = [("max_median_rel_se_e", "median relative SE, $e_m$"), ("max_rel_rmse_e", "relative RMSE, $e_m$"),
            ("max_median_rel_se_i", "median relative SE, $i_m$"), ("max_rel_rmse_i", "relative RMSE, $i_m$")]
    for j, (key, lab) in enumerate(spec):
        ax.bar(x + (j - 1.5) * w, [S(r["cells"][n], key) for n in names], w, color=OI[j], label=lab)
    ax.set_yscale("log")
    ax.set_xticks(x)
    ax.set_xticklabels([NODELAB.get(n, n) for n in names], rotation=35, ha="right")
    ax.set_ylabel("worst-machine relative error")
    ax.set_xlabel("sensor network")
    ident_line(ax)
    ax.legend(frameon=False, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 1.0))


def fig_nodes():
    r = load("nodes")
    if not r:
        return
    fig, ax = plt.subplots(figsize=(6.8, 3.0))
    nodes_axes(ax, r)
    save(fig, "fig02_nodes")


EXC_XS = [0, 1, 2, 4, 8, 16]


def exc_axes(ax, r, par):
    xp = np.array(EXC_XS) + 0.5
    for c, net in enumerate(("full", "ff_only")):
        ax.plot(xp, [S(r["cells"][f"{net}__sync_exc{k}"], f"max_median_rel_se_{par}") for k in EXC_XS], "-o",
                color=OI[c], ms=3)
        ax.plot(xp, [S(r["cells"][f"{net}__sync_exc{k}"], f"max_rel_rmse_{par}") for k in EXC_XS], "--s",
                color=OI[c], ms=3, mfc="none")
        for m, (sch, k) in zip(("^", "v", "D"), [("realistic", 0), ("realistic", 4), ("staggered", 0)]):
            ax.plot([k + 0.5], [S(r["cells"][f"{net}__{sch}_exc{k}"], f"max_median_rel_se_{par}")], m,
                    color=OI[c], ms=5, mfc="white")
    ax.set_xscale("log")
    ax.set_xticks(xp)
    ax.set_xticklabels([str(k) for k in EXC_XS])
    ax.minorticks_off()
    ax.set_yscale("log")
    ax.set_xlabel("planned off events per machine per week")
    ax.set_ylabel(f"worst-machine relative error, {PARTEX[par]}")
    ident_line(ax)


def exc_legend(fig, y=-0.02, composite=False):
    h = []
    tag = "" if composite else " (synchronous)"
    for c, net in enumerate(("full", "ff_only")):
        h.append(Line2D([], [], color=OI[c], marker="o", ms=3, label=f"{NETLAB[net]}: median rel. SE{tag}"))
        h.append(Line2D([], [], color=OI[c], marker="s", ms=3, mfc="none", ls="--",
                        label=f"{NETLAB[net]}: relative RMSE{tag}"))
    for m, lab in zip(("^", "v", "D"), ("realistic, 0 events", "realistic, 4 events/wk", "staggered, 0 events")):
        h.append(Line2D([], [], color="0.3", marker=m, ls="none", mfc="white", ms=5,
                        label=f"median rel. SE, {lab}" + (" (a, b only)" if composite else "")))
    h.append(Line2D([], [], color="0.4", ls=":", lw=0.7, label="25 % criterion"))
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, y), ncol=2, frameon=False)


def fig_excitation():
    r = load("excitation")
    if not r:
        return
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 2.6))
    for ax, par, lt in zip(axes, ("e", "i"), "ab"):
        exc_axes(ax, r, par)
        letter(ax, lt)
    fig.tight_layout(w_pad=2.0)
    exc_legend(fig)
    save(fig, "fig03_excitation")


SWEEPS = dict(
    duration=([1, 2, 4, 8, 12], lambda n, x: f"{n}__w{x}", "campaign duration (weeks)", True),
    tracer=([0.0, 0.1, 0.2, 0.3, 0.4], lambda n, x: f"{n}__tr{x:g}", "tracer error (relative SD)", False),
    machines=([2, 3, 4, 6, 8], lambda n, x: f"{n}__M{x}", "number of machines", False),
    beta=([0.5, 1.5, 3.5, 8.0, 19.0], lambda n, x: f"{n}__beta{x:g}", "β (m$^3$ min$^{-1}$)", True),
    noise=([0.03, 0.07, 0.10, 0.15, 0.25], lambda n, x: f"{n}__cv{x:g}", "noise CV (dimensionless)", False),
    gain=([0.0, 0.05, 0.15, 0.25], lambda n, x: f"{n}__gain{x:g}", "unit gain error SD (dimensionless)", False),
    logging=([1, 5], lambda n, x: f"{n}__log{x}", "logging interval (min)", False),
)
SOURCE = dict(duration="duration", tracer="tracer", machines="machines", beta="beta", noise="sensor", gain="sensor",
              logging="logging")
SINGLE = dict(duration="fig04_duration", tracer="fig05_tracer", machines="fig06_machines", noise="fig07a_noise_cv",
              gain="fig07b_gain", beta="fig08_beta", logging="fig09_logging")


def fig_simple():
    for key, (xs, cell_of, xl, logx) in SWEEPS.items():
        r = load(SOURCE[key])
        if r:
            sweep_figure(r, xs, cell_of, xl, SINGLE[key], logx)


def fig_species():
    r = load("species")
    if not r:
        return
    fig, axes = plt.subplots(1, 2, figsize=(6.8, 3.2), sharey=True, gridspec_kw=dict(wspace=0.08))
    spec = [("max_median_rel_se_e", "median relative SE, $e_m$"), ("max_rel_rmse_e", "relative RMSE, $e_m$"),
            ("max_median_rel_se_i", "median relative SE, $i_m$"), ("max_rel_rmse_i", "relative RMSE, $i_m$")]
    keys = list(SPECLAB.keys())
    y = np.arange(len(keys))[::-1]
    for ax, net, lt in zip(axes, ("full", "ff_only"), "ab"):
        for j, (key, lab) in enumerate(spec):
            vals = [S(r["cells"].get(f"{net}__{k}"), key) for k in keys]
            ax.barh(y + (1.5 - j) * 0.2, vals, 0.2, color=OI[j], label=lab)
        ax.set_xscale("log")
        ax.axvline(0.25, color="0.4", lw=0.7, ls=":")
        ax.set_xlabel("worst-machine relative error" + chr(10) + NETLAB[net])
        letter(ax, lt)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels([SPECLAB[k] for k in keys])
    h, l = axes[0].get_legend_handles_labels()
    h.append(Line2D([], [], color="0.4", ls=":", lw=0.7))
    l.append("25 % criterion")
    fig.legend(h, l, loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=3, frameon=False)
    save(fig, "fig10_species")


def fig_discrimination():
    r = load("discrimination")
    if not r:
        return
    truths = ["power", "state", "count", "mixed"]
    tl = {"power": "power-driven", "state": "state-driven", "count": "count-driven", "mixed": "power + state"}
    crits = [("sel_bic", "BIC"), ("sel_aic", "AIC"), ("sel_holdout", "held-out")]
    fig, axes = plt.subplots(1, 2, figsize=(6.2, 2.5), sharey=True, gridspec_kw=dict(wspace=0.08))
    for ax, net, lt in zip(axes, ("full", "ff_only"), "ab"):
        A = np.array([[r["cells"][f"{net}__truth_{t}"][c + "_accuracy"] for c, _ in crits] for t in truths])
        im = ax.imshow(A, vmin=0, vmax=1, cmap="cividis", aspect="auto")
        for i in range(A.shape[0]):
            for j in range(A.shape[1]):
                ax.text(j, i, f"{A[i, j]:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if A[i, j] < 0.6 else "black")
        ax.set_xticks(range(len(crits)))
        ax.set_xticklabels([c for _, c in crits])
        ax.set_xlabel(f"selection criterion\n{NETLAB[net]}")
        ax.set_yticks(range(len(truths)))
        ax.set_yticklabels([f"truth: {tl[t]}" for t in truths])
        letter(ax, lt)
    fig.colorbar(im, ax=axes, shrink=0.85, label="selection accuracy (fraction)")
    save(fig, "fig11_discrimination")


def fig_profiles():
    r = load("profiles")
    if not r:
        return
    cells = list(r["cells"].keys())
    fig, axes = plt.subplots(1, 3, figsize=(6.8, 2.5))
    for c, cn in enumerate(cells):
        p = r["cells"][cn]["profile"]
        fit = r["cells"][cn]["fit"]
        for ax, par in zip(axes[:2], ("e1", "i1")):
            tv = fit["true"][fit["names"].index(par)]
            ax.plot(np.array(p[f"{par}_values"]) / tv, p[f"{par}_profile_deviance"], color=OI[c], lw=1.1)
        axes[2].plot(p["beta_grid"], p["beta_profile_deviance"], color=OI[c], lw=1.1)
    for ax, lab, lt in zip(axes, ("$e_1$ / true $e_1$", "$i_1$ / true $i_1$", "β (m$^3$ min$^{-1}$)"), "abc"):
        ax.axhline(3.841, color="0.4", lw=0.7, ls=":")
        ax.set_xlabel(lab)
        ax.set_ylim(0, 30)
        letter(ax, lt)
    axes[2].set_xscale("log")
    axes[0].set_ylabel("profile deviance (dimensionless)")
    fig.tight_layout()
    h = [Line2D([], [], color=OI[c], lw=1.1, label=PROFLAB.get(cn, cn)) for c, cn in enumerate(cells)]
    h.append(Line2D([], [], color="0.4", ls=":", lw=0.7, label="chi-squared(1) 95 % threshold (3.84)"))
    fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.02), ncol=2, frameon=False)
    save(fig, "fig12_profiles")


# ---------------- composite main figures ----------------
def fig_main1():
    rn, rs = load("nodes"), load("sensor")
    if not (rn and rs):
        return
    fig = plt.figure(figsize=(6.8, 5.8))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.95, wspace=0.35)
    ax = fig.add_subplot(gs[0, :])
    nodes_axes(ax, rn)
    letter(ax, "a")
    xs, cell_of, xl, logx = SWEEPS["gain"]
    for j, (par, lt) in enumerate(zip(("e", "i"), "bc")):
        a2 = fig.add_subplot(gs[1, j])
        sweep_axes(a2, rs, xs, cell_of, par, xl, logx)
        letter(a2, lt)
    sweep_legend(fig, y=0.03)
    save(fig, "Fig_main1_network_gain")


def two_sweeps(name, first, second):
    fig, axes = plt.subplots(2, 2, figsize=(6.8, 5.2))
    for row, spec in enumerate((first, second)):
        for col, par in enumerate(("e", "i")):
            ax = axes[row, col]
            if spec == "excitation":
                exc_axes(ax, load("excitation"), par)
            else:
                xs, cell_of, xl, logx = SWEEPS[spec]
                sweep_axes(ax, load(SOURCE[spec]), xs, cell_of, par, xl, logx)
            letter(ax, "abcd"[2 * row + col])
    fig.tight_layout(h_pad=1.5, w_pad=2.0)
    if first == "excitation":
        exc_legend(fig, composite=True)
    else:
        sweep_legend(fig)
    save(fig, name)


def fig_main2():
    if load("excitation") and load("duration"):
        two_sweeps("Fig_main2_excitation_duration", "excitation", "duration")


def fig_main3():
    if load("machines") and load("tracer"):
        two_sweeps("Fig_main3_machines_tracer", "machines", "tracer")


def main():
    for f in (fig_fim, fig_nodes, fig_excitation, fig_simple, fig_species, fig_discrimination, fig_profiles,
              fig_main1, fig_main2, fig_main3):
        try:
            f()
        except Exception as exc:  # report and continue; missing experiments are skipped
            print(f"figure {f.__name__} failed: {exc!r}")


if __name__ == "__main__":
    main()
