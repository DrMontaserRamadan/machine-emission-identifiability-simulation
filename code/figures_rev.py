"""Revision main figures (Fig1_gain, Fig2_partial, Fig3_fragility) from result JSON files only.

Reads results/rev_relgain.json, rev_relgain3.json, rev_gainsens_analysis.json, rev_gainsens.json (n_rep only),
rev_partial_analysis.json, rev_partial_mech_split.json, rev_tables.json. Never re-simulates.
Writes figures/rev/Fig{1,2,3}_*.{pdf,png} (PNG 600 dpi). House style as code/figures.py:
Arial 8 pt, Okabe-Ito colours, panel letters, no in-plot titles. Every series is also separated by
marker and/or line style (grayscale-legible).

Fig 1 panel (b) (coverage) and the beta-15 series of Fig 3 read results/rev_relgain3.json (relative-calibration
SEs include the gain-ratio uncertainty; rev_relgain2 coverage is never used).
Error bars:
  Fig 1a, 1c: bootstrap SE over replicates (2000 resamples, recomputed here from the per-replicate
    estimates, seed 20261120).
  Fig 1b (relative calibration, log-scale anchor-informed interval, rev_relgain3) and (delta method,
    rev_gainsens): binomial SE sqrt(p(1-p)/n_rep) with the replicate as the unit (n_rep = 50).
  Fig 2a, 2b: paired bootstrap SE as stored in rev_partial_analysis.json / rev_partial_mech_split.json.
  Fig 3: bootstrap MC SE as stored in rev_tables.json; beta-15 series (rev_relgain3, unit-gain estimator)
    bootstrap MC SE recomputed here (2000 resamples).
Usage: python code/figures_rev.py
"""
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures", "rev")
OI = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#F0E442", "#000000"]
C_STD, C_REL = OI[1], OI[0]          # unit-gain (standard) estimator, relative-calibration estimator
C_MON, C_UNMON = OI[0], OI[1]        # monitored / unmonitored machines
C_FULL, C_NF12, C_FF = OI[0], OI[2], OI[1]   # networks in Fig 3
C_B15 = OI[3]                        # FF + NF at all, beta 15 (rev_relgain3) in Fig 3
GREY = "0.45"
MM = 1 / 25.4
W2 = 174 * MM                        # double-column width (in)
B = 2000
RNG = np.random.default_rng(20261120)

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "font.family": "sans-serif",
                     "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                     "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42,
                     "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "errorbar.capsize": 0, "legend.handlelength": 2.2})
EB = dict(elinewidth=0.7, capsize=1.5, capthick=0.7)


def load(name):
    with open(os.path.join(RES, name + ".json"), encoding="utf-8") as fh:
        return json.load(fh)


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=600, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(os.path.join(FIG, name + ".pdf"), bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


def letter(ax, s, x=-0.13):
    ax.text(x, 1.03, f"({s})", transform=ax.transAxes, fontsize=9, fontweight="bold", va="bottom")


def boot_se(fn, n):
    vals = [fn(RNG.integers(0, n, n)) for _ in range(B)]
    return np.std(np.array(vals, float), axis=0, ddof=1)


# =====================================================================================================
# Figure 1: unit gain error and blind relative calibration (rev_relgain, rev_gainsens)
# =====================================================================================================
def relerr_e(cell, which):
    raw = cell["raw"] if which == "std" else cell["raw_rel"]
    names = raw["names"]
    E, T = np.array(raw["est"], float), np.array(raw["true"], float)
    idx = [names.index(f"e{m + 1}") for m in range(4)]
    return (E[:, idx] - T[idx]) / T[idx]


def components(err, ii=None):
    """Worst-machine total relRMSE and its two components, as in analysis/rev_relgain_analysis.py:
    common = replicate mean over machines, machine-specific = deviation from it. Both components are
    evaluated at the machine with the largest total relRMSE."""
    r = err if ii is None else err[ii]
    com = r.mean(1, keepdims=True)
    tot = np.sqrt((r ** 2).mean(0))
    w = int(np.argmax(tot))
    return np.array([tot[w], np.sqrt((com[:, 0] ** 2).mean()), np.sqrt(((r - com) ** 2).mean(0))[w]])


def share_relrmse(cell, key, ii=None):
    pr = cell["per_rep"] if ii is None else [cell["per_rep"][j] for j in ii]
    T = np.array([r["share_true"] for r in pr])
    S = np.array([r[key] for r in pr])
    return np.sqrt(((S - T) ** 2).mean(0)) / T.mean(0)


def anchor_cov(cell, sg, ii=None):
    """Coverage of e_m under relative calibration with anchor gain SD sg propagated (elasticity 1),
    exactly as experiments.summarize_relgain: Sa = sqrt(SE^2 + (sg*est)^2)."""
    raw = cell["raw_rel"]
    names = raw["names"]
    idx = [names.index(f"e{m + 1}") for m in range(4)]
    E, S, T = (np.array(raw[k], float)[:, idx] if k != "true" else np.array(raw[k], float)[idx]
               for k in ("est", "se", "true"))
    if ii is not None:
        E, S = E[ii], S[ii]
    Sa = np.sqrt(S ** 2 + (sg * E) ** 2)
    return float((np.abs(E - T) <= 1.96 * Sa).mean())


def anchor_cov_log(cell, sg):
    """Coverage of e_m under relative calibration with a log-scale anchor-informed interval, exactly as
    experiments.summarize_relgain: SE(log e) = sqrt((SE/est)^2 + sg^2); non-positive estimates do not cover."""
    raw = cell["raw_rel"]
    names = raw["names"]
    idx = [names.index(f"e{m + 1}") for m in range(4)]
    E, S = np.array(raw["est"], float)[:, idx], np.array(raw["se"], float)[:, idx]
    T = np.array(raw["true"], float)[idx]
    pos = (E > 0) & (T > 0)
    Ep = np.where(pos, E, 1.0)
    sl = np.sqrt((S / Ep) ** 2 + sg ** 2)
    return float((pos & (np.abs(np.log(Ep) - np.log(np.where(T > 0, T, 1.0))) <= 1.96 * sl)).mean())


def mean_relrmse_e(cell):
    """Mean over machines of the relRMSE of e_m (unit-gain estimator, raw est/true) and its bootstrap MC SE."""
    err = relerr_e(cell, "std")
    f = lambda r: float(np.sqrt((r ** 2).mean(0)).mean())
    return f(err), float(boot_se(lambda ii: f(err[ii]), len(err)))


def fig1():
    RG = load("rev_relgain")["cells"]
    GS = load("rev_gainsens_analysis")
    n_gs = load("rev_gainsens")["n_rep_per_cell"]

    fig = plt.figure(figsize=(W2, 5.5))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.0], height_ratios=[1.0, 1.0], hspace=0.85, wspace=0.34)
    axa, axc, axb = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])

    # ---- (a) worst-machine relRMSE of e_m and its components
    gains = (0.05, 0.15, 0.25)
    comp_style = [dict(hatch=None, alpha=1.0), dict(hatch="////", alpha=0.45), dict(hatch="....", alpha=0.0)]
    bw = 0.12
    for g_i, g in enumerate(gains):
        cell = RG[f"full__gain{g}"]
        for e_i, (which, col) in enumerate((("std", C_STD), ("rel", C_REL))):
            err = relerr_e(cell, which)
            val = components(err)
            se = boot_se(lambda ii: components(err, ii), len(err))
            for c_i in range(3):
                x = g_i + (e_i - 0.5) * 0.44 + (c_i - 1) * bw
                st = comp_style[c_i]
                axa.bar(x, val[c_i], bw * 0.88, color=col if c_i == 0 else "white", edgecolor=col, lw=0.7,
                        hatch=st["hatch"], zorder=2)
                if c_i == 1:   # light tint under the hatch
                    axa.bar(x, val[c_i], bw * 0.88, color=col, alpha=0.25, lw=0, zorder=1)
                axa.errorbar(x, val[c_i], yerr=se[c_i], fmt="none", ecolor="0.15", zorder=3, **EB)
    axa.set_xticks(range(3))
    axa.set_xticklabels([f"{g:g}" for g in gains])
    axa.set_xlabel("unit gain SD (FF + NF at every machine)")
    axa.set_ylabel("relRMSE of $e_m$")
    axa.set_ylim(0, 0.43)
    h = [Patch(facecolor=C_STD, edgecolor=C_STD, label="unit-gain estimator"),
         Patch(facecolor=C_REL, edgecolor=C_REL, label="relative calibration"),
         Patch(facecolor="0.4", edgecolor="0.2", label="total (worst machine)"),
         Patch(facecolor="0.85", edgecolor="0.2", hatch="////", label="common component"),
         Patch(facecolor="white", edgecolor="0.2", hatch="....", label="machine-specific component")]
    axa.legend(handles=h, loc="upper left", frameon=False, fontsize=6.3, handlelength=1.6, ncol=2,
               borderaxespad=0.1, columnspacing=1.0)
    letter(axa, "a", -0.16)

    # ---- (b) coverage vs assumed residual gain SD (axis object axc; panel letter b)
    sgs = np.round(np.arange(0, 0.301, 0.05), 2)
    RG3 = load("rev_relgain3")["cells"]
    rel_nets = (("full__ref", "-", "o", "full"), ("ffnf_01__ref", "--", "s", "FF + NF at M1-M2"),
                ("nfonly_0123__ref", "-.", "D", "NF at all, no FF"))
    rel_series = []
    for k, ls, mk, lab in rel_nets:
        cell = RG3[k]
        stored = {float(q): v for q, v in cell["anchor_informed_coverage_rel_log"].items()}
        y = []
        for sg in sgs:
            c = anchor_cov_log(cell, sg)
            if sg in stored:   # consistency check against the stored per-machine values
                ref = np.mean([v for n, v in stored[sg].items() if n[0] == "e"])
                assert abs(c - ref) < 1e-9, (k, sg, c, ref)
            y.append(c)
        y = np.array(y)
        rel_series.append((y, np.sqrt(y * (1 - y) / cell["n_rep"]), ls, mk, lab))
    axc.axhline(0.95, color=GREY, lw=0.7, ls=(0, (4, 2)), zorder=0)
    axc.axvline(0.15, color=GREY, lw=0.7, ls=":", zorder=0)
    for y, se, ls, mk, lab in rel_series:
        axc.errorbar(sgs - 0.004, y, yerr=se, color=C_REL, ls=ls, marker=mk, ms=3.3 if mk == "D" else 3.5, lw=1.1,
                     mfc="white" if mk != "o" else C_REL, **EB,
                     label=f"relative calibration, log-scale interval ({lab})")
    nets = (("full__gain0.15", "-", "o", "full"), ("ffnf_01__gain0.15", "--", "s", "FF + NF at M1-M2"),
            ("ff_only__gain0.15", ":", "^", "FF only"))
    for k, ls, mk, lab in nets:
        d = GS[k]
        y = np.array([d["unaugmented_e"]] + [d[f"aug{sg:g}_e"] for sg in sgs[1:]])
        se = np.sqrt(y * (1 - y) / n_gs)
        axc.errorbar(sgs + 0.004, y, yerr=se, color=C_STD, ls=ls, marker=mk, ms=3.5, lw=1.1,
                     mfc="white" if mk != "o" else C_STD, **EB, label=f"delta method ({lab})")
    axc.set_xlabel("assumed residual gain SD propagated into SE")
    axc.set_ylabel("coverage of 95 % CI for $e_m$")
    axc.set_ylim(0, 1.04)
    axc.set_xlim(-0.012, 0.312)
    axc.set_xticks(sgs)
    axc.text(0.147, 0.5, "true SD", color=GREY, fontsize=6.3, ha="right", va="bottom")
    # compact legend: colour = estimator/interval, line style and marker = network
    hb = [Line2D([], [], color=C_REL, lw=1.4, label="relative calibration, log-scale interval"),
          Line2D([], [], color=C_STD, lw=1.4, label="unit gain, delta method"),
          Line2D([], [], color="0.3", ls=":", marker="^", mfc="white", ms=3.2, lw=1.0, label="FF only (delta only)"),
          Line2D([], [], color="0.3", ls="-", marker="o", ms=3.2, lw=1.0, label="FF + NF at every machine"),
          Line2D([], [], color="0.3", ls="--", marker="s", mfc="white", ms=3.2, lw=1.0, label="FF + NF at M1-M2"),
          Line2D([], [], color="0.3", ls="-.", marker="D", mfc="white", ms=3.0, lw=1.0,
                 label="NF at every machine, no FF (relative only)")]
    lg = axc.legend(handles=hb, loc="upper right", bbox_to_anchor=(1.02, -0.29), frameon=False, fontsize=6.0,
                    handlelength=2.6, borderaxespad=0.1, labelspacing=0.3, ncol=2, columnspacing=1.2)
    lg.set_zorder(5)
    letter(axc, "b", -0.2)

    # ---- (b) emission-share relRMSE per machine
    blocks = (("full__gain0.15", "FF + NF at every machine"), ("nfonly_0123__gain0.15", "NF at every machine, no FF"),
              ("ffnf_01__gain0.15", "FF + NF at M1-M2"),
              ("full__gain0.15_aerosol0.2", "FF + NF at every machine,\naerosol-response SD 0.2"))
    for b_i, (k, lab) in enumerate(blocks):
        cell = RG[k]
        n = len(cell["per_rep"])
        x0 = b_i * 5
        if k.startswith("ffnf_01"):
            axb.axvspan(x0 + 2 - 0.4, x0 + 3 + 0.4, color="0.92", lw=0, zorder=0)
            axb.text(x0 + 2.5, 0.315, "unmonitored", ha="center", va="top", fontsize=6.5, color="0.3")
        for e_i, (key, col, mk, mfc, lbl) in enumerate(
                (("share_std", C_STD, "o", C_STD, "unit-gain estimator"),
                 ("share_rel", C_REL, "s", "white", "relative calibration"))):
            v = share_relrmse(cell, key)
            stored = cell["share_std_rel_rmse" if key == "share_std" else "share_rel_rel_rmse"]
            assert np.allclose(v, stored, atol=1e-9)
            se = boot_se(lambda ii: share_relrmse(cell, key, ii), n)
            xs = x0 + np.arange(4) + (e_i - 0.5) * 0.28
            axb.errorbar(xs, v, yerr=se, fmt=mk, color=col, mfc=mfc, mec=col, ms=4, mew=0.9, **EB,
                         label=lbl if b_i == 0 else None)
        axb.text(x0 + 1.5, -0.14, lab, ha="center", va="top", fontsize=7, transform=axb.get_xaxis_transform())
    axb.set_xticks([b * 5 + m for b in range(4) for m in range(4)])
    axb.set_xticklabels([f"M{m + 1}" for b in range(4) for m in range(4)])
    axb.set_xlim(-0.7, 18.7)
    axb.set_ylim(0, 0.32)
    axb.set_ylabel("relRMSE of emission share")
    axb.legend(loc="upper left", frameon=False, ncol=2, borderaxespad=0.1)
    for b in range(1, 4):
        axb.axvline(b * 5 - 1, color="0.8", lw=0.5, zorder=0)
    letter(axb, "c", -0.065)
    save(fig, "Fig1_gain")


# =====================================================================================================
# Figure 2: partial near-field monitoring (rev_partial, rev_partial_mech)
# =====================================================================================================
def fig2():
    PA = load("rev_partial_analysis")["per_machine"]
    MS = load("rev_partial_mech_split")
    fig, axes = plt.subplots(2, 2, figsize=(W2, 5.0), gridspec_kw=dict(hspace=0.55, wspace=0.25))

    # ---- (a) per-machine change vs FF only
    cats = (("0.15", True), ("0.15", False), ("0", True), ("0", False))
    xpos = (0, 1, 2.6, 3.6)
    for kind, ax in zip("ei", axes[0]):
        ax.axhline(0, color="0.3", lw=0.6, zorder=1)
        for (g, mon), x in zip(cats, xpos):
            rows = sorted([r for r in PA[g] if r["param"][0] == kind and r["monitored"] == mon],
                          key=lambda r: r["diff"])
            d = np.array([r["diff"] for r in rows])
            se = np.array([r["se"] for r in rows])
            xs = x + np.linspace(-0.33, 0.33, len(rows))
            col, mk, mfc = (C_MON, "o", C_MON) if mon else (C_UNMON, "s", "white")
            ax.errorbar(xs, d, yerr=se, fmt="none", ecolor=col, alpha=0.55, elinewidth=0.5, zorder=2)
            ax.plot(xs, d, mk, color=col, mfc=mfc, mec=col, ms=2.6, mew=0.6, zorder=3, ls="none")
            ax.plot([x - 0.4, x + 0.4], [d.mean()] * 2, color="0.1", lw=1.2, zorder=4)
            ax.text(x, 1.0, f"n = {len(rows)}", transform=ax.get_xaxis_transform(), ha="center", va="top",
                    fontsize=6.3, color="0.3")
        ax.set_xticks(xpos)
        ax.set_xticklabels(["monitored", "unmonitored"] * 2, fontsize=6.5)
        ax.set_xlim(-0.55, 4.15)
        for x, g in ((0.5, "0.15"), (3.1, "0")):
            ax.text(x, -0.17, f"gain SD {g}", transform=ax.get_xaxis_transform(), ha="center", va="top")
        ax.set_ylabel(f"change in relRMSE of {'$e_m$' if kind == 'e' else '$i_m$'}\nvs FF only")
        ax.axvline(1.8, color="0.8", lw=0.5, zorder=0)
    lo = min(a.get_ylim()[0] for a in axes[0])
    hi = max(a.get_ylim()[1] for a in axes[0])
    for a in axes[0]:
        a.set_ylim(lo, hi * 1.08)
    h = [Line2D([], [], color=C_MON, marker="o", ls="none", ms=3, label="monitored machine (NF node)"),
         Line2D([], [], color=C_UNMON, marker="s", mfc="white", ls="none", ms=3, label="unmonitored machine"),
         Line2D([], [], color="0.1", lw=1.2, label="mean of category")]
    axes[0, 0].legend(handles=h, loc="lower right", frameon=False, fontsize=6.3, borderaxespad=0.2)
    letter(axes[0, 0], "a", -0.17)

    # ---- (b) mechanism split
    conds = (("default", "default"), ("gain0", "no gain\nerror"), ("tracer0", "no tracer\nerror"),
             ("gain0_tracer0", "neither"), ("clean", "correctly\nspecified"))
    nets = (("nf0", "NF at M1", "o", C_FULL, None), ("nf01", "NF at M1-M2", "s", C_NF12, "white"),
            ("nf23", "NF at M3-M4", "^", OI[3], None))
    for kind, ax in zip("ei", axes[1]):
        ax.axhline(0, color="0.3", lw=0.6, zorder=1)
        for n_i, (net, lab, mk, col, mfc) in enumerate(nets):
            xs = np.arange(len(conds)) + (n_i - 1) * 0.22
            d = [MS[f"{c}|{net}|{kind}"]["d"] for c, _ in conds]
            se = [MS[f"{c}|{net}|{kind}"]["se"] for c, _ in conds]
            ax.errorbar(xs, d, yerr=se, fmt=mk, color=col, mfc=mfc or col, mec=col, ms=3.8, mew=0.9, **EB,
                        label=f"FF + {lab}")
        ax.set_xticks(range(len(conds)))
        ax.set_xticklabels([c[1] for c in conds])
        ax.set_ylabel(f"change in mean unmonitored\nrelRMSE of {'$e_m$' if kind == 'e' else '$i_m$'} vs FF only")
        for x in np.arange(0.5, len(conds) - 0.5):
            ax.axvline(x, color="0.9", lw=0.5, zorder=0)
    lo = min(a.get_ylim()[0] for a in axes[1])
    hi = max(a.get_ylim()[1] for a in axes[1])
    for a in axes[1]:
        a.set_ylim(lo, hi)
    axes[1, 1].legend(loc="upper right", frameon=False, fontsize=6.5)
    letter(axes[1, 0], "b", -0.17)
    save(fig, "Fig2_partial")


# =====================================================================================================
# Figure 3: what limits each design (rev_vnf, rev_logger, rev_scale via rev_tables)
# =====================================================================================================
def fig3():
    T = load("rev_tables")
    fig, axes = plt.subplots(1, 3, figsize=(W2, 2.55), gridspec_kw=dict(wspace=0.36))

    # ---- (a) assumed NF volume
    ax = axes[0]
    V = T["rev_vnf"]
    xs = (0.5, 1, 2)
    series = (("full__beta3.5", "FF + NF at all, $\\beta$ 3.5", C_FULL, "-", "o", None),
              ("full__beta0.5", "FF + NF at all, $\\beta$ 0.5", C_FULL, "--", "o", "white"),
              ("ffnf_01__beta3.5", "FF + NF at M1-M2", C_NF12, "-.", "s", "white"),
              ("ff_only__beta3.5", "FF only", C_FF, ":", "^", None))
    for k, lab, col, ls, mk, mfc in series:
        cells = [V[f"{k}__vnfa{x:g}"]["e"] for x in xs]
        ax.errorbar(xs, [c["mean_rmse"] for c in cells], yerr=[c["mean_rmse_mcse"] for c in cells], color=col,
                    ls=ls, marker=mk, mfc=mfc or col, mec=col, ms=3.5, lw=1.1, **EB, label=lab)
        if k.startswith("full"):
            for x, c in zip(xs, cells):
                if c["mean_cov"] == 0:
                    off = {(0.5, "full__beta3.5"): None, (0.5, "full__beta0.5"): (5, 7),
                           (2, "full__beta3.5"): (-26, 0), (2, "full__beta0.5"): (-26, 0)}[(x, k)]
                    if off is None:   # coincides with the beta 0.5 point; one label serves both
                        continue
                    ax.annotate("cov. 0", (x, c["mean_rmse"]), xytext=off, textcoords="offset points",
                                fontsize=6, color="0.25", ha="left", va="center")
    RG3 = load("rev_relgain3")["cells"]
    b15 = [mean_relrmse_e(RG3[k]) for k in ("full__beta15_vnfa0.5", "full__beta15", "full__beta15_vnfa2")]
    ax.errorbar(xs, [v for v, _ in b15], yerr=[se for _, se in b15], color=C_B15, ls=(0, (5, 1.5, 1, 1.5, 1, 1.5)),
                marker="D", mfc=C_B15, mec=C_B15, ms=3.2, lw=1.1, **EB, label="FF + NF at all, $\\beta$ 15")
    ax.set_xscale("log", base=2)
    ax.set_xticks(xs)
    ax.set_xticklabels(["0.5", "1", "2"])
    ax.minorticks_off()
    ax.set_xlim(0.42, 2.4)
    ax.set_ylim(0, 1.15)
    ax.set_xlabel("assumed / true NF volume")
    ax.set_ylabel("mean relRMSE of $e_m$")
    ax.axhline(0.25, color=GREY, lw=0.7, ls=(0, (4, 2)), zorder=0)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), frameon=False, fontsize=6.3, ncol=1)
    letter(ax, "a", -0.2)

    # ---- (b) clock offset
    ax = axes[1]
    L = T["rev_logger"]
    offs = (-5, -2, 0, 2, 5)
    for net, lab, col, ls, mk in (("full", "FF + NF at all", C_FULL, "-", "o"), ("ff_only", "FF only", C_FF, ":", "^")):
        cells = [L[f"{net}__clock{o:+d}"] for o in offs]
        y = np.array([c["e"]["mean_rmse"] for c in cells])
        se = np.array([c["e"]["mean_rmse_mcse"] for c in cells])
        ax.errorbar(offs, y, yerr=se, color=col, ls=ls, marker="none", lw=1.1, **EB, label=None)
        for o, c, yy in zip(offs, cells, y):
            low = c["conv"] < 0.5 * c["n"]
            ax.plot(o, yy, mk, color=col, mfc="white" if low else col, mec=col, ms=4.2 if low else 3.5, mew=0.9)
            if low:
                ax.annotate(f"{c['conv']}/{c['n']}", (o, yy), xytext=(4, -6) if o < 0 else (-5, 6),
                            textcoords="offset points", fontsize=6, color="0.25",
                            ha="left" if o < 0 else "right", va="center", zorder=6,
                            bbox=dict(fc="white", ec="none", pad=0.4, alpha=0.85))
    RG3 = load("rev_relgain3")["cells"]
    o15 = (-2, 0, 2)
    c15 = [RG3[k] for k in ("full__beta15_clock-2", "full__beta15", "full__beta15_clock+2")]
    b15 = [mean_relrmse_e(c) for c in c15]
    ax.errorbar(o15, [v for v, _ in b15], yerr=[se for _, se in b15], color=C_B15, ls=(0, (5, 1.5, 1, 1.5, 1, 1.5)),
                marker="none", lw=1.1, **EB)
    for o, c, (yy, _) in zip(o15, c15, b15):
        low = c["summary"]["n_converged"] < 0.5 * c["n_rep"]
        ax.plot(o, yy, "D", color=C_B15, mfc="white" if low else C_B15, mec=C_B15, ms=3.6 if low else 3.2, mew=0.9)
        if low:
            ax.annotate(f"{c['summary']['n_converged']}/{c['n_rep']}", (o, yy), xytext=(4, 6),
                        textcoords="offset points", fontsize=6, color="0.25", ha="left", va="center")
    ax.set_yscale("log")
    ax.set_ylim(0.1, 5)
    ax.set_yticks([0.1, 0.25, 0.5, 1, 2, 4])
    ax.set_yticklabels(["0.1", "0.25", "0.5", "1", "2", "4"])
    ax.minorticks_off()
    ax.set_xticks(offs)
    ax.set_xticklabels([f"{o:+d}" if o else "0" for o in offs])
    ax.set_xlabel("power/state clock offset (min)")
    ax.set_ylabel("mean relRMSE of $e_m$")
    ax.axhline(0.25, color=GREY, lw=0.7, ls=(0, (4, 2)), zorder=0)
    h = [Line2D([], [], color=C_FULL, ls="-", marker="o", ms=3.5, lw=1.1, label="FF + NF at all"),
         Line2D([], [], color=C_FF, ls=":", marker="^", ms=3.5, lw=1.1, label="FF only"),
         Line2D([], [], color=C_B15, ls=(0, (5, 1.5, 1, 1.5, 1, 1.5)), marker="D", ms=3.2, lw=1.1,
                label="FF + NF at all, $\\beta$ 15"),
         Line2D([], [], color="0.3", ls="none", marker="o", mfc="white", ms=4, label="< 50 % converged (n conv./n)")]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.25), frameon=False, fontsize=6.3)
    letter(ax, "b", -0.2)

    # ---- (c) emission scale
    ax = axes[2]
    S = T["rev_scale"]
    sc = (0.3, 1, 3, 10, 30)
    ff = [S[f"ff_only__scale{s:g}"]["e"] for s in sc]
    fu = [S[f"full__scale{s:g}"]["e"] for s in sc]
    xf = np.array(sc, float)
    ax.errorbar(xf, [c["mean_rmse"] for c in ff], yerr=[c["mean_rmse_mcse"] for c in ff], color=C_FF, ls="-",
                marker="^", ms=3.5, lw=1.1, **EB, label="FF only: mean relRMSE")
    ax.errorbar(xf * 1.06, [c["worst_rmse"] for c in ff], yerr=[c["worst_rmse_mcse"] for c in ff], color=C_FF,
                ls="--", marker="^", mfc="white", ms=3.5, lw=1.0, **EB, label="FF only: worst relRMSE")
    ax.errorbar(xf / 1.06, [c["worst_relse"] for c in ff], yerr=[c["worst_relse_mcse"] for c in ff], color=C_FF,
                ls=":", marker="x", ms=3.8, lw=1.0, **EB, label="FF only: worst median relSE")
    ax.errorbar(xf, [c["mean_rmse"] for c in fu], yerr=[c["mean_rmse_mcse"] for c in fu], color=C_FULL, ls="-",
                marker="o", ms=3.5, lw=1.1, **EB, label="FF + NF at all: mean relRMSE")
    ax.axhline(0.25, color=GREY, lw=0.7, ls=(0, (4, 2)), zorder=0)
    ax.set_xscale("log")
    ax.set_xticks(sc)
    ax.set_xticklabels([f"{s:g}" for s in sc])
    ax.minorticks_off()
    ax.set_ylim(0, 0.72)
    ax.set_xlabel("emission scale (x default)")
    ax.set_ylabel("relative error of $e_m$")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), frameon=False, fontsize=6.3)
    letter(ax, "c", -0.2)
    save(fig, "Fig3_fragility")


if __name__ == "__main__":
    fig1()
    fig2()
    fig3()
    print("written to", FIG)
