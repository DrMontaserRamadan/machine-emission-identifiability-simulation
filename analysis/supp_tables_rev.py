"""Supplementary tables for the revised manuscript, generated from result JSONs only.

Reads results/*.json (per-replicate estimates in cells.<cell>.raw), results/rev_tables.json (per-cell statistics,
bootstrap MC SEs and paired contrasts for six revision experiments) and the analysis JSONs
(results/rev_relgain_analysis.json, rev_gainsens_analysis.json, rev_discrim_analysis.json,
rev_partial_analysis.json, rev_partial_mech_split.json, rev_relgain23_analysis.json; rev_relgain2.json
and rev_relgain3.json for the last two tables). Writes sections/S_tables_rev.md.

MC SE method (same as analysis/rev_tables.py): nonparametric bootstrap over replicates, B = 2000 resamples,
statistic recomputed on each resample (per-machine relative RMSE, worst machine = max, mean over machines;
worst-machine median relative SE). Where results/rev_tables.json holds a cell, its MC SEs and paired contrasts are used as stored; point values
are the full-precision recomputation from raw estimates, checked against the stored 4-decimal values (to 1e-4).

Usage (from the paper folder): python analysis/supp_tables_rev.py
"""
import json
import math
import os
import re
import sys
from decimal import ROUND_HALF_UP, Decimal

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
OUT = os.path.join(ROOT, "sections", "S_tables_rev.md")
B = 2000
RNG = np.random.default_rng(20261122)
LOG_BETA_UPPER = math.log(300.0) - 1e-3

V2 = ["nodes", "excitation", "duration", "tracer", "machines", "logging", "sensor", "beta", "species",
      "discrimination", "profiles", "coverage_check"]
REV = ["rev_partial", "rev_partial_mech", "rev_relgain", "rev_gainsens", "rev_vnf", "rev_scale", "rev_logger",
       "rev_combo", "rev_ffsens", "rev_discrim", "rev_relgain2", "rev_relgain3"]

_cache = {}
ISSUES = []  # data issues found while generating (printed and returned)


def load(name):
    if name not in _cache:
        with open(os.path.join(RES, name + ".json"), encoding="utf-8") as f:
            _cache[name] = json.load(f)
    return _cache[name]


# ------------------------------------------------------------------------------------------------ formatting
def fs(x, sig=3, maxdec=None):
    """Fixed-point number with `sig` significant figures (no scientific notation); `maxdec` caps the decimals
    for values stored already rounded (rev_tables.json: 4 decimals; analysis JSONs: 3 or 1)."""
    if x is None or (isinstance(x, float) and math.isnan(x)):
        return "n/a"
    if x == 0:
        return "0"
    d = sig - 1 - int(math.floor(math.log10(abs(x))))
    d = max(d, 0)
    if maxdec is not None:
        d = min(d, maxdec)
    # half-up on the shortest decimal representation, so stored rounded values (e.g. 0.2085) round as printed
    s = str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))
    return s


def fsgn(x, sig=2):
    s = fs(x, sig)
    return s if s.startswith("-") or s == "0" else "+" + s


def vse(v, se, sig=3, se_maxdec=None):
    return f"{fs(v, sig)} ({fs(se, 2, se_maxdec)})"


def dse(d, se, maxdec=4):
    s = fs(d, 2, maxdec)
    s = s if s.startswith("-") or s == "0" else "+" + s
    return f"{s} ({fs(se, 2, maxdec)})"


def rng_txt(a, sig=2, maxdec=None):
    a = [x for x in a if x is not None]
    lo, hi = fs(min(a), sig, maxdec), fs(max(a), sig, maxdec)
    return lo if lo == hi else f"{lo} to {hi}"


def table(header, rows):
    out = ["| " + " | ".join(header) + " |", "|" + "---|" * len(header)]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return "\n".join(out)


# ------------------------------------------------------------------------------------------------ statistics
def arrays(raw):
    names = raw["names"]
    E, S = np.array(raw["est"], float), np.array(raw["se"], float)
    T = np.array(raw["true"], float)
    assert T.ndim == 1
    out = {}
    for kind in "ei":
        idx = [j for j, n in enumerate(names) if n[0] == kind and n[1:].isdigit()]
        if idx:
            rel = (E[:, idx] - T[idx]) / np.abs(T[idx])
            rse = S[:, idx] / np.abs(T[idx])
            cov = np.abs(E[:, idx] - T[idx]) <= 1.96 * S[:, idx]
            out[kind] = (rel, rse, cov)
    return out


def boot_kind(rel, rse, cov):
    """Point statistics and bootstrap MC SEs (vectorised; resampled replicate rows)."""
    n = rel.shape[0]
    rm = np.sqrt((rel ** 2).mean(0))
    med = np.median(rse, 0)
    I = RNG.integers(0, n, (B, n))
    rmb = np.sqrt((rel[I] ** 2).mean(1))
    medb = np.median(rse[I], 1)
    return dict(rmse=rm, worst_rmse=rm.max(), mean_rmse=rm.mean(), worst_relse=med.max(), mean_relse=med.mean(),
                mean_cov=cov.mean(), cov=cov.mean(0), bias=rel.mean(0),
                worst_rmse_mcse=rmb.max(1).std(ddof=1), mean_rmse_mcse=rmb.mean(1).std(ddof=1),
                worst_relse_mcse=medb.max(1).std(ddof=1))


def beta_upper(raw):
    names = raw["names"]
    j = [k for k, n in enumerate(names) if n.startswith("logbeta") and n != "logbeta_ff"]
    E = np.array(raw["est"], float)[:, j]
    return float(np.mean(np.any(E >= LOG_BETA_UPPER, axis=1)))


def cell_stats(exp, cn, raw_key="raw"):
    """Recomputed statistics for one cell, checked against the stored summary."""
    c = load(exp)["cells"][cn]
    raw = c[raw_key]
    a = arrays(raw)
    st = {k: boot_kind(*v) for k, v in a.items()}
    s = c["summary" if raw_key == "raw" else "summary_rel"]
    for k in st:
        if abs(st[k]["worst_rmse"] - s[f"max_rel_rmse_{k}"]) > 1e-9 or \
                abs(st[k]["worst_relse"] - s[f"max_median_rel_se_{k}"]) > 1e-9:
            ISSUES.append(f"{exp}/{cn}/{raw_key}: recomputed worst {k} differs from stored summary")
    bu = beta_upper(raw)
    if s.get("frac_beta_at_upper_bound") is not None and abs(bu - s["frac_beta_at_upper_bound"]) > 1e-9:
        ISSUES.append(f"{exp}/{cn}: beta-at-bound recomputed {bu} vs stored {s['frac_beta_at_upper_bound']}")
    return dict(n=s["n_reps"], conv=s["n_converged"], beta_upper=bu, cov_e=s["mean_coverage_e"],
                cov_i=s["mean_coverage_i"], bias_e=s["max_abs_rel_bias_e"],
                within25=s["frac_reps_all_e_abs_rel_error_lt_25"], **{k: v for k, v in st.items()})


def rev_cell(exp, cn):
    """Per-cell row for a revision experiment: rev_tables.json where present, else recomputed (same method)."""
    rec = cell_stats(exp, cn)
    rt = load("rev_tables").get(exp, {}).get(cn)
    if rt is None:
        return rec, None
    for k in "ei":
        for key in ("worst_rmse", "mean_rmse", "worst_relse"):
            if abs(rt[k][key] - rec[k][key]) > 1.0001e-4:
                ISSUES.append(f"rev_tables {exp}/{cn} {k} {key}: stored {rt[k][key]} vs recomputed {rec[k][key]:.5f}")
        if abs(rt[k]["mean_cov"] - rec[f"cov_{k}"]) > 1.0001e-3:
            ISSUES.append(f"rev_tables {exp}/{cn} {k} mean_cov: stored {rt[k]['mean_cov']} vs summary {rec['cov_' + k]}")
    if rt["conv"] != rec["conv"] or rt["n"] != rec["n"]:
        ISSUES.append(f"rev_tables {exp}/{cn}: n/conv differ")
    if rt["beta_upper"] is not None and abs(rt["beta_upper"] - rec["beta_upper"]) > 1e-9:
        ISSUES.append(f"rev_tables {exp}/{cn}: beta_upper stored {rt['beta_upper']} vs recomputed {rec['beta_upper']}")
    row = dict(rec)
    for k in "ei":
        row[k] = dict(rec[k])
        # point values: full-precision recomputation (equal to the stored 4-decimal values, checked above);
        # MC SEs: as stored in rev_tables.json
        for key in ("worst_rmse_mcse", "mean_rmse_mcse", "worst_relse_mcse"):
            row[k][key] = rt[k][key]
    return row, rt


# ------------------------------------------------------------------------------------------------ labels
NET = {"full": "FF + NF all", "ff_only": "Single FF", "ffnf_01": "FF + NF at machines 1, 2",
       "nfonly_0123": "NF at every machine, no FF"}
NET_LONG = {
    "ff_only": "Single FF node", "ff_nf1": "FF + NF at machine 1", "ff_nf2_hi": "FF + NF at machines 1, 2",
    "ff_nf2_lo": "FF + NF at machines 3, 4", "full": "FF + NF at every machine", "nf_all": "NF at every machine, no FF",
    "nf2": "NF at machines 1, 2, no FF", "grid_ff1": "2 x 2 FF grid, one FF node",
    "grid_ff4": "2 x 2 FF grid, four FF nodes", "grid_ff1_nfall": "2 x 2 FF grid, one FF node + NF at every machine",
    "ffnf_01": "FF + NF at machines 1, 2", "nfonly_0123": "NF at every machine, no FF"}
CLEAN_KEYS = {"gain_sd", "tracer_err", "drift_sd_per_week", "slow_gain_sd", "slow_add_sd", "bg_mode", "clip_zero"}
SCHED = {"sync": "synchronous shifts", "realistic": "realistic schedule", "staggered": "staggered shifts"}


def machines_txt(idx):
    m = [str(int(c) + 1) for c in idx]
    if not m:
        return ""
    return "machine " + m[0] if len(m) == 1 else "machines " + ", ".join(m)


def net_label(net, short=True):
    if net.startswith("ffnf_"):
        sub = net[5:]
        if sub == "":
            return "Single FF (no NF)"
        if sub == "0123":
            return "FF + NF at every machine"
        return "FF + NF at " + machines_txt(sub)
    if short and net in NET:
        return NET[net]
    return NET_LONG.get(net, net)


def ov_words(ov, defaults):
    """Override dict (without network) in words."""
    ov = {k: v for k, v in ov.items() if k not in ("network", "n_ff")}
    w = []
    if CLEAN_KEYS <= set(ov) and all(ov[k] in (0.0, False, "knots") for k in CLEAN_KEYS):
        w.append("correctly specified errors")
        ov = {k: v for k, v in ov.items() if k not in CLEAN_KEYS}
    if "slow_gain_sd" in ov:
        f = ov.pop("slow_gain_sd") / defaults["slow_gain_sd"]
        ov.pop("slow_add_sd", None)
        w.append("slow error off" if f == 0 else ("slow error doubled" if f == 2 else f"slow error x {f:g}"))
    for k, v in ov.items():
        if k == "truth":
            w.insert(0, f"{v}-driven truth")
        elif k == "gain_sd":
            w.append("no unit gain error" if v == 0 else f"unit gain SD {v:g}")
        elif k == "tracer_err":
            w.append("no tracer error" if v == 0 else f"tracer SD {v:g}")
        elif k == "drift_sd_per_week":
            w.append("no drift" if v == 0 else f"drift {v:g} per wk")
        elif k == "noise_cv":
            w.append(f"noise CV {v:g}")
        elif k == "aerosol_gain_sd":
            w.append(f"aerosol factor SD {v:g}")
        elif k == "clip_zero":
            w.append("no clipping" if v is False else "clipping")
        elif k == "weeks":
            w.append(f"{v:g} wk")
        elif k == "schedule":
            w.append(SCHED[v])
        elif k == "n_exc_per_week":
            w.append(f"{v:g} events/wk")
        elif k == "exc_sep_min":
            w.append(f"minimum event spacing {v:g} min")
        elif k == "beta":
            w.append(f"beta {v:g} m3/min")
        elif k == "beta_cv":
            w.append(f"beta CV {v:g}")
        elif k == "est_beta":
            w.append("per-machine beta fitted" if v == "per_machine" else "common beta fitted")
        elif k == "V_nf_assumed_scale":
            w.append(f"assumed NF volume x {v:g}")
        elif k == "V_nf_scale":
            w.append(f"NF volumes x {v:g}")
        elif k == "emission_scale":
            w.append(f"emission x {v:g}")
        elif k == "clock_offset_min":
            w.append(f"clock offset {v:+d} min" if v else "clock offset 0 min")
        elif k == "power_noise_cv":
            w.append(f"power noise CV {v:g}")
        elif k == "power_gain_sd":
            w.append(f"power-meter gain SD {v:g}")
        elif k == "M":
            w.append(f"M = {v}")
        elif k == "logging_min":
            w.append(f"logging {v:g} min")
        elif k == "species":
            w.append("CO2-like species, NDIR error" if v == "CO2" else f"species {v}")
        elif k == "k_loss_h":
            w.append(f"loss rate {v:g} /h")
        elif k == "est_k":
            w.append("loss rate estimated" if v else "loss rate known")
        elif k == "k_known_value":
            w.append(f"loss rate fixed at {v:g} /h")
        elif k == "step_rate_per_week":
            w.append(f"steps {v:g} per sensor-week")
        elif k == "est_drift":
            w.append("drift terms fitted" if v else "drift terms not fitted")
        elif k == "bg_mode":
            w.append("background inside the basis")
        else:
            raise KeyError(k)
    if "beta_cv" in ov and "est_beta" not in ov:
        w.append("common beta fitted")
    return ", ".join(w)


def rev_label(exp, cn):
    d = load(exp)
    ov = d["cells"][cn]["overrides"]
    words = ov_words(ov, d["defaults"])
    return f"{net_label(ov['network'])}; {words or 'defaults'}"


# ------------------------------------------------------------------------------------------------ document
DOC = []
NUM = [0]


def caption(text):
    NUM[0] += 1
    DOC.append(f"\nTable SA{NUM[0]}. {text}\n")
    return NUM[0]


def mc_phrase(n_txt):
    return (f"{n_txt}; values in parentheses are bootstrap Monte Carlo SEs over replicates "
            f"with {B} resamples")


def n_txt(exp, cells=None):
    d = load(exp)
    ns = sorted({c["n_rep"] for k, c in d["cells"].items() if cells is None or k in cells})
    return " or ".join(str(n) for n in ns) + " replicates per cell"


# ---------------------------------------------------------------- 1. experiment levels
EXP_NAME = dict(
    nodes="Network configuration", excitation="Schedule and planned off events", duration="Campaign duration",
    tracer="Tracer error in the air-change rate", machines="Number of machines", logging="Logging interval",
    sensor="Sensor error components", beta="Interzonal airflow and NF volume", species="Species and loss rate",
    discrimination="Model discrimination", profiles="Profile likelihoods", coverage_check="Coverage check",
    rev_partial="Partial NF monitoring, all subsets", rev_partial_mech="Partial NF monitoring, mechanism",
    rev_relgain="Blind relative calibration", rev_gainsens="Calibration-informed coverage",
    rev_vnf="Misspecified NF volume", rev_scale="Emission scale", rev_logger="Power and state logger errors",
    rev_combo="Combined design factors", rev_ffsens="Single-FF error sources",
    rev_discrim="Model discrimination under error models",
    rev_relgain2="Relative calibration crossed with failure modes",
    rev_relgain3="Relative calibration under realism stresses")
FACTOR = dict(network="network", noise_cv="noise CV", gain_sd="unit gain SD", tracer_err="tracer SD",
              weeks="weeks", schedule="schedule", n_exc_per_week="events per machine per week",
              exc_sep_min="minimum event spacing (min)", M="machines", logging_min="logging interval (min)",
              beta="beta (m3/min)", V_nf_scale="NF volume scale", beta_cv="beta CV", est_beta="beta fitted",
              species="species", k_loss_h="loss rate (/h)", est_k="loss rate estimated",
              k_known_value="loss rate assumed (/h)", truth="emission truth", aerosol_gain_sd="aerosol factor SD",
              drift_sd_per_week="drift SD per week", est_drift="drift terms fitted",
              step_rate_per_week="step offsets per sensor-week", clip_zero="clipping at zero",
              slow_gain_sd="slow gain SD", slow_add_sd="slow additive SD", bg_mode="background",
              V_nf_assumed_scale="assumed NF volume scale", emission_scale="emission scale",
              clock_offset_min="clock offset (min)", power_noise_cv="power noise CV",
              power_gain_sd="power-meter gain SD", n_ff="FF zones")
VALW = {"sync": "synchronous", "realistic": "realistic", "staggered": "staggered", "per_machine": "per machine",
        "common": "common", "knots": "inside the basis", "rw": "random walk", "CO2": "CO2-like", "PM": "PM",
        True: "yes", False: "no", "power": "power", "state": "state", "count": "count", "mixed": "mixed"}
for _k, _v in dict(n_ff_assumed="FF cells assumed by the analyst", sensor_nl_exp="sensor response exponent above 20 ug/m3", sensor_nl_c0="non-linearity onset (ug/m3)", gain_trend_sd="node gain drift SD per week", V_nf_assumed_scale="assumed / true NF volume", clock_offset_min="clock offset (min)", power_gain_sd="power-meter gain SD", power_noise_cv="power-meter noise CV", emission_scale="emission scale", n_ff="FF cells (truth)", beta_ff="FF inter-cell airflow (m3/min)").items():
    FACTOR.setdefault(_k, _v)


def val_w(v):
    if isinstance(v, bool) or isinstance(v, str):
        return VALW.get(v, str(v))
    if v is None:
        return "none"
    return f"{v:g}"


def levels_text(exp):
    d = load(exp)
    D = d["defaults"]
    cells = d["cells"]
    nets = []
    for c in cells.values():
        lab = net_label(c["overrides"]["network"], short=False)
        if lab not in nets:
            nets.append(lab)
    keys = []
    for c in cells.values():
        for k in c["overrides"]:
            if k not in ("network", "n_ff") and k not in keys:
                keys.append(k)
    parts = []
    for k in keys:
        vals = []
        for c in cells.values():
            v = c["overrides"].get(k, D[k])
            if val_w(v) not in vals:
                vals.append(val_w(v))
        try:
            vals = sorted(vals, key=float)
        except ValueError:
            pass
        parts.append(f"{FACTOR[k]} {', '.join(vals)} (default {val_w(D[k])})")
    return "; ".join(nets), "; ".join(parts) if parts else "network only"


REF_TXT = dict(
    nodes="single FF node; FF + NF at every machine",
    tracer="tracer SD 0 (no cell at the default 0.25)",
    discrimination="mixed truth, same network",
    profiles="none (one dataset per cell)",
    coverage_check="none",
    rev_partial="single FF (no NF) at the same unit gain SD",
    rev_partial_mech="single FF (no NF), default errors; and single FF in the same error condition",
    rev_relgain="unit-gain estimator on the same datasets (within cell)",
    rev_gainsens="no gain propagation (within cell)",
    rev_discrim="default error model, same truth and network")


def default_cells(exp):
    d = load(exp)
    D = d["defaults"]
    out = []
    for cn, c in d["cells"].items():
        cfg = c["cfg"]
        if all(cfg.get(k, D[k]) == D[k] for k in D if k not in ("network", "n_ff")):
            out.append(cn)
    return out


def ref_text(exp):
    rt_ref = {"rev_partial_mech": "nfnone__default", "rev_combo": "ff_only__w4_default",
              "rev_ffsens": "ff_only__default"}
    if exp in REF_TXT:
        return REF_TXT[exp]
    if exp in rt_ref:
        ov = load(exp)["cells"][rt_ref[exp]]["overrides"]
        return net_label(ov["network"], short=False) + " at the defaults"
    dc = default_cells(exp)
    labs = []
    for cn in dc:
        ov = load(exp)["cells"][cn]["overrides"]
        lab = net_label(ov["network"], short=False) + " at the defaults"
        if lab not in labs:
            labs.append(lab)
    txt = "; ".join(labs) if labs else "none"
    if len(dc) > len(labs):
        txt += f" ({len(dc)} cells are at the defaults; same-network default cells are identical datasets)"
    return txt


def do_levels():
    rows = []
    tot_cells = tot_fits = 0
    for exp in V2 + REV:
        d = load(exp)
        cells = d["cells"]
        seeds = {json.dumps(c["seeds"]) for c in cells.values()}
        nrep = sorted({c["n_rep"] for c in cells.values()})
        if len(seeds) != 1:
            ISSUES.append(f"{exp}: cells do not share one seed list")
        nets, lev = levels_text(exp)
        nfit = sum(c["n_rep"] for c in cells.values())
        tot_cells += len(cells)
        tot_fits += nfit
        rows.append([("Original: " if exp in V2 else "Revision: ") + EXP_NAME[exp], nets, lev,
                     "/".join(str(n) for n in nrep), len(cells), nfit, ref_text(exp),
                     "yes" if len(seeds) == 1 else "no"])
    caption(f"Experiments, factor levels and replication ({len(rows)} experiments; replicates per cell as listed; "
            "a replicate with index r uses the same random seed in every cell of its experiment, and seeds differ "
            "between experiments).")
    DOC.append(table(["Experiment", "Networks", "Factor levels (other settings at the defaults)",
                      "Replicates per cell", "Cells", "Replicate fits", "Reference cell for paired contrasts",
                      "Same seeds across cells"], rows))
    DOC.append(f"\nIn total the {len(rows)} experiments comprise {tot_cells} cells and {tot_fits} replicate fits "
               "(one simulated dataset fitted once per replicate; the blind relative-calibration, gain-sensitivity "
               "and model-discrimination experiments refit each dataset with additional estimators, counted once "
               "here). The Fisher-information configurations and the verification checks are not included.")
    return tot_cells, tot_fits


# ---------------------------------------------------------------- 2. regenerated original tables
HDR2 = ["{lab}", "Conv.", "beta at bound", "relSE e", "relSE i", "relRMSE e", "relRMSE i", "mean relRMSE e",
        "max abs bias e", "cov e", "cov i", "all e within 25 %"]


def row2(label, exp, cn):
    s = cell_stats(exp, cn)
    e, i = s["e"], s["i"]
    return [label, f"{s['conv']}/{s['n']}", fs(s["beta_upper"], 2), vse(e["worst_relse"], e["worst_relse_mcse"]),
            vse(i["worst_relse"], i["worst_relse_mcse"]), vse(e["worst_rmse"], e["worst_rmse_mcse"]),
            vse(i["worst_rmse"], i["worst_rmse_mcse"]), vse(e["mean_rmse"], e["mean_rmse_mcse"]),
            fs(s["bias_e"], 2), fs(s["cov_e"], 2), fs(s["cov_i"], 2), fs(s["within25"], 2)]


def split(cn):
    net, _, rest = cn.partition("__")
    return {"full": "FF + NF all", "ff_only": "Single FF"}[net], rest


def do_v2_tables():
    DOC.append("\nColumns in the regenerated result tables: Conv., replicates meeting the convergence criterion out of "
               "replicates run (all replicates are summarised); beta at bound, share of fits with the interzonal "
               "airflow estimate (or any per-machine estimate) at the upper bound of 300 m3/min; relSE, worst-machine "
               "median relative SE reported by the estimator; relRMSE, worst-machine relative RMSE; mean relRMSE e, "
               "relative RMSE of e_m averaged over machines; max abs bias e, largest absolute relative bias of e_m; "
               "cov, mean coverage of nominal 95 % Wald intervals over machines; all e within 25 %, share of "
               "replicates with every e_m within 25 % of its true value.")
    # S1 nodes
    caption(f"Network configuration ({mc_phrase(n_txt('nodes'))}).")
    rows = [row2(NET_LONG[cn], "nodes", cn) for cn in load("nodes")["cells"]]
    DOC.append(table([HDR2[0].format(lab="Network")] + HDR2[1:], rows))
    # S2 excitation + duration
    caption(f"Schedule, planned off events and campaign duration ({mc_phrase(n_txt('excitation'))}).")
    rows = []
    for cn in load("excitation")["cells"]:
        net, rest = split(cn)
        sched, _, exc = rest.partition("_exc")
        rows.append(row2(f"{net}; {sched}, {exc} events/wk", "excitation", cn))
    for cn in load("duration")["cells"]:
        net, rest = split(cn)
        rows.append(row2(f"{net}; {rest[1:]} wk", "duration", cn))
    DOC.append(table([HDR2[0].format(lab="Network; design")] + HDR2[1:], rows))
    # S3 sensor + logging
    caption(f"Sensor error components and logging interval ({mc_phrase(n_txt('sensor'))}).")
    lab = {"slow0x": "slow error off", "slow2x": "slow error doubled", "aerosol0.2": "aerosol factor SD 0.2",
           "steps0.5": "steps 0.5 per sensor-week", "noclip": "no clipping"}
    rows = []
    for cn in load("sensor")["cells"]:
        net, rest = split(cn)
        if rest.startswith("drift"):
            m = re.match(r"drift([\d.]+)_est(\d)", rest)
            text = f"drift {m.group(1)} per wk, drift terms {'fitted' if m.group(2) == '1' else 'not fitted'}"
        elif rest.startswith("cv"):
            text = "noise CV " + rest[2:]
        elif rest.startswith("gain"):
            text = "gain SD " + rest[4:]
        else:
            text = lab[rest]
        rows.append(row2(f"{net}; {text}", "sensor", cn))
    for cn in load("logging")["cells"]:
        net, rest = split(cn)
        rows.append(row2(f"{net}; logging {rest[3:]} min", "logging", cn))
    DOC.append(table([HDR2[0].format(lab="Network; condition")] + HDR2[1:], rows))
    # S4 beta + species
    caption(f"Interzonal airflow beta, NF volume scaling, species and loss-rate handling "
            f"({mc_phrase(n_txt('beta'))}).")
    rows = []
    for cn in load("beta")["cells"]:
        net, rest = split(cn)
        if rest.startswith("beta") and "cv" not in rest:
            text = f"beta {rest[4:]} m3/min"
        elif rest.startswith("vnf"):
            text = f"NF volumes x {rest[3:-1]}"
        elif rest.endswith("common"):
            text = "beta CV 0.3, common beta fitted"
        else:
            text = "beta CV 0.3, per-machine beta fitted"
        rows.append(row2(f"{net}; {text}", "beta", cn))
    sp = {"co2_ndir_kknown": "CO2-like, NDIR error", "co2_ndir_kest": "CO2-like, NDIR error, k estimated",
          "conservative_pmnoise_kknown": "conservative, PM error, k known", "pm0.5_kknown": "PM, k 0.5 known",
          "pm0.5_kest": "PM, k 0.5 estimated", "pm0.1_kest": "PM, k 0.1 estimated", "pm1.0_kest": "PM, k 1.0 estimated",
          "pm0.5_kassumed0.25": "PM, k 0.5 fixed at 0.25"}
    for cn in load("species")["cells"]:
        net, rest = split(cn)
        rows.append(row2(f"{net}; {sp[rest]}", "species", cn))
    DOC.append(table([HDR2[0].format(lab="Network; condition")] + HDR2[1:], rows))
    # S5 machines + tracer
    caption(f"Number of machines and tracer error in the air-change rate ({mc_phrase(n_txt('machines'))}).")
    rows = []
    for cn in load("machines")["cells"]:
        net, rest = split(cn)
        rows.append(row2(f"{net}; M = {rest[1:]}", "machines", cn))
    for cn in load("tracer")["cells"]:
        net, rest = split(cn)
        rows.append(row2(f"{net}; tracer SD {rest[2:]}", "tracer", cn))
    DOC.append(table([HDR2[0].format(lab="Network; condition")] + HDR2[1:], rows))


# ---------------------------------------------------------------- 3. per-machine tables
def do_machines_per_machine():
    d = load("machines")
    Mmax = max(c["cfg"]["M"] for c in d["cells"].values())
    caption(f"Per-machine relative RMSE in the machines sweep ({mc_phrase(n_txt('machines'))}; the MC SE is "
            "given for the worst-machine and mean-over-machines values).")
    rows = []
    for cn, c in d["cells"].items():
        net, rest = split(cn)
        s = cell_stats("machines", cn)
        for k in "ei":
            st = s[k]
            per = [fs(x, 3) for x in st["rmse"]] + [""] * (Mmax - len(st["rmse"]))
            rows.append([f"{net}; M = {c['cfg']['M']}", k, vse(st["worst_rmse"], st["worst_rmse_mcse"]),
                         vse(st["mean_rmse"], st["mean_rmse_mcse"])] + per)
    DOC.append(table(["Network; machines", "Coefficient", "worst", "mean"] +
                     [f"machine {m}" for m in range(1, Mmax + 1)], rows))


def do_partial_per_machine():
    d = load("rev_partial")
    gains = []
    for c in d["cells"].values():
        g = c["cfg"]["gain_sd"]
        if g not in gains:
            gains.append(g)
    for g in gains:
        cells = [cn for cn, c in d["cells"].items() if c["cfg"]["gain_sd"] == g]
        caption(f"Per-machine relative RMSE with partial NF monitoring, one FF node, four machines, unit gain SD "
                f"{g:g} ({n_txt('rev_partial', cells)}; monitored and unmonitored columns are means over the "
                "machines with and without an NF node).")
        rows = []
        for cn in cells:
            sub = d["cells"][cn]["cfg"]["network"][5:]
            mon = [int(ch) for ch in sub]
            s = cell_stats("rev_partial", cn)
            r = [net_label("ffnf_" + sub)]
            for k in "ei":
                rm = s[k]["rmse"]
                r += [fs(x, 3) for x in rm]
            for k in "ei":
                rm = s[k]["rmse"]
                um = [j for j in range(len(rm)) if j not in mon]
                r.append(fs(np.mean([rm[j] for j in mon]), 3) if mon else "")
                r.append(fs(np.mean([rm[j] for j in um]), 3) if um else "")
            rows.append(r)
        DOC.append(table(["NF nodes"] + [f"e_{m}" for m in range(1, 5)] + [f"i_{m}" for m in range(1, 5)] +
                         ["e monitored", "e unmonitored", "i monitored", "i unmonitored"], rows))
    an = load("rev_partial_analysis")["per_machine"]
    caption(f"Paired change in per-machine relative RMSE against a single FF node without NF nodes, by NF subset "
            f"and unit gain SD ({n_txt('rev_partial')}; values in parentheses are paired bootstrap Monte Carlo SEs "
            "over replicates, same seeds in both cells; monitored machines are those named in the first column).")
    rows = []
    for g, lst in an.items():
        by = {}
        for x in lst:
            by.setdefault(x["sub"], {})[x["param"]] = x
        for sub, ps in by.items():
            r = [f"{net_label(sub)}; gain SD {g}"]
            for k in "ei":
                for m in range(1, 5):
                    x = ps.get(f"{k}{m}")
                    r.append(dse(x["diff"], x["se"]) if x else "")
            rows.append(r)
    DOC.append(table(["NF nodes; unit gain SD"] + [f"e_{m}" for m in range(1, 5)] + [f"i_{m}" for m in range(1, 5)],
                     rows))


# ---------------------------------------------------------------- 4. revision experiments
HDR4 = ["Condition", "Conv.", "beta at bound", "worst relRMSE e", "mean relRMSE e", "worst relRMSE i",
        "mean relRMSE i", "worst median relSE e", "cov e", "cov i"]


def row4(exp, cn):
    r, rt = rev_cell(exp, cn)
    e, i = r["e"], r["i"]
    md = 4 if rt is not None else None  # rev_tables.json stores 4 decimals
    row = [rev_label(exp, cn), f"{r['conv']}/{r['n']}", fs(r["beta_upper"], 2),
           vse(e["worst_rmse"], e["worst_rmse_mcse"], 3, md), vse(e["mean_rmse"], e["mean_rmse_mcse"], 3, md),
           vse(i["worst_rmse"], i["worst_rmse_mcse"], 3, md), vse(i["mean_rmse"], i["mean_rmse_mcse"], 3, md),
           vse(e["worst_relse"], e["worst_relse_mcse"], 3, md), fs(r["cov_e"], 2), fs(r["cov_i"], 2)]
    return row, rt


def contrast_cols(rt):
    if rt is None or "vs_ref" not in rt["e"]:
        return ["", ""]
    ve, vi = rt["e"]["vs_ref"], rt["i"].get("vs_ref")
    return [dse(ve["d_mean_rmse"], ve["d_mean_rmse_se"]), dse(vi["d_mean_rmse"], vi["d_mean_rmse_se"]) if vi else ""]


REV_CAP = dict(
    rev_partial="Partial NF monitoring with one FF node and four machines, all 16 NF subsets at two unit gain SDs",
    rev_partial_mech="Mechanism of the partial-NF effect, five networks crossed with five error conditions",
    rev_vnf="Analyst-assumed NF volume relative to the true NF volume",
    rev_scale="Emission scale (far-field signal-to-noise) and a realistic corner",
    rev_logger="Power and state logger errors",
    rev_combo="Combined design factors: duration, tracer error and events (single FF); events with NF at machines 1, 2; "
              "event spacing; per-machine beta",
    rev_ffsens="Single-FF error-source contrasts",
)


def do_rev_standard(exp, with_contrast, extra=None, only_same_net=False):
    d = load(exp)
    cells = list(d["cells"])
    ref = None
    rt_all = load("rev_tables").get(exp, {})
    for c in rt_all.values():
        if "vs_ref" in c.get("e", {}):
            ref = c["e"]["vs_ref"]["ref"]
            break
    cap = REV_CAP[exp] + f" ({mc_phrase(n_txt(exp))}"
    if with_contrast and ref:
        cap += (f"; the change columns are paired differences in mean-over-machines relative RMSE against "
                f"{rev_label(exp, ref).replace('; defaults', ' at the defaults')} with paired bootstrap SEs")
        if only_same_net:
            cap += ", shown for cells with the same network as the reference"
    cap += ")."
    caption(cap)
    hdr = list(HDR4)
    if with_contrast and ref:
        hdr += ["change mean relRMSE e", "change mean relRMSE i"]
    if extra:
        hdr += extra[0]
    rows = []
    for cn in cells:
        row, rt = row4(exp, cn)
        if with_contrast and ref:
            same = d["cells"][cn]["overrides"]["network"] == d["cells"][ref]["overrides"]["network"]
            row += contrast_cols(rt) if (same or not only_same_net) and cn != ref else (
                ["reference", "reference"] if cn == ref else ["", ""])
        if extra:
            row += extra[1](cn)
        rows.append(row)
    DOC.append(table(hdr, rows))


def do_rev_partial_mech():
    split_ = load("rev_partial_mech_split")
    cond_of = lambda cn: cn.split("__")[1]
    net_of = lambda cn: cn.split("__")[0]

    def extra(cn):
        out = []
        for k in "ei":
            x = split_.get(f"{cond_of(cn)}|{net_of(cn)}|{k}")
            out.append(dse(x["d"], x["se"]) if x else "")
        return out
    do_rev_standard("rev_partial_mech", True,
                    extra=(["unmonitored change e, same errors", "unmonitored change i, same errors"], extra))
    DOC.append("\nThe last two columns give the paired change in the mean relative RMSE over unmonitored machines "
               "against a single FF node under the same error condition (paired bootstrap SE in parentheses); "
               "networks without unmonitored machines or without NF nodes are blank.")


def do_relgain():
    exp = "rev_relgain"
    d = load(exp)
    an = load("rev_relgain_analysis")
    caption(f"Blind relative calibration against the unit-gain estimator on the same datasets (point estimates identical to the final estimator; coverage values in Table S26 supersede the SE-based values here) "
            f"({mc_phrase(n_txt(exp))}; machine-specific error is the deviation from the replicate's common error, "
            "and the last column is the paired difference in worst-machine relative RMSE of e_m, relative "
            "calibration minus unit gain, with its paired bootstrap SE).")
    rows = []
    for cn in d["cells"]:
        s = cell_stats(exp, cn, "raw")
        r = cell_stats(exp, cn, "raw_rel")
        a = an[cn]
        if a["n"] != s["n"] or a["conv_std"] != s["conv"] or a["conv_rel"] != r["conv"]:
            ISSUES.append(f"relgain analysis {cn}: n/conv mismatch")
        if [round(x, 3) for x in s["e"]["rmse"]] != a["e_rmse_std"] and \
                max(abs(x - y) for x, y in zip(s["e"]["rmse"], a["e_rmse_std"])) > 6e-4:
            ISSUES.append(f"relgain analysis {cn}: e_rmse_std mismatch")
        rows.append([rev_label(exp, cn), f"{s['conv']}/{s['n']}, {r['conv']}/{r['n']}",
                     vse(s["e"]["worst_rmse"], s["e"]["worst_rmse_mcse"]),
                     vse(r["e"]["worst_rmse"], r["e"]["worst_rmse_mcse"]),
                     vse(s["e"]["mean_rmse"], s["e"]["mean_rmse_mcse"]),
                     vse(r["e"]["mean_rmse"], r["e"]["mean_rmse_mcse"]),
                     vse(s["i"]["worst_rmse"], s["i"]["worst_rmse_mcse"]),
                     vse(r["i"]["worst_rmse"], r["i"]["worst_rmse_mcse"]),
                     rng_txt(a["e_std_machine_specific_rmse"]), rng_txt(a["e_rel_machine_specific_rmse"]),
                     rng_txt(a["share_relrmse_std"]), rng_txt(a["share_relrmse_rel"]),
                     fs(s["cov_e"], 2), fs(r["cov_e"], 2),
                     dse(*a["e_worst_diff_rel_minus_std"])])
    DOC.append(table(["Condition", "Conv. unit gain, relative", "worst relRMSE e, unit gain",
                      "worst relRMSE e, relative", "mean relRMSE e, unit gain", "mean relRMSE e, relative",
                      "worst relRMSE i, unit gain", "worst relRMSE i, relative",
                      "machine-specific relRMSE e, unit gain", "machine-specific relRMSE e, relative",
                      "emission-share relRMSE, unit gain", "emission-share relRMSE, relative",
                      "cov e, unit gain", "cov e, relative", "worst e difference"], rows))
    sds = list(next(iter(an.values()))["anchor_informed_cov"].keys())
    caption(f"First version of the relative-calibration estimator (SEs without the gain-ratio uncertainty; additive interval): coverage of nominal 95 % intervals for absolute e_m when the anchor-gain "
            f"uncertainty is propagated with an assumed anchor gain SD, and the error of the estimated gain ratios "
            f"({n_txt(exp)}; coverage is the mean over machines and its binomial MC SE is at most 0.05).")
    rows = []
    for cn in d["cells"]:
        a = an[cn]
        rows.append([rev_label(exp, cn), fs(d["cells"][cn]["cfg"]["gain_sd"], 2)] +
                    [fs(a["anchor_informed_cov"][k], 3, 3) for k in sds] +
                    [rng_txt(a["gain_ratio_log_err_sd"][1:]), rng_txt(a["gain_ratio_log_err_mean"][1:]),
                     fs(a["iters"], 2)])
    DOC.append(table(["Condition", "true unit gain SD"] + [f"assumed SD {k}" if k != "0" else "none" for k in sds] +
                     ["SD of log gain-ratio error", "mean log gain-ratio error", "mean iterations"], rows))


def do_gainsens():
    exp = "rev_gainsens"
    d = load(exp)
    caption(f"Calibration-informed coverage: per-cell accuracy ({mc_phrase(n_txt(exp))}).")
    rows = [row4(exp, cn)[0] for cn in d["cells"]]
    DOC.append(table(HDR4, rows))
    an = load("rev_gainsens_analysis")
    sds = sorted({k[3:].split("_")[0] for v in an.values() for k in v if k.startswith("aug")}, key=float)
    caption(f"Calibration-informed coverage of nominal 95 % Wald intervals by assumed residual unit gain SD, using "
            f"refit sensitivities to each node's gain ({n_txt(exp)}; true unit gain SD "
            f"{fs(next(iter(d['cells'].values()))['cfg']['gain_sd'], 2)}; mean over machines; binomial MC SE at "
            f"most 0.035).")
    rows = []
    for cn in d["cells"]:
        a = an[cn]
        for k in "ei":
            rows.append([rev_label(exp, cn), k, fs(a[f"unaugmented_{k}"], 3, 3)] +
                        [fs(a[f"aug{sd}_{k}"], 3, 3) for sd in sds])
    DOC.append(table(["Condition", "Coefficient", "none"] + [f"assumed SD {sd}" for sd in sds], rows))


def do_discrim():
    exp = "rev_discrim"
    d = load(exp)
    an = load("rev_discrim_analysis")
    caption(f"Model discrimination under default and reduced error models ({n_txt(exp)}; selections are counted as "
            "exact, nesting (power-plus-state model selected) or wrong; the likelihood-ratio statistic is for the "
            "redundant terms of the power-plus-state model against the true model, with its interquartile range, "
            "and the Wald columns give the number of replicates with |z| > 1.96 for at least one spurious power "
            "term and the share of all power terms with |z| > 1.96; a count k of n has binomial MC SE sqrt(p(1 - p)/n)).")
    rows = []
    for cn, c in d["cells"].items():
        a = an[cn]
        for crit, cnt in (("sel_bic", "sel_bic_counts"), ("sel_aic", "sel_aic_counts"),
                          ("sel_holdout", "sel_holdout_counts")):
            corr = c["correct_model"]
            if a[crit]["exact"] != c[cnt][corr] or a[crit]["nesting"] != c[cnt]["power_state"] or \
                    sum(a[crit].values()) != c["n_rep"]:
                ISSUES.append(f"discrim {cn} {crit}: analysis counts disagree with result counts")
        sel = lambda k: f"{a[k]['exact']} / {a[k]['nesting']} / {a[k]['wrong']}"
        q = a["LR_redundant_q"]
        w_any = a.get("wald_any_power_term_|z|>1.96")
        w_term = a.get("wald_|z|>1.96_per_term")
        rows.append([rev_label(exp, cn), c["n_rep"], sel("sel_bic"), sel("sel_aic"), sel("sel_holdout"),
                     f"{fs(a['LR_redundant_median'], 3)} ({fs(q[0], 4, 1)} to {fs(q[1], 4, 1)})", a["chi2_df"],
                     f"{round(w_any * c['n_rep'])}/{c['n_rep']}" if w_any is not None else "n/a",
                     fs(w_term, 2) if w_term is not None else "n/a"])
    DOC.append(table(["Condition", "Replicates", "BIC exact / nesting / wrong", "AIC exact / nesting / wrong",
                      "held-out exact / nesting / wrong", "redundant-term LR median (IQR)", "LR df",
                      "Wald any spurious power term", "Wald per power term"], rows))
    DOC.append("\nThe Wald columns are not applicable to the power-driven truth, where the redundant terms are the "
               "state terms.")



# ---------------------------------------------------------------- 5. relative calibration follow-ups (rev_relgain2/3)
RG23_MON = {"full": [0, 1, 2, 3], "ffnf_01": [0, 1], "ffnf_0": [0], "ff_only": [], "nfonly_0123": [0, 1, 2, 3],
            "grid_full": [0, 1, 2, 3]}   # monitored machines (NF node) by cell-name prefix, as in rev_relgain23_analysis
RG23_NET = {"full": "FF + NF at every machine", "ffnf_01": "FF + NF at machines 1, 2", "ffnf_0": "FF + NF at machine 1",
            "ff_only": "single FF node, no NF", "nfonly_0123": "NF at every machine, no FF (anchor NF at machine 1)"}
RG23_COND = {
    "ref": "defaults", "vnfa0.5": "assumed NF volume x0.5", "vnfa2": "assumed NF volume x2",
    "clock-2": "power/state clock offset -2 min", "clock+2": "power/state clock offset +2 min",
    "tracer0": "no tracer error", "betapm": "per-machine beta fitted (true beta common)",
    "cv0.3_common": "true beta CV 0.3 between machines, common beta fitted",
    "cv0.3_betapm": "true beta CV 0.3 between machines, per-machine beta fitted",
    "gain0.10": "unit gain SD 0.10", "gain0.05": "unit gain SD 0.05", "gain0.25": "unit gain SD 0.25",
    "gain0": "no unit gain error", "M8": "eight machines",
    "beta15": "beta 15 m3/min", "beta15_vnfa0.5": "beta 15 m3/min, assumed NF volume x0.5",
    "beta15_vnfa2": "beta 15 m3/min, assumed NF volume x2",
    "beta15_clock-2": "beta 15 m3/min, power/state clock offset -2 min",
    "beta15_clock+2": "beta 15 m3/min, power/state clock offset +2 min",
    "nl0.9": "saturating response, exponent 0.9 above 20 ug/m3",
    "nl0.8": "saturating response, exponent 0.8 above 20 ug/m3",
    "gaintrend0.025": "node gain drift SD 0.025 per week"}
RG23_GRID = {"ffassumed4_bff60": "four-cell far field fitted with four FF cells, beta_FF 60 m3/min",
             "ffassumed1_bff60": "four-cell far field fitted as one well-mixed far field, beta_FF 60 m3/min",
             "ffassumed1_bff20": "four-cell far field fitted as one well-mixed far field, beta_FF 20 m3/min"}


def rg23_label(cn):
    net, _, cond = cn.partition("__")
    if net == "grid_full":
        return f"one FF node + NF at every machine, {RG23_GRID[cond]}"
    c = RG23_COND[cond]
    return RG23_NET[net] if c == "defaults" else f"{RG23_NET[net]}, {c}"


def rg23_stats(exp, cn):
    """Unit-gain and relative-calibration statistics of one cell, recomputed from the raw estimates with the
    definitions of analysis/rev_relgain23_analysis.py and checked against results/rev_relgain23_analysis.json."""
    c = load(exp)["cells"][cn]
    net = cn.split("__")[0]
    out = {}
    for tag, raw in (("std", c["raw"]), ("rel", c["raw_rel"])):
        a = arrays(raw)
        for k in "ei":
            rel = a[k][0]
            out[f"{k}_{tag}"] = boot_kind(*a[k])
            spec = np.sqrt(((rel - rel.mean(1, keepdims=True)) ** 2).mean(0))
            out[f"{k}_{tag}_spec_mean"] = float(spec.mean())
        M = a["e"][0].shape[1]
        sh = np.array(c[f"share_{tag}_rel_rmse"], float)
        # every machine carries an NF node in these networks, whatever M (the summary JSON assumes M = 4)
        mon = list(range(M)) if net in ("full", "nfonly_0123", "grid_full") else RG23_MON[net]
        un = [m for m in range(M) if m not in mon]
        out[f"share_{tag}_mon"] = float(sh[mon].mean()) if mon else None
        out[f"share_{tag}_unmon"] = float(sh[un].mean()) if un else None
    out["M"] = M
    out["conv_std"], out["conv_rel"], out["n"] = c["summary"]["n_converged"], c["n_converged_rel"], c["n_rep"]
    pr = c["params_rel"]
    out["k_rel"] = pr["k"]["mean_est"] if "k" in pr else None
    bk = [k for k in pr if k == "beta" or (k.startswith("beta") and k[4:].isdigit())]
    out["beta_ratio"] = [pr[k]["median_est"] / pr[k]["true"] for k in bk]
    out["cov_e_std"], out["cov_e_rel"] = c["summary"]["mean_coverage_e"], c["summary_rel"]["mean_coverage_e"]
    if "anchor_informed_coverage_rel_log" in c:
        d = c["anchor_informed_coverage_rel_log"]
        out["covlog"] = {sg: float(np.mean([v for n, v in d[sg].items() if n[0] == "e"])) for sg in d}
        out["gr_cov"] = c["gain_ratio_coverage"][1:]
        out["gr_se"] = c["gain_ratio_median_se"][1:]
        out["gr_sd"] = c["gain_ratio_log_error_sd"][1:]
        out["logg_bound"] = c["n_logg_at_bound"]
    # cross-check against the summary JSON (3-decimal values)
    an = load("rev_relgain23_analysis").get(exp, {}).get(cn)
    if an is None:
        ISSUES.append(f"rev_relgain23_analysis: {exp}/{cn} missing")
        return out
    chk = []
    for tag in ("std", "rel"):
        for k in "ei":
            chk += [(f"{k}_{tag}_worst", an[f"{k}_{tag}_worst"], out[f"{k}_{tag}"]["worst_rmse"]),
                    (f"{k}_{tag}_mean", an[f"{k}_{tag}_mean"], out[f"{k}_{tag}"]["mean_rmse"]),
                    (f"{k}_{tag}_spec_mean", an[f"{k}_{tag}_spec_mean"], out[f"{k}_{tag}_spec_mean"])]
        for w in ("mon", "unmon") if out["M"] == 4 else ():
            chk.append((f"share_{tag}_{w}", an[f"share_{tag}_{w}"], out[f"share_{tag}_{w}"]))
    chk.append(("k_rel_mean", an["k_rel_mean"], out["k_rel"]))
    if len(out["beta_ratio"]) == 1:
        chk.append(("beta_rel_median_over_true", an["beta_rel_median_over_true"], out["beta_ratio"][0]))
    if "covlog" in out:
        chk += [(f"covlog {sg}", an["covlog"][sg], v) for sg, v in out["covlog"].items()]
        chk.append(("cov_rel_e_unaugmented", an["cov_rel_e_unaugmented"], out["cov_e_rel"]))
    for key, ref, v in chk:
        if (ref is None) != (v is None) or (v is not None and abs(ref - v) > 6e-4):
            ISSUES.append(f"rev_relgain23_analysis {exp}/{cn} {key}: stored {ref} vs recomputed {v}")
    if an["conv_std"] != out["conv_std"] or an["conv_rel"] != out["conv_rel"] or an["n"] != out["n"]:
        ISSUES.append(f"rev_relgain23_analysis {exp}/{cn}: n/conv mismatch")
    return out


def pair_vse(s, k, key):
    a, b = s[f"{k}_std"], s[f"{k}_rel"]
    return f"{vse(a[key], a[key + '_mcse'])} / {vse(b[key], b[key + '_mcse'])}"


def pair(a, b, sig=3):
    return f"{fs(a, sig) if a is not None else 'n/a'} / {fs(b, sig) if b is not None else 'n/a'}"


def rg23_row(cn, s):
    return [rg23_label(cn), f"{s['conv_std']}/{s['n']} / {s['conv_rel']}/{s['n']}",
            pair_vse(s, "e", "worst_rmse"), pair_vse(s, "e", "mean_rmse"),
            pair_vse(s, "i", "worst_rmse"), pair_vse(s, "i", "mean_rmse"),
            pair(s["e_std_spec_mean"], s["e_rel_spec_mean"]),
            pair(s["share_std_mon"], s["share_rel_mon"]), pair(s["share_std_unmon"], s["share_rel_unmon"]),
            fs(s["k_rel"], 3) if s["k_rel"] is not None else "n/a", beta_ratio_txt(s["beta_ratio"])]


def beta_ratio_txt(a):
    """Range with two fixed decimals (beta ratios, coverages)."""
    lo, hi = f"{min(a):.2f}", f"{max(a):.2f}"
    return lo if lo == hi else f"{lo} to {hi}"


RG23_HDR = ["Condition", "Conv., unit gain / relative", "worst relRMSE e, unit gain / relative",
            "mean relRMSE e, unit gain / relative", "worst relRMSE i, unit gain / relative",
            "mean relRMSE i, unit gain / relative", "mean machine-specific relRMSE e, unit gain / relative",
            "share relRMSE monitored, unit gain / relative", "share relRMSE unmonitored, unit gain / relative",
            "mean fitted k (/h), relative", "median beta / true beta, relative"]
RG23_COLS = ("Conv. counts fits meeting the convergence criterion, and all replicates are summarised; the "
             "machine-specific relRMSE is the RMSE of the deviation of a machine's relative error from the replicate "
             "mean over machines, averaged over machines; share relRMSE is the RMSE of a machine's emission share "
             "divided by its mean true share, averaged over the machines with (monitored) and without (unmonitored) "
             "an NF node, n/a where there are none; k is the loss rate (true 0.5 /h); beta is the NF-FF interzonal "
             "airflow, given as a range over machines where it is fitted per machine")


def do_relgain23():
    exp = "rev_relgain2"
    d = load(exp)
    D = d["defaults"]
    caption(f"Blind relative calibration crossed with NF-volume and clock errors, partial networks, tracer error, "
            f"per-machine and between-machine beta, unit gain SD and the number of machines; the unit-gain and "
            f"relative-calibration estimators are fitted to the same datasets ({mc_phrase(n_txt(exp))} for the "
            f"relRMSE columns; other columns are point values; unit gain SD {D['gain_sd']:g} and beta {D['beta']:g} "
            f"m3/min unless stated; each pair of values is unit gain / relative calibration. {RG23_COLS}. Coverage "
            f"for these conditions is not reported because the relative-calibration SEs of most cells omit the "
            f"gain-ratio uncertainty; coverage is given in the next table).")
    rows = [rg23_row(cn, rg23_stats(exp, cn)) for cn in d["cells"]]
    DOC.append(table(RG23_HDR, rows))

    exp = "rev_relgain3"
    d = load(exp)
    D = d["defaults"]
    sgs = ("0.05", "0.15", "0.25")
    caption(f"Blind relative calibration with the gain-ratio uncertainty included in the relative-calibration SEs: "
            f"unit gain SD, partial and NF-only networks, beta 15 m3/min with NF-volume and clock errors, a four-cell "
            f"far field, a saturating sensor response and node gain drift ({mc_phrase(n_txt(exp))} for the relRMSE "
            f"columns; other columns are point values; unit gain SD {D['gain_sd']:g} and beta {D['beta']:g} m3/min "
            f"unless stated; each pair of values is unit gain / relative calibration. {RG23_COLS}. Coverage columns "
            f"are means over machines of the coverage of nominal 95 % intervals for e_m: without augmentation, the "
            f"Wald intervals of each estimator; with augmentation, relative calibration with the log-scale interval "
            f"log e_m +/- 1.96 sqrt((SE/e_m)^2 + s_a^2) for an assumed anchor gain SD s_a, a non-positive estimate "
            f"counting as not covering; binomial MC SE at most 0.071 with the replicate as the unit. The gain-ratio "
            f"columns refer to the log gain of each non-anchor node relative to the anchor node and give ranges over "
            f"nodes: coverage of nominal 95 % Wald intervals, median SE reported by the estimator, and empirical SD "
            f"of the log gain-ratio error; log gain at bound counts replicates with a log gain estimate at its "
            f"bound).")
    rows = []
    for cn in d["cells"]:
        s = rg23_stats(exp, cn)
        rows.append(rg23_row(cn, s) +
                    [f"{s['cov_e_std']:.2f} / {s['cov_e_rel']:.2f}"] + [f"{s['covlog'][sg]:.2f}" for sg in sgs] +
                    [beta_ratio_txt(s["gr_cov"]), f"{rng_txt(s['gr_se'])} vs {rng_txt(s['gr_sd'])}",
                     f"{s['logg_bound']}/{s['n']}"])
    DOC.append(table(RG23_HDR + ["cov e without augmentation, unit gain / relative"] +
                     [f"cov e, relative, log-scale interval, assumed anchor SD {sg}" for sg in sgs] +
                     ["gain-ratio coverage", "gain-ratio median SE vs empirical SD", "log gain at bound"], rows))


def main():
    DOC.append("## Supplementary tables for the revision (generated)\n")
    DOC.append("All values were obtained from simulated data. Monte Carlo (MC) SEs are nonparametric bootstrap SEs over "
               f"replicates ({B} resamples): each resample redraws the replicates of a cell with replacement and "
               "recomputes the statistic. Paired contrasts resample the same replicate indices in both cells of one "
               "experiment, which share seeds. Absolute levels from different experiments come from different seed "
               "streams and are not paired.")
    tot = do_levels()
    do_v2_tables()
    do_machines_per_machine()
    do_partial_per_machine()
    DOC.append("\n### Revision experiments\n")
    DOC.append("Columns as in the result tables above; worst median relSE e is the worst-machine median relative SE "
               "of e_m.")
    do_rev_standard("rev_partial", False)
    do_rev_partial_mech()
    do_relgain()
    do_gainsens()
    do_rev_standard("rev_vnf", False)
    do_rev_standard("rev_scale", False)
    do_rev_standard("rev_logger", False)
    do_rev_standard("rev_combo", True, only_same_net=True)
    do_rev_standard("rev_ffsens", True)
    do_discrim()
    do_relgain23()
    text = "\n".join(DOC).replace("\n\n\n", "\n\n") + "\n"
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    print(f"wrote {OUT}: {NUM[0]} tables; {tot[0]} cells, {tot[1]} replicate fits")
    print(f"data issues: {len(ISSUES)}")
    for x in ISSUES:
        print("  ISSUE:", x)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
