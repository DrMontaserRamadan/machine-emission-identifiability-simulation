"""Write results/RESULTS_SUMMARY.md from results/*.json. All numbers are read from the JSON files."""
import json
import os

import config as C

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

CRIT = 0.25


def load(name):
    fp = os.path.join(RES, name + ".json")
    if not os.path.exists(fp):
        return None
    with open(fp, encoding="utf-8") as fh:
        return json.load(fh)


def span(v):
    if not v:
        return "[empty: no scanned value within 3.84]"
    if len(v) == 1:
        return f"narrower than the grid spacing (only the estimate {f3(v[0])} inside)"
    return f"[{f3(min(v))}, {f3(max(v))}]"


def f3(x):
    if x is None:
        return "n/a"
    if isinstance(x, str):
        return x
    if x != x:
        return "n/a"
    ax = abs(x)
    if ax == 0:
        return "0"
    if ax >= 1000 or ax < 0.001:
        return f"{x:.2e}"
    return f"{x:.3g}"


def g(cell, key):
    return cell["summary"].get(key)


def pmed(cell, name, key="median_rel_se"):
    p = cell["params"].get(name)
    return None if p is None else p.get(key)


COLS = [("max med. relSE e", lambda c: g(c, "max_median_rel_se_e")),
        ("max med. relSE i", lambda c: g(c, "max_median_rel_se_i")),
        ("med. relSE beta", lambda c: pmed(c, "beta")),
        ("med. relSE k", lambda c: pmed(c, "k")),
        ("max relRMSE e", lambda c: g(c, "max_rel_rmse_e")),
        ("max relRMSE i", lambda c: g(c, "max_rel_rmse_i")),
        ("max abs relbias e", lambda c: g(c, "max_abs_rel_bias_e")),
        ("mean cov95 e", lambda c: g(c, "mean_coverage_e")),
        ("mean cov95 i", lambda c: g(c, "mean_coverage_i")),
        ("frac params relSE<25%", lambda c: g(c, "frac_params_median_rel_se_lt_25")),
        ("reps all e relSE<25%", lambda c: g(c, "frac_reps_all_e_rel_se_lt_25")),
        ("reps all e err<25%", lambda c: g(c, "frac_reps_all_e_abs_rel_error_lt_25")),
        ("FIM cond", lambda c: (c.get("fim") or {}).get("cond")),
        ("n", lambda c: c.get("n_rep")),
        ("n conv", lambda c: c.get("n_converged")),
        ("frac beta at upper bound", lambda c: c["summary"].get("frac_beta_at_upper_bound")),
        ("conv-only max relRMSE e", lambda c: (c.get("summary_conv") or {}).get("max_rel_rmse_e")),
        ("conv-only mean cov95 e", lambda c: (c.get("summary_conv") or {}).get("mean_coverage_e"))]


def table(res):
    lines = ["| cell | " + " | ".join(h for h, _ in COLS) + " |",
             "|---|" + "---|" * len(COLS)]
    for cn, cell in res["cells"].items():
        lines.append(f"| {cn} | " + " | ".join(f3(fn(cell)) for _, fn in COLS) + " |")
    return "\n".join(lines)


def ident(cell, par):
    v = g(cell, f"max_median_rel_se_{par}")
    return v is not None and v < CRIT


def accurate(cell, par):
    v = g(cell, f"max_rel_rmse_{par}")
    return v is not None and v < CRIT


def extremes(res, key):
    items = [(cn, g(c, key)) for cn, c in res["cells"].items() if g(c, key) is not None]
    lo = min(items, key=lambda t: t[1])
    hi = max(items, key=lambda t: t[1])
    return lo, hi


def describe(res):
    out = []
    for par, lab in (("e", "power coefficients e_m"), ("i", "state coefficients i_m")):
        key = f"max_median_rel_se_{par}"
        lo, hi = extremes(res, key)
        n_id = [cn for cn, c in res["cells"].items() if ident(c, par)]
        n_acc = [cn for cn, c in res["cells"].items() if ident(c, par) and accurate(c, par)]
        out.append(f"- {lab}: worst-machine median relative SE ranged from {f3(lo[1])} ({lo[0]}) to "
                   f"{f3(hi[1])} ({hi[0]}). Cells with all {par}_m median relative SE < 25 %: "
                   f"{len(n_id)} of {len(res['cells'])} ({', '.join(n_id) if n_id else 'none'}). Of these, cells "
                   f"whose worst-machine relative RMSE (bias included) was also < 25 %: "
                   f"{', '.join(n_acc) if n_acc else 'none'}.")
    cov = [(cn, g(c, "mean_coverage_e")) for cn, c in res["cells"].items() if g(c, "mean_coverage_e") is not None]
    if cov:
        lo = min(cov, key=lambda t: t[1])
        hi = max(cov, key=lambda t: t[1])
        out.append(f"- Mean nominal 95 % CI coverage of e_m ranged from {f3(lo[1])} ({lo[0]}) to {f3(hi[1])} ({hi[0]}).")
    return "\n".join(out)


def threshold_rule(res, cell_of, levels, nets, label, unit=""):
    """For an ordered sweep: list at which levels each criterion holds."""
    rows = []
    for net in nets:
        for par in ("e", "i"):
            ok_id, ok_acc = [], []
            for x in levels:
                c = res["cells"].get(cell_of(net, x))
                if c is None:
                    continue
                if ident(c, par):
                    ok_id.append(x)
                    if accurate(c, par):
                        ok_acc.append(x)
            rows.append(f"  - {net}, {par}_m: precision criterion met at {label} = "
                        f"{', '.join(f3(v) for v in ok_id) if ok_id else 'no level tested'}{unit}; "
                        f"precision and accuracy criteria met at "
                        f"{', '.join(f3(v) for v in ok_acc) if ok_acc else 'no level tested'}{unit} "
                        f"(levels tested: {', '.join(f3(v) for v in levels)}).")
    return "\n".join(rows)


FIGS = dict(fim="fig01_fim_correlation", nodes="fig02_nodes", excitation="fig03_excitation",
            duration="fig04_duration", tracer="fig05_tracer", machines="fig06_machines",
            sensor="fig07a_noise_cv, fig07b_gain", beta="fig08_beta", logging="fig09_logging",
            species="fig10_species", discrimination="fig11_discrimination", profiles="fig12_profiles")


def code_hashes():
    import hashlib
    return {fn: hashlib.sha256(open(os.path.join(HERE, fn), "rb").read()).hexdigest()
            for fn in ("figures.py", "report.py", "compare_v1_v2.py")}


def main():
    if os.path.isdir(os.path.join(ROOT, "results_v1")):
        try:
            import compare_v1_v2
            compare_v1_v2.main()
        except Exception as exc:
            print("v1/v2 comparison failed:", repr(exc))
    L = []
    D = C.DEFAULTS
    L.append("# Results summary: identifiability of machine-level emission attribution (simulation only)\n")
    L.append("Every number below was produced by the simulator in `code/` and copied into this file by "
             "`code/report.py` from `results/*.json`. No field measurements are used anywhere. Figures are in "
             "`figures/` as 600 dpi PNG and PDF.\n")
    L.append("## Conventions\n")
    L.append(f"- Default design: M = {D['M']} machines, V = {D['V_total']:g} m3 hall with one well-mixed FF zone, "
             f"NF volumes {', '.join(f'{v:g}' for v in C.MACHINES['V_nf'][:D['M']])} m3, beta = {D['beta']:g} m3/min, "
             f"PM-like species with k_loss = {D['k_loss_h']:g} /h (estimated), {D['weeks']} weeks, "
             f"{D['logging_min']}-min logging, '{D['schedule']}' two-shift schedule with no planned excitation, "
             f"network '{D['network']}' (FF node plus an NF node at each machine), proportional noise CV "
             f"{D['noise_cv']:g} plus {D['noise_add']:g} ug/m3 floor (AR(1) phi {D['noise_phi']:g} per min), slow "
             f"hall-wide gain modulation SD {D['slow_gain_sd']:g} and slow additive error SD {D['slow_add_sd']:g} ug/m3 "
             f"(tau {D['slow_tau_min']:g} min), unit gain error SD {D['gain_sd']:g}, offsets SD {D['offset_sd']:g} ug/m3, "
             f"drift SD {D['drift_sd_per_week']:g} ug/m3/week, tracer error SD {D['tracer_err']:g}. Truth generator "
             f"'mixed' (E = e P + i s); fitted model power+state.")
    L.append("- 'relSE' = estimator-reported standard error divided by the true value (for beta: SE of log beta). "
             "'max med. relSE e' = largest, over machines, of the Monte Carlo median relative SE of e_m. "
             "'relRMSE' = RMSE of the estimates over replicates divided by the true value (includes bias). "
             "'cov95' = fraction of replicates whose Wald 95 % CI contains the true value. 'reps all e relSE<25%' = "
             "fraction of replicates in which every e_m had relative SE < 25 %. 'reps all e err<25%' = fraction of "
             "replicates in which every e_m was within 25 % of its true value. 'FIM cond' = condition number of the "
             "relative-scaled Fisher information of the interest block (e, i, beta, k) after Schur complement "
             "over nuisance terms, evaluated at the truth for replicate 0 (fast noise only).")
    shas = set()
    for n in ["checks", "fim", "nodes", "excitation", "duration", "logging", "sensor", "tracer", "beta", "species",
              "machines", "discrimination", "profiles", "coverage_check"]:  # clipping_check excluded (later code)
        r = load(n)
        if r and "code_sha256" in r:
            shas.add(tuple(sorted(r["code_sha256"].items())))
    if len(shas) == 1:
        L.append("- Code version: every results JSON carries the same SHA-256 for the computational modules: "
                 + ", ".join(f"{k} {v[:12]}" for k, v in next(iter(shas))) + ".")
    else:
        L.append(f"- Code version: WARNING, {len(shas)} different computational-code hashes across the JSON files.")
    L.append("- Figure and report scripts (read the JSON files only): " +
             ", ".join(f"{k} {v[:12]}" for k, v in code_hashes().items()) + ".")
    L.append("- Estimation: true multistart (fixed starts beta 2, 6, 20 m3/min paired with beta_ff 20, 60, 200 m3/min; "
             "k 0.3 /h); Gauss-Newton is run from every start and the lowest objective is kept. 'n conv' = replicates "
             "whose Gauss-Newton stopped on a small step or on no further descent (not on the iteration limit); "
             "the main columns use all replicates, the 'conv-only' columns only converged ones. 'frac beta at upper "
             "bound' = share of replicates with beta at the 300 m3/min search bound.")
    L.append("- Figures: main Figure 1 = Fig_main1_network_gain (a: networks, b-c: gain error SD); main Figure 2 = "
             "Fig_main2_excitation_duration (a-b: planned events, c-d: duration); main Figure 3 = "
             "Fig_main3_machines_tracer (a-b: machine count, c-d: tracer error). fig01-fig12 are supplementary.")
    L.append(f"- Identifiability criterion used in the design rules: precision = worst-machine median relSE < "
             f"{CRIT:.0%}; accuracy = worst-machine relRMSE < {CRIT:.0%}. The second criterion is affected by "
             "model misspecification (gain error, tracer error, slow sensor error, background approximation) "
             "that the reported SE does not include.\n")

    chk = load("checks")
    if chk:
        L.append("## Sanity checks (results/checks.json)\n")
        for k, v in chk["checks"].items():
            nums = {kk: vv for kk, vv in v.items() if kk.startswith(("max_rel", "mean_cov", "min_cov"))}
            L.append(f"- {k}: passed = {v['passed']}; " + "; ".join(f"{kk} = {f3(vv)}" for kk, vv in nums.items())
                     + (f"; binomial band {f3(v['binomial_band'][0])}-{f3(v['binomial_band'][1])}, n = {v['n_reps']}"
                        if "binomial_band" in v else ""))
        if "coverage_easy_full" in chk["checks"]:
            for cn in ("coverage_easy_full", "coverage_easy_ff_only_sync_exc8"):
                if cn in chk["checks"]:
                    cb = chk["checks"][cn]["coverage_by_param"]
                    L.append(f"  - {cn} per parameter: " + ", ".join(f"{k} {f3(v)}" for k, v in cb.items()))
        L.append(f"- all checks passed: {chk.get('all_passed')}\n")

    fim = load("fim")
    if fim:
        L.append("## (a) Fisher information and Cramer-Rao bounds (results/fim.json; figure fig01_fim_correlation)\n")
        L.append("Varied: network and schedule at default settings, one seeded dataset each.\n")
        for cn, c in fim["cells"].items():
            F = c["fim"]
            L.append(f"- {cn}: rank {F['rank']} of {F['n_interest']}, condition number {f3(F['cond'])}; CRB relative SE: "
                     + ", ".join(f"{n} {f3(v)}" for n, v in zip(F["names"], F["crb_rel_se"])))
            Cm = F["corr"]
            pairs = sorted(((abs(Cm[i][j]), F["names"][i], F["names"][j], Cm[i][j]) for i in range(len(Cm))
                            for j in range(i + 1, len(Cm))), reverse=True)[:3]
            L.append("  - largest |correlations|: " + ", ".join(f"{a}-{b} {f3(v)}" for _, a, b, v in pairs))
            L.append("  - within-machine corr(P_m, s_m): " + ", ".join(f3(v) for v in F["corr_P_s_within_machine"]))
        L.append("")

    sections = [("nodes", "(b) Node count and placement"), ("excitation", "(c) Schedule collinearity and planned excitation events"),
                ("duration", "(d) Campaign duration"), ("logging", "(e) Logging interval"),
                ("sensor", "(f) Sensor noise, gain, slow error, drift and steps"), ("tracer", "(g) Tracer (lambda) error"),
                ("beta", "(h) Interzonal airflow beta and NF volume"), ("species", "(i) Species and k_loss handling"),
                ("machines", "(l) Number of machines")]
    for name, title in sections:
        r = load(name)
        if not r:
            L.append(f"## {title}\n\nNot run.\n")
            continue
        L.append(f"## {title} (results/{name}.json; figure {FIGS[name]})\n")
        L.append(f"Varied: {r['description']} Replicates per cell: {r['n_rep_per_cell']}.\n")
        L.append(table(r) + "\n")
        L.append(describe(r) + "\n")
        if name == "excitation":
            for net in ("full", "ff_only"):
                ex = [(c, r["cells"][f"{net}__sync_exc{k}"]["summary"]) for c, k in
                      [(k, k) for k in (1, 2, 4, 8, 16)]]
                L.append(f"- {net}: planned events placed / requested per replicate (mean): " +
                         ", ".join(f"{k}/wk: {s['exc_placed_mean']:.1f}/{s['exc_requested_mean']:.1f}" for k, s in ex))
            L.append("")

    r = load("discrimination")
    if r:
        L.append("## (j) Model discrimination (results/discrimination.json; figure fig11_discrimination)\n")
        L.append(f"Varied: {r['description']} Replicates per cell: {r['n_rep_per_cell']}.\n")
        L.append("| cell | correct model | BIC acc. | AIC acc. | held-out acc. | BIC choices | held-out choices | "
                 "median held-out RMSE power / state / count / power_state |")
        L.append("|---|---|---|---|---|---|---|---|")
        for cn, c in r["cells"].items():
            L.append(f"| {cn} | {c['correct_model']} | {f3(c['sel_bic_accuracy'])} | {f3(c['sel_aic_accuracy'])} | "
                     f"{f3(c['sel_holdout_accuracy'])} | {c['sel_bic_counts']} | {c['sel_holdout_counts']} | "
                     + " / ".join(f3(c[f'median_holdout_rmse_{m}']) for m in ("power", "state", "count", "power_state"))
                     + " |")
        L.append("")

    r = load("profiles")
    if r:
        L.append("## (k) Profile likelihoods (results/profiles.json; figure fig12_profiles)\n")
        L.append(f"{r['description']}\n")
        for cn, c in r["cells"].items():
            p = c["profile"]
            fit = c["fit"]
            items = []
            for par in ("e1", "i1", "e2"):
                vals, dev = p[f"{par}_values"], p[f"{par}_profile_deviance"]
                inside = [v for v, d in zip(vals, dev) if d <= 3.841]
                closed = dev[0] > 3.841 and dev[-1] > 3.841
                tv = fit["true"][fit["names"].index(par)]
                items.append(f"{par}: 95 % profile interval {span(inside)} (true {f3(tv)}; "
                             f"{'closed' if closed else 'not closed'} within the scanned range {f3(vals[0])}-{f3(vals[-1])})")
            bd = p["beta_profile_deviance"]
            bg = p["beta_grid"]
            inside = [b for b, d in zip(bg, bd) if d <= 3.841]
            closed = bd[0] > 3.841 and bd[-1] > 3.841
            items.append(f"beta: profile set within deviance 3.84 spans {span(inside)} m3/min "
                         f"({'closed' if closed else 'not closed'} on grid {f3(bg[0])}-{f3(bg[-1])})")
            if "k_profile_deviance" in p:
                kd, kg = p["k_profile_deviance"], p["k_grid"]
                inside = [b for b, d in zip(kg, kd) if d <= 3.841]
                items.append(f"k: set within 3.84 spans {span(inside)} /h on grid "
                             f"{f3(kg[0])}-{f3(kg[-1])}")
            L.append(f"- {cn}: " + "; ".join(items))
        L.append("")

    cc = load("clipping_check")
    if cc:
        L.append("## Clipping sensitivity (results/clipping_check.json)\n")
        L.append(f"{cc['description']} Replicates per cell: {cc['n_rep_per_cell']}. This JSON was produced after "
                 "the main v2 sweeps with code that adds the optional mask (default off); its code hash therefore "
                 "differs from the other JSON files, and the default estimator path is unchanged.\n")
        L.append("| cell | max abs relbias e | max abs relbias i | max relRMSE e | max relRMSE i | mean cov95 e | "
                 "mean cov95 i | relbias beta | frac readings clipped | n conv |")
        L.append("|---|---|---|---|---|---|---|---|---|---|")
        for cn, c in cc["cells"].items():
            sm = c["summary"]
            L.append(f"| {cn} | {f3(sm['max_abs_rel_bias_e'])} | {f3(sm['max_abs_rel_bias_i'])} | "
                     f"{f3(sm['max_rel_rmse_e'])} | {f3(sm['max_rel_rmse_i'])} | {f3(sm['mean_coverage_e'])} | "
                     f"{f3(sm['mean_coverage_i'])} | {f3(c['params']['beta']['rel_bias'])} | "
                     f"{f3(sm.get('frac_readings_clipped_mean'))} | {c.get('n_converged')} |")
        L.append("")

    vv = load("v1_vs_v2")
    if vv:
        L.append("## v1 versus v2 (results/v1_vs_v2.json)\n")
        L.append("v1 = archived results_v1/ (start selection instead of multistart, truth-derived beta_ff start, "
                 "profiles from a different estimate.py); v2 = this run. Same seeds, so replicate r is the same "
                 "dataset in both. Paired-bootstrap SE of the difference (binomial SE for BIC accuracy); "
                 "|z| > 3 counted as larger than Monte Carlo error.\n")
        L.append("| experiment | cell | metric | v1 | v2 | v2 - v1 | SE of difference | z | beyond MC error |")
        L.append("|---|---|---|---|---|---|---|---|---|")
        for h in vv["headline"]:
            se = h.get("se_diff_paired", h.get("se_diff_binomial"))
            L.append(f"| {h['experiment']} | {h['cell']} | {h['metric']} | {f3(h['v1'])} | {f3(h['v2'])} | "
                     f"{f3(h['diff'])} | {f3(se)} | {f3(h['z'])} | {h['beyond_mc_error']} |")
        sc = vv["screen"]
        L.append(f"\nScreen of all Monte Carlo cells (worst-machine median relSE and relRMSE of e_m and i_m): "
                 f"{sc['n_beyond_mc_error']} of {sc['n_comparisons']} comparisons had |z| > 3"
                 + (": " + "; ".join(f"{d['experiment']}/{d['cell']} {d['metric']} {f3(d['v1'])} -> {f3(d['v2'])} "
                                     f"(z {f3(d['z'])})" for d in sc["flagged"]) if sc["flagged"] else "") + ".\n")

    # ---------------- design rules ----------------
    L.append("## Design rules (conditions under which per-machine attribution was or was not identifiable here)\n")
    L.append(f"Criteria as defined under Conventions (precision: worst-machine median relSE < {CRIT:.0%}; accuracy: "
             f"worst-machine relRMSE < {CRIT:.0%}). Each rule holds only for the simulated settings; all other "
             "factors at their defaults unless stated.\n")
    rules = [("nodes", None, None, None), ]
    r = load("nodes")
    if r:
        L.append("- Network (results/nodes.json):")
        for par in ("e", "i"):
            ok = [cn for cn, c in r["cells"].items() if ident(c, par)]
            okacc = [cn for cn, c in r["cells"].items() if ident(c, par) and accurate(c, par)]
            bad = [cn for cn, c in r["cells"].items() if not ident(c, par)]
            L.append(f"  - {par}_m precision met: {', '.join(ok) or 'none'}; not met: {', '.join(bad) or 'none'}; "
                     f"precision and accuracy met: {', '.join(okacc) or 'none'}.")
    specs = [("excitation", lambda n, x: f"{n}__sync_exc{x}", [0, 1, 2, 4, 8, 16],
              "planned off events per machine-week (strictly synchronous base schedule)", ""),
             ("duration", lambda n, x: f"{n}__w{x}", [1, 2, 4, 8, 12], "duration", " weeks"),
             ("tracer", lambda n, x: f"{n}__tr{x:g}", [0.0, 0.1, 0.2, 0.3, 0.4], "tracer error SD", ""),
             ("machines", lambda n, x: f"{n}__M{x}", [2, 3, 4, 6, 8], "M", ""),
             ("beta", lambda n, x: f"{n}__beta{x:g}", [0.5, 1.5, 3.5, 8.0, 19.0], "beta", " m3/min"),
             ("sensor", lambda n, x: f"{n}__cv{x:g}", [0.03, 0.07, 0.10, 0.15, 0.25], "noise CV", ""),
             ("sensor", lambda n, x: f"{n}__gain{x:g}", [0.0, 0.05, 0.15, 0.25], "gain error SD", ""),
             ("logging", lambda n, x: f"{n}__log{x}", [1, 5], "logging interval", " min")]
    for name, cell_of, levels, label, unit in specs:
        r = load(name)
        if r:
            L.append(f"- {label} (results/{name}.json):")
            L.append(threshold_rule(r, cell_of, levels, ("full", "ff_only"), label, unit))
    r = load("excitation")
    if r:
        L.append("- Other schedules (results/excitation.json): " + "; ".join(
            f"{cn}: e precision {'met' if ident(c, 'e') else 'not met'}, i precision {'met' if ident(c, 'i') else 'not met'}"
            for cn, c in r["cells"].items() if "realistic" in cn or "staggered" in cn))
    r = load("species")
    if r:
        L.append("- Species / k handling (results/species.json): " + "; ".join(
            f"{cn}: e precision {'met' if ident(c, 'e') else 'not met'}, accuracy {'met' if accurate(c, 'e') else 'not met'}"
            for cn, c in r["cells"].items()))
    r = load("discrimination")
    if r:
        L.append("- Model discrimination (results/discrimination.json): BIC selection accuracy " + "; ".join(
            f"{cn} {f3(c['sel_bic_accuracy'])}" for cn, c in r["cells"].items()) + ".")
    L.append("")

    L.append("## Assumptions and what the simulator does not capture\n")
    L.append("- Each zone is perfectly mixed. Real near fields have gradients within the zone, and the NF node's "
             "position relative to the source matters; the simulator has one concentration per NF zone.")
    L.append("- Air-change rate lambda is uniform over the hall and takes one of four regime values set by door and "
             "extractor state; spatially varying ventilation, short-circuiting and directional flows are absent. "
             "Tracer error is modelled as an independent relative error per regime.")
    L.append("- Interzonal exchange beta is constant in time (except the per-machine heterogeneity cells); in "
             "reality it depends on local air speed, which changes with machine fans, doors and extractor operation.")
    L.append("- Sensor response is linear in mass concentration (gain x concentration) with no cross-sensitivity, "
             "no saturation and no size-dependent or humidity-dependent non-linear response; humidity is represented "
             "only by a slow hall-wide multiplicative modulation. Aerosol-type dependence is represented only by a "
             "constant per-machine response factor (aerosol0.2 cells).")
    L.append("- Emission is exactly linear in power, state and part count, with one constant coefficient per "
             "machine and term; emission factors do not change with material, tool wear or process step.")
    L.append("- Loss rate k_loss is first order and identical in all zones; for PM2.5 mass a single first-order "
             "coefficient is a simplification.")
    L.append("- Background enters only with supply air, uniformly, as a slow random walk; there are no other "
             "unmetered indoor sources (forklifts, cleaning, adjacent halls).")
    L.append("- Power, state and production counts are known exactly at 1-min resolution and are time-aligned "
             "with the sensors (no clock offsets, no metering error).")
    L.append("- Design assumptions without a literature source (marked in code/config.py): hall volume "
             f"{D['V_total']:g} m3, FF cell exchange {D['beta_ff']:g} m3/min (grid variant), background step "
             f"{D['bg_step_sd']:g} ug/m3 per h, quantisation {D['quant']:g} ug/m3, NF volumes, drift rates, step "
             "offsets, slow error amplitudes and time constant, emission factors, machine powers and schedules, and "
             "the CO2-like NDIR error preset (datasheet-level).")
    L.append("- The FIM uses fast sensor noise only and the true lambda; it is a lower bound on uncertainty for the "
             "estimator, whose reported SEs in turn do not include gain error, tracer error, slow error, drift or "
             "background-basis misfit.")
    L.append("")
    tot = 0.0
    for n in ["checks", "fim", "nodes", "excitation", "duration", "logging", "sensor", "tracer", "beta", "species",
              "machines", "discrimination", "profiles", "coverage_check"]:
        r = load(n)
        if r and "runtime_s_this_invocation" in r:
            tot += r["runtime_s_this_invocation"]
    L.append(f"Wall time recorded in the JSON files of the last invocation of each experiment: {f3(tot)} s "
             "(cached cells are not re-timed).\n")
    with open(os.path.join(RES, "RESULTS_SUMMARY.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))


if __name__ == "__main__":
    main()
