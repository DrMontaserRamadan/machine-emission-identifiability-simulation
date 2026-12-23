"""Design sweeps, Monte Carlo identifiability, model discrimination, profiles and sanity checks.

Each experiment writes results/<name>.json. Completed cells are checkpointed in
results/_partial/<name>/<cell>.json so an interrupted run resumes where it stopped.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import hashlib
import json
import platform
import sys
import time
import zlib
from multiprocessing import Pool

import numpy as np

import config as C
import estimate as est
import simulate as sim

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(os.path.dirname(HERE), "results")
PARTIAL = os.path.join(RESULTS, "_partial_v2")  # v2 checkpoints (v1 checkpoints archived in results_v1/)
N_PROC = int(os.environ.get("MEI_NPROC", min(12, os.cpu_count() or 1)))  # MEI_NPROC lowers memory use


# --------------------------------------------------------------------------------------------
# bookkeeping
# --------------------------------------------------------------------------------------------
COMPUTE_MODULES = ("config.py", "simulate.py", "estimate.py", "experiments.py", "run_all.py")


def code_version():
    """SHA-256 of the modules that produce the numbers (figures.py/report.py only read the JSON files;
    their hashes are recorded in RESULTS_SUMMARY.md)."""
    out = {}
    for fn in COMPUTE_MODULES:
        if True:
            with open(os.path.join(HERE, fn), "rb") as fh:
                out[fn] = hashlib.sha256(fh.read()).hexdigest()
    return out


def env_info():
    import scipy
    info = dict(python=sys.version.split()[0], numpy=np.__version__, scipy=scipy.__version__,
                platform=platform.platform(), n_processes=N_PROC, numba=sim.HAVE_NUMBA)
    return info


def jsonable(o):
    if isinstance(o, dict):
        return {str(k): jsonable(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [jsonable(v) for v in o]
    if isinstance(o, np.ndarray):
        return jsonable(o.tolist())
    if isinstance(o, (np.floating, float)):
        v = float(o)
        return v if np.isfinite(v) else (None if np.isnan(v) else ("inf" if v > 0 else "-inf"))
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def write_json(path, obj):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(jsonable(obj), fh, indent=1)
    os.replace(tmp, path)


def seed_for(exp, rep):
    """Replicate seed: identical across the cells of one experiment (common random numbers)."""
    return [C.BASE_SEED, zlib.crc32(exp.encode()), rep]


# --------------------------------------------------------------------------------------------
# truth lookup and per-replicate fit
# --------------------------------------------------------------------------------------------
def true_value(name, cfg, ds):
    tp = ds["truth"]
    if name[0] in "eic" and name[1:].isdigit():
        return float(tp[name[0]][int(name[1:]) - 1])
    if name == "logbeta":
        return float(np.log(np.mean(ds["beta_vec"])))
    if name.startswith("logbeta") and name[7:].isdigit():
        return float(np.log(ds["beta_vec"][int(name[7:]) - 1]))
    if name == "k":
        return float(cfg["k_loss_h"])
    if name == "logbeta_ff":
        return float(np.log(cfg["beta_ff"]))
    raise KeyError(name)


def task_fit(args):
    exp, cell, cfg, rep, want_fim = args
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    t = time.time()
    prob = est.Problem(cfg, ds)
    fr = est.fit(prob)
    dt = time.time() - t
    out = dict(cell=cell, rep=rep, names=fr["names"], est=fr["est"], se=fr["se"],
               true=[true_value(n, cfg, ds) for n in fr["names"]], converged=fr["converged"],
               nfev=fr["nfev"], fit_s=dt, stop=fr["stop"], n_starts=fr["n_starts"],
               start_spread=fr["start_spread"], phi=fr["phi"], sigma2=fr["sigma2"],
               exc_placed=ds["sched"]["exc_placed"], exc_requested=ds["sched"]["exc_requested"],
               frac_clipped=ds["sens"]["frac_clipped"])
    if want_fim:
        try:
            out["fim"] = est.fim_at_truth(cfg, ds)
        except Exception as exc:  # recorded, not hidden
            out["fim"] = dict(error=repr(exc))
    return out


GAIN_DELTA = 0.01  # relative scaling of one node's readings for the gain-sensitivity refits


def task_fit_gainsens(args):
    """Fit, then refit with each node's readings scaled by (1 + GAIN_DELTA) to get d(theta_hat)/d(g_j).
    Because node j reads y_j = g_j * C_j + ..., scaling y_j is the same as perturbing g_j, so
    D[j] = (theta(delta) - theta) / delta is the sensitivity of the estimates to that node's gain.
    A calibration-informed covariance is Sigma + sigma_g^2 * sum_j D_j D_j^T (sigma_g: residual relative
    gain SD after calibration, here the simulated gain_sd)."""
    exp, cell, cfg, rep, want_fim = args
    out = task_fit((exp, cell, cfg, rep, want_fim))
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    prob = est.Problem(cfg, ds)
    fr = est.fit(prob)
    base = np.asarray(fr["est"], float)
    assert np.allclose(base, out["est"], rtol=0, atol=0), "base refit differs from task_fit"
    D = []
    for j in range(ds["y"].shape[0]):
        ds2 = dict(ds)
        y2 = ds["y"].copy()
        y2[j] = y2[j] * (1.0 + GAIN_DELTA)
        ds2["y"] = y2
        fr2 = est.fit(est.Problem(cfg, ds2))
        D.append(((np.asarray(fr2["est"], float) - base) / GAIN_DELTA).tolist())
    out["gain_sens"] = D
    out["cov"] = np.asarray(fr["cov"]).tolist()
    out["sensor_names"] = list(ds["names"])
    return out


def summarize_gainsens(reps):
    """Standard summary plus coverage of calibration-informed intervals for several assumed sigma_g."""
    out = summarize_fits(reps)
    names = reps[0]["names"]
    E = np.array([r["est"] for r in reps], float)
    S = np.array([r["se"] for r in reps], float)
    Tv = np.array([r["true"] for r in reps], float)
    aug = {}
    for sg in (0.05, 0.10, 0.15, 0.20, 0.25, 0.30):
        Sa = np.array([np.sqrt(np.asarray(r["se"]) ** 2 + sg ** 2 * np.sum(np.asarray(r["gain_sens"]) ** 2, axis=0))
                       for r in reps])
        cov = np.abs(E - Tv) <= 1.96 * Sa
        aug[f"{sg:g}"] = dict(coverage_by_param={n: float(cov[:, j].mean()) for j, n in enumerate(names)},
                              median_rel_se_aug={n: float(np.median(Sa[:, j] / np.abs(Tv[:, j])))
                                                 for j, n in enumerate(names) if not n.startswith("logbeta")})
    out["calibration_informed"] = aug
    out["gain_delta"] = GAIN_DELTA
    return out


MODELS = ["power", "state", "count", "power_state"]
CORRECT = dict(power="power", state="state", count="count", mixed="power_state")


def task_discrim(args):
    exp, cell, cfg, rep, _ = args
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    t = time.time()
    prob_ref = est.Problem(cfg, ds, model="power_state")
    ref = est.fit(prob_ref)
    phi = ref["phi"]
    Tl = prob_ref.Tlog
    n_days = Tl * cfg["logging_min"] / 1440.0
    split = int(round((1 - cfg["holdout_frac"]) * n_days) * 1440 / cfg["logging_min"])
    tt = np.arange(Tl)
    train, test = tt < split, tt >= split
    res = {}
    for m in MODELS:
        prob = est.Problem(cfg, ds, model=m)
        fr = est.fit(prob, noise_fixed=(phi, ref["weights"]))
        frt = est.fit(prob, mask=train, noise_fixed=(phi, ref["weights"]))
        res[m] = dict(bic=fr["bic"], aic=fr["aic"], rss=fr["rss"], p=fr["p"],
                      holdout_rmse=est.holdout_rmse(prob, frt, test))
    sel_bic = min(MODELS, key=lambda m: res[m]["bic"])
    sel_aic = min(MODELS, key=lambda m: res[m]["aic"])
    sel_ho = min(MODELS, key=lambda m: res[m]["holdout_rmse"])
    return dict(cell=cell, rep=rep, models=res, sel_bic=sel_bic, sel_aic=sel_aic, sel_holdout=sel_ho,
                correct=CORRECT[cfg["truth"]], fit_s=time.time() - t)


# --------------------------------------------------------------------------------------------
# summaries
# --------------------------------------------------------------------------------------------
def _summarize_core(reps):
    names = reps[0]["names"]
    E = np.array([r["est"] for r in reps], float)
    S = np.array([r["se"] for r in reps], float)
    Tv = np.array([r["true"] for r in reps], float)
    conv = np.array([r["converged"] for r in reps])
    params = {}
    interest_relse = []
    for j, n in enumerate(names):
        e, s, tv = E[:, j], S[:, j], Tv[:, j]
        if n.startswith("logbeta"):
            key = n[3:]  # beta, beta1.., beta_ff
            rel_se = s
            cover = np.abs(e - tv) <= 1.96 * s
            eb, tb = np.exp(e), np.exp(tv)
            bias = np.mean(eb - tb)
            rmse = np.sqrt(np.mean((eb - tb) ** 2))
            denom = np.mean(tb)
            lo_b, hi_b = np.log(0.2), np.log(300.0)
            d = dict(true=float(np.mean(tb)), mean_est=float(np.mean(eb)), median_est=float(np.median(eb)),
                     frac_at_upper_bound=float(np.mean(e >= hi_b - 1e-3)),
                     frac_at_lower_bound=float(np.mean(e <= lo_b + 1e-3)),
                     bias=bias, rel_bias=bias / denom, rmse=rmse, rel_rmse=rmse / denom,
                     emp_sd_log=float(np.std(e, ddof=1)), median_se_log=float(np.median(s)),
                     median_rel_se=float(np.median(rel_se)), coverage95=float(np.mean(cover)),
                     frac_rel_se_lt_25=float(np.mean(rel_se < 0.25)), scale="log")
        else:
            key = n
            denom = np.abs(tv).mean()
            rel_se = s / np.abs(tv) if denom > 0 else np.full_like(s, np.nan)
            cover = np.abs(e - tv) <= 1.96 * s
            bias = np.mean(e - tv)
            rmse = np.sqrt(np.mean((e - tv) ** 2))
            d = dict(true=float(np.mean(tv)), mean_est=float(np.mean(e)), median_est=float(np.median(e)),
                     frac_at_upper_bound=float(np.mean(e >= 5.0 - 1e-4)) if n == "k" else None,
                     frac_at_lower_bound=float(np.mean(e <= 1e-4)) if n == "k" else None,
                     bias=bias, rel_bias=(bias / denom) if denom > 0 else None, rmse=rmse,
                     rel_rmse=(rmse / denom) if denom > 0 else None, emp_sd=float(np.std(e, ddof=1)),
                     median_se=float(np.median(s)),
                     median_rel_se=float(np.median(rel_se)) if denom > 0 else None,
                     coverage95=float(np.mean(cover)),
                     frac_rel_se_lt_25=float(np.mean(rel_se < 0.25)) if denom > 0 else None,
                     scale="linear")
        params[key] = d
        if d["median_rel_se"] is not None:
            interest_relse.append((key, rel_se))
    keys = [k for k, _ in interest_relse]
    R = np.array([r for _, r in interest_relse]).T  # reps x params
    e_keys = [k for k in keys if k[0] == "e" and k[1:].isdigit()]
    i_keys = [k for k in keys if k[0] == "i" and k[1:].isdigit()]
    c_keys = [k for k in keys if k[0] == "c" and k[1:].isdigit()]

    def frac_all(ks):
        if not ks:
            return None
        idx = [keys.index(k) for k in ks]
        return float(np.mean(np.all(R[:, idx] < 0.25, axis=1)))

    def frac_err(ks):
        if not ks:
            return None
        idx = [names.index(k) for k in ks]
        rel = np.abs(E[:, idx] - Tv[:, idx]) / np.abs(Tv[:, idx])
        return float(np.mean(np.all(rel < 0.25, axis=1)))

    summ = dict(
        n_reps=len(reps), n_converged=int(conv.sum()),
        frac_params_median_rel_se_lt_25=float(np.mean([params[k]["median_rel_se"] < 0.25 for k in keys])),
        mean_frac_params_rel_se_lt_25=float(np.mean(R < 0.25)),
        frac_reps_all_e_rel_se_lt_25=frac_all(e_keys),
        frac_reps_all_i_rel_se_lt_25=frac_all(i_keys),
        frac_reps_all_emission_rel_se_lt_25=frac_all(e_keys + i_keys + c_keys),
        frac_reps_all_params_rel_se_lt_25=frac_all(keys),
        frac_reps_all_e_abs_rel_error_lt_25=frac_err(e_keys),
        frac_reps_all_i_abs_rel_error_lt_25=frac_err(i_keys),
        max_median_rel_se_e=max([params[k]["median_rel_se"] for k in e_keys]) if e_keys else None,
        max_median_rel_se_i=max([params[k]["median_rel_se"] for k in i_keys]) if i_keys else None,
        mean_coverage_e=float(np.mean([params[k]["coverage95"] for k in e_keys])) if e_keys else None,
        mean_coverage_i=float(np.mean([params[k]["coverage95"] for k in i_keys])) if i_keys else None,
        max_abs_rel_bias_e=max([abs(params[k]["rel_bias"]) for k in e_keys]) if e_keys else None,
        max_abs_rel_bias_i=max([abs(params[k]["rel_bias"]) for k in i_keys]) if i_keys else None,
        max_rel_rmse_e=max([params[k]["rel_rmse"] for k in e_keys]) if e_keys else None,
        max_rel_rmse_i=max([params[k]["rel_rmse"] for k in i_keys]) if i_keys else None,
        mean_fit_s=float(np.mean([r["fit_s"] for r in reps])),
        frac_beta_at_upper_bound=(params["beta"]["frac_at_upper_bound"] if "beta" in params else None),
        frac_beta_at_lower_bound=(params["beta"]["frac_at_lower_bound"] if "beta" in params else None),
        mean_phi=float(np.mean([np.mean(r["phi"]) for r in reps])),
        exc_placed_mean=float(np.mean([r["exc_placed"] for r in reps])),
        frac_readings_clipped_mean=float(np.mean([r.get("frac_clipped", 0.0) for r in reps])),
        exc_requested_mean=float(np.mean([r["exc_requested"] for r in reps])),
    )
    raw = dict(names=names, est=E, se=S, true=Tv[0], converged=conv)
    return dict(summary=summ, params=params, raw=raw)


def summarize_fits(reps):
    """All-replicate summary (keys summary/params) plus converged-only summary (summary_conv/params_conv)."""
    out = _summarize_core(reps)
    stops = [r.get("stop", "n/a") for r in reps]
    out["summary"]["stop_reason_counts"] = {k: stops.count(k) for k in sorted(set(stops))}
    out["summary"]["mean_n_starts"] = float(np.mean([r.get("n_starts", 1) for r in reps]))
    out["summary"]["frac_reps_start_spread_gt_0.05"] = float(np.mean([r.get("start_spread", 0.0) > 0.05
                                                                       for r in reps]))
    conv = [r for r in reps if r["converged"]]
    out["n_converged"] = len(conv)
    if len(conv) >= 2:
        c = _summarize_core(conv)
        out["summary_conv"], out["params_conv"] = c["summary"], c["params"]
    else:
        out["summary_conv"], out["params_conv"] = None, None
    return out


def summarize_discrim(reps):
    n = len(reps)
    out = dict(n_reps=n, correct_model=reps[0]["correct"])
    for crit in ("sel_bic", "sel_aic", "sel_holdout"):
        counts = {m: int(sum(r[crit] == m for r in reps)) for m in MODELS}
        out[crit + "_counts"] = counts
        out[crit + "_accuracy"] = counts[reps[0]["correct"]] / n
    for m in MODELS:
        out[f"median_holdout_rmse_{m}"] = float(np.median([r["models"][m]["holdout_rmse"] for r in reps]))
        out[f"median_dbic_{m}"] = float(np.median([r["models"][m]["bic"] - min(r["models"][q]["bic"]
                                                                                 for q in MODELS)
                                                   for r in reps]))
    out["mean_fit_s"] = float(np.mean([r["fit_s"] for r in reps]))
    return out


# --------------------------------------------------------------------------------------------
# runner
# --------------------------------------------------------------------------------------------
def run_experiment(name, cells, n_rep, task=task_fit, summarize=summarize_fits, description="",
                   pool=None, fim=True):
    """cells: list of (cell_name, overrides dict)."""
    t0 = time.time()
    pdir = os.path.join(PARTIAL, name)
    os.makedirs(pdir, exist_ok=True)
    done, todo = {}, []
    for cname, over in cells:
        fp = os.path.join(pdir, cname + ".json")
        if os.path.exists(fp):
            with open(fp, encoding="utf-8") as fh:
                done[cname] = json.load(fh)
        else:
            cfg = C.make_cfg(**over)
            todo += [(name, cname, cfg, r, fim and r == 0) for r in range(n_rep)]
    print(f"[{name}] {len(done)} cells cached, {len(todo)} tasks to run", flush=True)
    bucket = {}
    over_of = dict(cells)
    if todo:
        own = pool is None
        pool = pool or Pool(N_PROC)
        try:
            for res in pool.imap_unordered(task, todo, chunksize=1):
                bucket.setdefault(res["cell"], []).append(res)
                if len(bucket[res["cell"]]) == n_rep:
                    reps = sorted(bucket.pop(res["cell"]), key=lambda r: r["rep"])
                    cname = res["cell"]
                    cell = dict(overrides=over_of[cname], cfg=C.make_cfg(**over_of[cname]),
                                n_rep=n_rep, seeds=[seed_for(name, r) for r in range(n_rep)])
                    cell.update(summarize(reps))
                    if "fim" in reps[0]:
                        cell["fim"] = reps[0]["fim"]
                    write_json(os.path.join(pdir, cname + ".json"), cell)
                    done[cname] = jsonable(cell)
                    ncv = cell.get("n_converged", "n/a")
                    print(f"  [{name}] cell {cname} done ({time.time() - t0:.0f} s); n_converged = {ncv}/{n_rep}",
                          flush=True)
        finally:
            if own:
                pool.close()
                pool.join()
    out = dict(experiment=name, description=description, n_rep_per_cell=n_rep,
               base_seed=C.BASE_SEED, seed_rule="SeedSequence([BASE_SEED, crc32(experiment), rep]); "
               "spawned into 6 streams: schedule, background, beta, sensor, tracer, aerosol",
               defaults=C.DEFAULTS, code_sha256=code_version(), env=env_info(),
               runtime_s_this_invocation=time.time() - t0,
               cells={cn: done[cn] for cn, _ in cells})
    write_json(os.path.join(RESULTS, name + ".json"), out)
    return out


NETS2 = ["full", "ff_only"]


def exp_nodes(pool=None):
    cells = [(n, dict(network=n)) for n in C.SWEEPS["nodes"]]
    cells += [(n, dict(network=n, n_ff=4)) for n in C.SWEEPS["nodes_grid"]]
    return run_experiment("nodes", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Node count and placement. Single well-mixed FF (first 7) and 2x2 FF grid "
                                      "(machine m in cell m mod 4; beta_ff estimated).")


def exp_excitation(pool=None):
    cells = [(f"{net}__{s}_exc{k}", dict(network=net, schedule=s, n_exc_per_week=k))
             for net in NETS2 for s, k in C.SWEEPS["excitation"]]
    return run_experiment("excitation", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Schedule collinearity (sync/realistic/staggered) and number of planned "
                                      "30-min off events per machine per week.")


def exp_duration(pool=None):
    cells = [(f"{net}__w{w}", dict(network=net, weeks=w)) for net in NETS2 for w in C.SWEEPS["weeks"]]
    return run_experiment("duration", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Campaign duration in weeks.")


def exp_logging(pool=None):
    cells = [(f"{net}__log{f}", dict(network=net, logging_min=f)) for net in NETS2 for f in C.SWEEPS["logging"]]
    return run_experiment("logging", cells, C.N_REP_SECONDARY, pool=pool,
                          description="Logging interval (block averages of 1-min samples).")


def exp_sensor(pool=None):
    cells = [(f"{net}__cv{v:g}", dict(network=net, noise_cv=v)) for net in NETS2 for v in C.SWEEPS["noise_cv"]]
    cells += [(f"{net}__gain{v:g}", dict(network=net, gain_sd=v)) for net in NETS2 for v in C.SWEEPS["gain_sd"]]
    cells += [(f"{net}__slow{v:g}x", dict(network=net, slow_gain_sd=0.05 * v, slow_add_sd=1.0 * v))
              for net in NETS2 for v in (0, 2)]
    cells += [(f"{net}__aerosol0.2", dict(network=net, aerosol_gain_sd=0.2)) for net in NETS2]
    cells += [(f"full__drift{v:g}_est{int(d)}", dict(network="full", drift_sd_per_week=v, est_drift=d))
              for v in C.SWEEPS["drift"] for d in (False, True)]
    cells += [(f"{net}__steps0.5", dict(network=net, step_rate_per_week=0.5)) for net in NETS2]
    cells += [(f"{net}__noclip", dict(network=net, clip_zero=False)) for net in NETS2]
    return run_experiment("sensor", cells, C.N_REP_SECONDARY, pool=pool,
                          description="Sensor error model: proportional noise CV; unit gain error SD; slow error "
                                      "components off (0x) or doubled (2x) relative to default; per-machine aerosol "
                                      "response factor SD 0.2; linear drift with/without drift terms in the "
                                      "estimator; random step offsets (0.5 per sensor-week, SD 3 ug/m3); no clipping at zero.")


def exp_tracer(pool=None):
    cells = [(f"{net}__tr{v:g}", dict(network=net, tracer_err=v)) for net in NETS2 for v in C.SWEEPS["tracer_err"]]
    return run_experiment("tracer", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Relative SD of the per-regime air-change rate error from tracer decays.")


def exp_beta(pool=None):
    cells = [(f"{net}__beta{v:g}", dict(network=net, beta=v)) for net in NETS2 for v in C.SWEEPS["beta"]]
    cells += [(f"{net}__vnf{v:g}x", dict(network=net, V_nf_scale=v)) for net in NETS2
              for v in C.SWEEPS["V_nf_scale"] if v != 1.0]
    cells += [("full__betacv0.3_common", dict(network="full", beta_cv=0.3)),
              ("full__betacv0.3_permachine", dict(network="full", beta_cv=0.3, est_beta="per_machine"))]
    return run_experiment("beta", cells, C.N_REP_SECONDARY, pool=pool,
                          description="NF-FF interzonal airflow beta; heterogeneous per-machine beta (CV 0.3) fitted "
                                      "with a common beta or with per-machine betas.")


def exp_species(pool=None):
    base = [("co2_ndir_kknown", dict(species="CO2", est_k=False)),
            ("co2_ndir_kest", dict(species="CO2", est_k=True)),
            ("conservative_pmnoise_kknown", dict(k_loss_h=0.0, est_k=False)),
            ("pm0.5_kknown", dict(k_loss_h=0.5, est_k=False)),
            ("pm0.5_kest", dict(k_loss_h=0.5, est_k=True)),
            ("pm0.1_kest", dict(k_loss_h=0.1, est_k=True)),
            ("pm1.0_kest", dict(k_loss_h=1.0, est_k=True)),
            ("pm0.5_kassumed0.25", dict(k_loss_h=0.5, est_k=False, k_known_value=0.25))]
    cells = [(f"{net}__{n}", dict(network=net, **o)) for net in NETS2 for n, o in base]
    return run_experiment("species", cells, C.N_REP_SECONDARY, pool=pool,
                          description="CO2-like species with NDIR-style error model (ppm; datasheet-level design "
                                      "assumption; emission numbers read as ppm*m3/min), a conservative species with "
                                      "the PM error model (isolates k), and PM-like species with k known, estimated, "
                                      "or assumed at a wrong value.")


def exp_machines(pool=None):
    cells = [(f"{net}__M{m}", dict(network=net, M=m)) for net in NETS2 for m in C.SWEEPS["M"]]
    return run_experiment("machines", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Number of machines M (first M entries of the machine table).")


def exp_discrimination(pool=None):
    cells = [(f"{net}__truth_{t}", dict(network=net, truth=t)) for net in NETS2
             for t in ("power", "state", "count", "mixed")]
    return run_experiment("discrimination", cells, C.N_REP_SECONDARY, task=task_discrim,
                          summarize=summarize_discrim, pool=pool, fim=False,
                          description="Model discrimination: power-only, state-only, count-only and power+state "
                                      "models fitted to data from each truth generator; selection by BIC, AIC "
                                      "and held-out error (last 25 % of days, nuisance re-fitted).")


def task_profile(args):
    exp, cell, cfg, rep, _ = args
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    prob = est.Problem(cfg, ds)
    fr = est.fit(prob)
    kg = np.linspace(0.0, 1.5, 16) if prob.est_k else None
    pr = est.profile(prob, fr, np.geomspace(0.5, 100.0, 41), kg, params=("e1", "i1", "e2"))
    return dict(cell=cell, rep=rep, fit=dict(names=fr["names"], est=fr["est"], se=fr["se"],
                                             true=[true_value(n, cfg, ds) for n in fr["names"]]),
                profile=pr, chi2_95=3.841)


def exp_profiles(pool=None):
    cells = [("full__realistic", dict(network="full")),
             ("ff_only__realistic", dict(network="ff_only")),
             ("ff_only__sync_exc0", dict(network="ff_only", schedule="sync", n_exc_per_week=0)),
             ("ff_only__sync_exc8", dict(network="ff_only", schedule="sync", n_exc_per_week=8))]
    return run_experiment("profiles", cells, 1, task=task_profile, summarize=lambda reps: reps[0],
                          pool=pool, fim=False,
                          description="Profile likelihood (deviance = n log(RSS/RSS_min)) for e1, i1, e2, beta "
                                      "and k on one seeded dataset per cell; 95 % threshold chi2_1 = 3.84.")


def exp_fim(pool=None):
    t0 = time.time()
    out = dict(experiment="fim", description="Fisher information / Cramer-Rao bounds at the true parameters "
               "(true lambda, no gain error, AR(1) noise approximation at the logging interval). Interest block "
               "after Schur complement over nuisance (background knots, offsets); relative scaling "
               "(e, i, k scaled by true value; beta on log scale).", cells={})
    for cname, over in [("default_full", dict()), ("ff_only", dict(network="ff_only")),
                        ("ff_nf2_hi", dict(network="ff_nf2_hi")),
                        ("ff_only_sync_exc8", dict(network="ff_only", schedule="sync", n_exc_per_week=8)),
                        ("ff_only_sync_exc0", dict(network="ff_only", schedule="sync"))]:
        cfg = C.make_cfg(**over)
        ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for("fim", 0)))
        F = est.fim_at_truth(cfg, ds)
        # within-machine collinearity of P and s on on-minutes, and between-machine power correlation
        P, s = ds["sched"]["P"][:, ds["sched"]["t_data0"]:], ds["sched"]["s"][:, ds["sched"]["t_data0"]:]
        F["corr_P_s_within_machine"] = [float(np.corrcoef(P[m], s[m])[0, 1]) for m in range(cfg["M"])]
        F["corr_P_between_machines"] = np.corrcoef(P).tolist()
        out["cells"][cname] = dict(overrides=over, cfg=cfg, seed=seed_for("fim", 0), fim=F)
    out.update(base_seed=C.BASE_SEED, defaults=C.DEFAULTS, code_sha256=code_version(), env=env_info(),
               runtime_s_this_invocation=time.time() - t0)
    write_json(os.path.join(RESULTS, "fim.json"), out)
    return out


# --------------------------------------------------------------------------------------------
# sanity checks
# --------------------------------------------------------------------------------------------
def run_checks(pool=None):
    from scipy.integrate import solve_ivp
    t0 = time.time()
    checks = {}
    rng = np.random.default_rng(C.BASE_SEED)
    M = 4
    mt = sim.machine_table(M)
    V, ff_of = sim.zone_layout(M, 1, 3000.0, mt["V_nf"])
    beta = np.array([10.0, 5.0, 20.0, 8.0])
    nz = M + 1
    T = 2 * 1440
    S = rng.uniform(0, 800, (M, T)) * (rng.random((M, T)) < 0.6)
    inj = np.zeros((1, nz, M))
    for m in range(M):
        inj[0, m, m] = 1.0 / V[m]
    # 1. mass conservation (closed hall, no loss)
    sysc = sim.build_systems(M, 1, V, ff_of, beta, 60.0, [0.0], 0.0, 3000.0)
    reg = np.zeros(T, int)
    for use in (True, False):
        out = sim.simulate_columns(sysc, reg, S, inj, list(range(nz)), use_numba=use) if sim.HAVE_NUMBA or not use \
            else None
        mass = np.einsum("z,zct->t", V, out)
        emitted = np.cumsum(S.sum(axis=0))
        rel = float(np.max(np.abs(mass - emitted)) / emitted[-1])
        checks[f"mass_conservation_{'numba' if use else 'modal'}"] = dict(
            max_rel_error=rel, total_emitted_ug=float(emitted[-1]), final_mass_ug=float(mass[-1]),
            passed=rel < 1e-9)
    # 2. steady state vs analytic NF/FF (Nicas two-zone), k=0 and k>0, multi-machine
    Gm = np.array([500.0, 300.0, 700.0, 400.0])
    B = 12.0
    lam = 2.0
    for k_h in (0.0, 0.5):
        sy = sim.build_systems(M, 1, V, ff_of, beta, 60.0, [lam], k_h, 3000.0)
        Tn = 4 * 1440
        U = np.vstack([np.repeat(Gm[:, None], Tn, axis=1), np.full((1, Tn), B)])
        inj2 = np.zeros((1, nz, M + 1))
        for m in range(M):
            inj2[0, m, m] = 1.0 / V[m]
        inj2[0, M, M] = sy[0]["Qc"] / V[M]
        out = sim.simulate_columns(sy, np.zeros(Tn, int), U, inj2, list(range(nz))).sum(axis=1)[:, -1]
        Q = lam / 60 * 3000.0
        k = k_h / 60
        if k_h == 0:
            cff = B + Gm.sum() / Q
            cnf = cff + Gm / beta
        else:
            # NF_m: G_m + beta_m (C_ff - C_m) - k V_m C_m = 0 -> C_m = (G_m + beta_m C_ff)/(beta_m + k V_m)
            a = beta / (beta + k * V[:M])
            num = Q * B + np.sum(beta * Gm / (beta + k * V[:M]))
            den = Q + k * V[M] + np.sum(beta * (1 - a))
            cff = num / den
            cnf = (Gm + beta * cff) / (beta + k * V[:M])
        ana = np.r_[cnf, cff]
        rel = float(np.max(np.abs(out - ana) / ana))
        checks[f"steady_state_k{k_h:g}"] = dict(simulated=out, analytic=ana, max_rel_error=rel, passed=rel < 1e-8)
    # 3. exact discretisation vs high-accuracy ODE integration with regime switching (1 day)
    cfg = C.make_cfg(weeks=1)
    sch = sim.generate_schedule(cfg, np.random.default_rng(1))
    sl = slice(2 * 1440 + 300, 2 * 1440 + 300 + 720)  # Monday 05:00-17:00
    reg = sch["regime"][sl]
    sy = sim.build_systems(M, 1, V, ff_of, beta, 60.0, cfg["lam_regimes_h"], 0.5, 3000.0)
    Ssl = 30.0 * sch["P"][:, sl] + 200 * sch["s"][:, sl]
    Tn = Ssl.shape[1]
    out = sim.simulate_columns(sy, reg, Ssl, np.repeat(inj, 4, axis=0), list(range(nz))).sum(axis=1)
    A = [s_["W"] @ np.diag(s_["ev"]) @ s_["Winv"] for s_ in sy]
    x = np.zeros(nz)
    ref = np.zeros((nz, Tn))
    for t in range(Tn):
        b = np.zeros(nz)
        b[:M] = Ssl[:, t] / V[:M]
        Ar = A[reg[t]]
        sol = solve_ivp(lambda _t, xx: Ar @ xx + b, (0, 1), x, method="DOP853", rtol=1e-12, atol=1e-12)
        x = sol.y[:, -1]
        ref[:, t] = x
    err = float(np.max(np.abs(out - ref)) / np.max(np.abs(ref)))
    checks["exact_discretisation_vs_DOP853"] = dict(max_rel_error=err, n_regime_changes=int((np.diff(reg) != 0).sum()),
                                                    passed=err < 1e-7)
    # 4. numba vs modal path on a full dataset regressor build
    if sim.HAVE_NUMBA:
        cfg = C.make_cfg(weeks=1)
        ds = sim.make_dataset(cfg, np.random.SeedSequence([C.BASE_SEED, 4]))
        prob = est.Problem(cfg, ds)
        th = np.array([np.log(10.0), 0.5])
        a = prob.simulate(th)
        prob._cache.clear()
        sim.USE_NUMBA = False
        b = prob.simulate(th)
        sim.USE_NUMBA = True
        prob._cache.clear()
        d = float(np.max(np.abs(a - b)) / np.max(np.abs(a)))
        checks["numba_vs_modal_lfilter"] = dict(max_rel_diff=d, passed=d < 1e-10)
    # 5. estimator recovers truth on noise-free data
    for net in ("full", "ff_only", "ff_nf2_hi"):
        cfg = C.make_cfg(network=net, noise_add=0.0, noise_cv=0.0, slow_gain_sd=0.0, slow_add_sd=0.0, quant=0.0, gain_sd=0.0, offset_sd=0.0, drift_sd_per_week=0.0,
                         tracer_err=0.0, bg_mode="knots", weeks=2, schedule="realistic", n_exc_per_week=2)
        ds = sim.make_dataset(cfg, np.random.SeedSequence([C.BASE_SEED, 5]))
        off_true = np.r_[0.0, np.linspace(2.0, -2.0, ds["y"].shape[0] - 1)] if ds["y"].shape[0] > 1 else np.zeros(1)
        ds["y"] = ds["y"] + off_true[:, None]  # non-anchor offsets (anchor sensor offset is 0 by construction)
        prob = est.Problem(cfg, ds)
        fr = est.fit(prob)
        tv = np.array([true_value(n, cfg, ds) for n in fr["names"]])
        relerr = np.abs(fr["est"] - tv) / np.maximum(np.abs(tv), 1e-12)
        checks[f"noise_free_recovery_{net}"] = dict(names=fr["names"], est=fr["est"], true=tv, rel_error=relerr,
                                                    max_rel_error=float(relerr.max()),
                                                    passed=bool(relerr.max() < 1e-4))
    write_json(os.path.join(RESULTS, "checks.json"), dict(checks=checks, partial=True))
    # 6. CI coverage in easy, well-specified cells
    easy = dict(gain_sd=0.0, tracer_err=0.0, drift_sd_per_week=0.0, slow_gain_sd=0.0, slow_add_sd=0.0,
                bg_mode="knots", clip_zero=False)
    cells = [("easy_full", dict(network="full", **easy)),
             ("easy_ff_only_sync_exc8", dict(network="ff_only", schedule="sync", n_exc_per_week=8, **easy))]
    write_json(os.path.join(RESULTS, "checks.json"), dict(checks=checks, partial=True))
    cov = run_experiment("coverage_check", cells, C.N_REP_CHECK, pool=pool, fim=True,
                         description="Coverage sanity check: no gain error, no tracer error, no drift, no slow error, "
                                     "background inside the estimator's basis, no clipping at zero (fast AR(1) proportional noise and "
                                     "quantisation kept).")
    for cn, cell in cov["cells"].items():
        covs = {k: v["coverage95"] for k, v in cell["params"].items()}
        mc = np.array(list(covs.values()))
        # binomial 95% band for n reps around 0.95
        n = cell["n_rep"]
        band = 1.96 * np.sqrt(0.95 * 0.05 / n)
        checks[f"coverage_{cn}"] = dict(coverage_by_param=covs, mean_coverage=float(mc.mean()),
                                        min_coverage=float(mc.min()), n_reps=n,
                                        binomial_band=[0.95 - band, 0.95 + band],
                                        passed=bool(abs(mc.mean() - 0.95) <= band))
    out = dict(checks=checks, all_passed=bool(all(c["passed"] for c in checks.values())),
               base_seed=C.BASE_SEED, code_sha256=code_version(), env=env_info(),
               runtime_s_this_invocation=time.time() - t0)
    write_json(os.path.join(RESULTS, "checks.json"), out)
    return out


# --------------------------------------------------------------------------------------------
# revision experiments (Prof 10 review, 2026-11-20); result files results/rev_*.json
# --------------------------------------------------------------------------------------------
import itertools as _it

SUBSETS4 = ["".join(str(m) for m in c) for k in range(5) for c in _it.combinations(range(4), k)]


def exp_rev_partial(pool=None):
    """M10: every NF subset (with the FF node) for M = 4, with and without unit gain error; common random
    numbers across all cells (same seed per replicate index)."""
    cells = [(f"ffnf_{sub or 'none'}__gain{g:g}", dict(network=f"ffnf_{sub}", gain_sd=g))
             for g in (0.15, 0.0) for sub in SUBSETS4]
    return run_experiment("rev_partial", cells, C.N_REP_HEADLINE, pool=pool,
                          description="All 16 NF-node subsets with one FF node (M = 4), unit gain SD 0.15 and 0.")


CLEAN = dict(gain_sd=0.0, tracer_err=0.0, drift_sd_per_week=0.0, slow_gain_sd=0.0, slow_add_sd=0.0,
             bg_mode="knots", clip_zero=False)  # the coverage-check (correctly specified) error model


def _shares(est_e, est_i, mP, ms):
    E = np.asarray(est_e) * mP + np.asarray(est_i) * ms
    return E / E.sum()


def task_fit_relgain(args):
    """Standard fit and blind relative-calibration fit (anchor = node 0) on the same dataset."""
    exp, cell, cfg, rep, want_fim = args
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    t = time.time()
    prob = est.Problem(cfg, ds)
    fr = est.fit_relgain(prob)
    M = cfg["M"]
    t0 = ds["sched"]["t_data0"]
    mP = ds["sched"]["P"][:, t0:].mean(axis=1)
    ms = ds["sched"]["s"][:, t0:].mean(axis=1)
    names = fr["names"]
    tv = np.array([true_value(n, cfg, ds) for n in names])
    ie = [names.index(f"e{m + 1}") for m in range(M)]
    ii = [names.index(f"i{m + 1}") for m in range(M)]
    base = np.asarray(fr["base_est"], float)
    ss = np.random.SeedSequence(seed_for(exp, rep)).spawn(6)
    g_true = 1.0 + cfg["gain_sd"] * np.random.default_rng(ss[3]).standard_normal(len(ds["names"]))
    return dict(cell=cell, rep=rep, names=names, true=tv,
                est=base, se=fr["base_se"], converged=fr["base_converged"],
                est_rel=fr["est"], se_rel=fr["se"], converged_rel=fr["converged"], n_iter_rel=fr["n_iter"],
                gains_rel=fr["gains"], gains_true=g_true, sensor_names=list(ds["names"]),
                se_logg_rel=fr.get("se_logg"), logg_at_bound=fr.get("logg_at_bound"),
                share_true=_shares(tv[ie], tv[ii], mP, ms), share_std=_shares(base[ie], base[ii], mP, ms),
                share_rel=_shares(fr["est"][ie], fr["est"][ii], mP, ms),
                fit_s=time.time() - t, stop=fr["stop"], n_starts=3, start_spread=0.0, phi=fr["phi"],
                exc_placed=ds["sched"]["exc_placed"], exc_requested=ds["sched"]["exc_requested"],
                frac_clipped=ds["sens"]["frac_clipped"])


def summarize_relgain(reps):
    std = summarize_fits(reps)
    rel_reps = [dict(r, est=r["est_rel"], se=r["se_rel"], converged=r["converged_rel"]) for r in reps]
    rel = summarize_fits(rel_reps)
    out = dict(summary=std["summary"], params=std["params"], raw=std["raw"],
               summary_rel=rel["summary"], params_rel=rel["params"], raw_rel=rel["raw"])
    T = np.array([r["share_true"] for r in reps])
    for key in ("share_std", "share_rel"):
        S = np.array([r[key] for r in reps])
        rm = np.sqrt(np.mean((S - T) ** 2, axis=0))
        out[key + "_rmse"] = rm.tolist()
        out[key + "_rel_rmse"] = (rm / T.mean(axis=0)).tolist()
    G = np.array([np.asarray(r["gains_rel"]) / (np.asarray(r["gains_true"]) / r["gains_true"][0]) for r in reps])
    out["gain_ratio_log_error_sd"] = np.std(np.log(G), axis=0, ddof=1).tolist()
    out["gain_ratio_log_error_mean"] = np.mean(np.log(G), axis=0).tolist()
    names = reps[0]["names"]
    E = np.array([r["est_rel"] for r in reps])
    S = np.array([r["se_rel"] for r in reps])
    Tv = np.array([r["true"] for r in reps])
    cov = {}
    for sg in (0.0, 0.05, 0.10, 0.15, 0.20, 0.25):
        Sa = np.sqrt(S ** 2 + (sg * E) ** 2)  # elasticity 1 of every e, i to the anchor (global) gain
        c = np.abs(E - Tv) <= 1.96 * Sa
        cov[f"{sg:g}"] = {n: float(c[:, j].mean()) for j, n in enumerate(names) if n[0] in "ei"}
    out["anchor_informed_coverage_rel"] = cov
    covl = {}
    for sg in (0.0, 0.05, 0.10, 0.15, 0.20, 0.25):
        pos = (E > 0) & (Tv > 0)
        sl = np.sqrt((S / np.where(pos, E, 1.0)) ** 2 + sg ** 2)  # SE of log theta: relative SE and log anchor gain
        c = pos & (np.abs(np.log(np.where(pos, E, 1.0)) - np.log(np.where(pos, Tv, 1.0))) <= 1.96 * sl)
        covl[f"{sg:g}"] = {n: float(c[:, j].mean()) for j, n in enumerate(names) if n[0] in "ei"}
    out["anchor_informed_coverage_rel_log"] = covl
    if reps[0].get("se_logg_rel") is not None:
        L = np.array([np.log(np.asarray(r["gains_rel"]) / (np.asarray(r["gains_true"]) / r["gains_true"][0])) for r in reps])
        SL = np.array([np.asarray(r["se_logg_rel"]) for r in reps])
        ok = SL > 0
        out["gain_ratio_coverage"] = (np.sum((np.abs(L) <= 1.96 * SL) & ok, axis=0) / np.maximum(ok.sum(axis=0), 1)).tolist()
        out["gain_ratio_median_se"] = np.median(SL, axis=0).tolist()
        out["n_logg_at_bound"] = int(sum(bool(r.get("logg_at_bound")) for r in reps))
    out["mean_n_iter_rel"] = float(np.mean([r["n_iter_rel"] for r in reps]))
    out["n_converged_rel"] = int(sum(bool(r["converged_rel"]) for r in reps))
    out["per_rep"] = [dict(rep=r["rep"], gains_rel=r["gains_rel"], gains_true=r["gains_true"],
                           share_true=r["share_true"], share_std=r["share_std"], share_rel=r["share_rel"])
                      for r in reps]
    return out


def summarize_discrim_full(reps):
    """summarize_discrim plus every replicate's per-model criteria (for later re-analysis)."""
    out = summarize_discrim(reps)
    out["per_rep"] = [dict(rep=r["rep"], sel_bic=r["sel_bic"], sel_aic=r["sel_aic"], sel_holdout=r["sel_holdout"],
                           models=r["models"], wald_z_power_terms=r.get("wald_z_power_terms"))
                      for r in reps]
    return out


def task_discrim_full(args):
    """task_discrim plus the HAC Wald z of the power terms in the power-plus-state fit (would an analyst
    report a spurious power dependence?)."""
    out = task_discrim(args)
    exp, cell, cfg, rep, _ = args
    ds = sim.make_dataset(cfg, np.random.SeedSequence(seed_for(exp, rep)))
    fr = est.fit(est.Problem(cfg, ds, model="power_state"))
    z = {n: float(e / s) if s > 0 else None for n, e, s in zip(fr["names"], fr["est"], fr["se"]) if n[0] == "e"}
    out["wald_z_power_terms"] = z
    return out


def exp_rev_relgain(pool=None):
    cells = [("full__gain0.15", dict(network="full")),
             ("full__gain0.25", dict(network="full", gain_sd=0.25)),
             ("full__gain0.05", dict(network="full", gain_sd=0.05)),
             ("full__gain0.15_aerosol0.2", dict(network="full", aerosol_gain_sd=0.2)),
             ("ffnf_01__gain0.15", dict(network="ffnf_01")),
             ("nfonly_0123__gain0.15", dict(network="nfonly_0123"))]
    return run_experiment("rev_relgain", cells, C.N_REP_HEADLINE, task=task_fit_relgain,
                          summarize=summarize_relgain, pool=pool, fim=False,
                          description="Blind relative calibration (gains of all nodes relative to node 0 estimated "
                                      "jointly) vs the standard unit-gain estimator on the same datasets.")


def exp_rev_relgain2(pool=None):
    """Final-review follow-up: relative calibration crossed with the dense-network failure modes, partial
    networks, tracer error, per-machine beta, gain SD 0.10, a two-node network and eight machines.
    Every cell reports unit-gain and relative-calibration results on the same datasets, incl. shares."""
    cells = [("full__ref", dict(network="full")),
             ("ffnf_01__ref", dict(network="ffnf_01")),
             ("ffnf_0__ref", dict(network="ffnf_0")),
             ("ff_only__ref", dict(network="ffnf_")),
             ("full__vnfa0.5", dict(network="full", V_nf_assumed_scale=0.5)),
             ("full__vnfa2", dict(network="full", V_nf_assumed_scale=2.0)),
             ("ffnf_01__vnfa0.5", dict(network="ffnf_01", V_nf_assumed_scale=0.5)),
             ("ffnf_01__vnfa2", dict(network="ffnf_01", V_nf_assumed_scale=2.0)),
             ("full__clock-2", dict(network="full", clock_offset_min=-2)),
             ("full__clock+2", dict(network="full", clock_offset_min=2)),
             ("ffnf_01__clock-2", dict(network="ffnf_01", clock_offset_min=-2)),
             ("ffnf_01__clock+2", dict(network="ffnf_01", clock_offset_min=2)),
             ("ffnf_01__tracer0", dict(network="ffnf_01", tracer_err=0.0)),
             ("ff_only__tracer0", dict(network="ffnf_", tracer_err=0.0)),
             ("full__betapm", dict(network="full", est_beta="per_machine")),
             ("full__cv0.3_common", dict(network="full", beta_cv=0.3)),
             ("full__cv0.3_betapm", dict(network="full", beta_cv=0.3, est_beta="per_machine")),
             ("full__gain0.10", dict(network="full", gain_sd=0.10)),
             ("full__M8", dict(network="full", M=8)),
             ("ffnf_01__gain0", dict(network="ffnf_01", gain_sd=0.0)),
             ("full__gain0", dict(network="full", gain_sd=0.0))]
    return run_experiment("rev_relgain2", cells, 50, task=task_fit_relgain, summarize=summarize_relgain,
                          pool=pool, fim=False,
                          description="Relative calibration crossed with NF-volume and clock errors, partial "
                                      "networks with and without tracer error, per-machine beta, gain SD 0.10 and 0, "
                                      "a two-node network and eight machines (unit-gain and relative-calibration "
                                      "fits on the same datasets).")


def exp_rev_relgain3(pool=None):
    """Final-review follow-up 2: relative calibration with gain-ratio uncertainty in the SEs; coverage cells;
    realistic beta (15 m3/min) with NF-volume and clock errors; non-uniform far field (4-cell truth, analyst
    assumes one well-mixed FF); saturating sensor response; node-specific gain drift."""
    cells = [("full__ref", dict(network="full")),
             ("full__gain0.05", dict(network="full", gain_sd=0.05)),
             ("full__gain0.25", dict(network="full", gain_sd=0.25)),
             ("ffnf_01__ref", dict(network="ffnf_01")),
             ("nfonly_0123__ref", dict(network="nfonly_0123")),
             ("full__beta15", dict(network="full", beta=15.0)),
             ("full__beta15_vnfa0.5", dict(network="full", beta=15.0, V_nf_assumed_scale=0.5)),
             ("full__beta15_vnfa2", dict(network="full", beta=15.0, V_nf_assumed_scale=2.0)),
             ("full__beta15_clock-2", dict(network="full", beta=15.0, clock_offset_min=-2)),
             ("full__beta15_clock+2", dict(network="full", beta=15.0, clock_offset_min=2)),
             ("grid_full__ffassumed4_bff60", dict(network="grid_ff1_nfall", n_ff=4)),
             ("grid_full__ffassumed1_bff60", dict(network="grid_ff1_nfall", n_ff=4, n_ff_assumed=1)),
             ("grid_full__ffassumed1_bff20", dict(network="grid_ff1_nfall", n_ff=4, n_ff_assumed=1, beta_ff=20.0)),
             ("full__nl0.9", dict(network="full", sensor_nl_exp=0.9)),
             ("full__nl0.8", dict(network="full", sensor_nl_exp=0.8)),
             ("full__gaintrend0.025", dict(network="full", gain_trend_sd=0.025))]
    return run_experiment("rev_relgain3", cells, 50, task=task_fit_relgain, summarize=summarize_relgain,
                          pool=pool, fim=False,
                          description="Relative calibration (SEs include gain-ratio uncertainty): coverage cells; "
                                      "beta 15 with NF-volume and clock errors; 4-cell far-field truth fitted with a "
                                      "single far field; saturating sensor response; node-specific gain drift.")


def exp_rev_gainsens(pool=None):
    cells = [("full__gain0.15", dict(network="full")), ("ffnf_01__gain0.15", dict(network="ffnf_01")),
             ("ff_only__gain0.15", dict(network="ff_only"))]
    return run_experiment("rev_gainsens", cells, 50, task=task_fit_gainsens, summarize=summarize_gainsens,
                          pool=pool, fim=False,
                          description="Out-of-sample gain sensitivities (refit with one node scaled by 1.01) and "
                                      "calibration-informed coverage for assumed residual gain SDs.")


def exp_rev_partial_mech(pool=None):
    conds = [("default", {}), ("gain0", dict(gain_sd=0.0)), ("tracer0", dict(tracer_err=0.0)),
             ("gain0_tracer0", dict(gain_sd=0.0, tracer_err=0.0)), ("clean", CLEAN)]
    nets = [("none", "ffnf_"), ("0", "ffnf_0"), ("01", "ffnf_01"), ("23", "ffnf_23"), ("0123", "ffnf_0123")]
    cells = [(f"nf{lab}__{c}", dict(network=n, **o)) for c, o in conds for lab, n in nets]
    return run_experiment("rev_partial_mech", cells, 50, pool=pool,
                          description="Mechanism of the partial-NF effect: networks x error conditions "
                                      "(default; no unit gain error; no tracer error; neither; correctly specified).")


def exp_rev_vnf(pool=None):
    cells = [(f"{n}__beta{b:g}__vnfa{s:g}", dict(network=n, beta=b, V_nf_assumed_scale=s))
             for b, nets in ((3.5, ("full", "ffnf_01", "ff_only")), (0.5, ("full", "ff_only")))
             for n in nets for s in (0.5, 1.0, 2.0)]
    return run_experiment("rev_vnf", cells, 50, pool=pool,
                          description="NF volume misspecification: analyst assumes V_nf x 0.5, 1 or 2 of the truth.")


def exp_rev_scale(pool=None):
    cells = [(f"{n}__scale{s:g}", dict(network=n, emission_scale=s)) for n in ("ff_only", "full")
             for s in (0.3, 1.0, 3.0, 10.0, 30.0)]
    cells += [(f"{n}__corner", dict(network=n, emission_scale=10.0, beta=15.0, gain_sd=0.2))
              for n in ("ff_only", "full")]
    return run_experiment("rev_scale", cells, 50, pool=pool,
                          description="Emission scale (far-field signal-to-noise) and a realistic corner "
                                      "(emission x10, beta 15 m3/min, gain SD 0.2).")


def exp_rev_logger(pool=None):
    cells = [(f"{n}__clock{c:+d}", dict(network=n, clock_offset_min=c)) for n in ("full", "ff_only")
             for c in (-5, -2, 0, 2, 5)]
    cells += [(f"{n}__pnoise0.05", dict(network=n, power_noise_cv=0.05)) for n in ("full", "ff_only")]
    cells += [(f"{n}__pgain0.05", dict(network=n, power_gain_sd=0.05)) for n in ("full", "ff_only")]
    return run_experiment("rev_logger", cells, 30, pool=pool,
                          description="Power/state logger errors: clock offset (min), per-minute power noise, "
                                      "per-machine power-meter gain error.")


def exp_rev_combo(pool=None):
    cells = [("ff_only__w4_default", dict(network="ff_only")),
             ("ff_only__w12_tr0.25_real0", dict(network="ff_only", weeks=12)),
             ("ff_only__w12_tr0_real0", dict(network="ff_only", weeks=12, tracer_err=0.0)),
             ("ff_only__w12_tr0_real8", dict(network="ff_only", weeks=12, tracer_err=0.0, n_exc_per_week=8)),
             ("ff_only__w12_tr0_sync8", dict(network="ff_only", weeks=12, tracer_err=0.0, schedule="sync",
                                             n_exc_per_week=8)),
             ("ffnf_01__real0", dict(network="ffnf_01")),
             ("ffnf_01__real8", dict(network="ffnf_01", n_exc_per_week=8)),
             ("ffnf_01__sync0", dict(network="ffnf_01", schedule="sync")),
             ("ffnf_01__sync8", dict(network="ffnf_01", schedule="sync", n_exc_per_week=8)),
             ("ff_only__sync8_sep60", dict(network="ff_only", schedule="sync", n_exc_per_week=8)),
             ("ff_only__sync16_sep60", dict(network="ff_only", schedule="sync", n_exc_per_week=16)),
             ("ff_only__sync16_sep20", dict(network="ff_only", schedule="sync", n_exc_per_week=16,
                                            exc_sep_min=20)),
             ("full__cv0_common", dict(network="full")),
             ("full__cv0_permachine", dict(network="full", est_beta="per_machine")),
             ("full__cv0.3_common", dict(network="full", beta_cv=0.3)),
             ("full__cv0.3_permachine", dict(network="full", beta_cv=0.3, est_beta="per_machine")),
             ("ff_only__cv0.3_common", dict(network="ff_only", beta_cv=0.3)),
             ("ff_only__cv0.3_permachine", dict(network="ff_only", beta_cv=0.3, est_beta="per_machine"))]
    return run_experiment("rev_combo", cells, 50, pool=pool,
                          description="Combinations behind the design rules: 12 weeks x tracer x events (FF only); "
                                      "partial NF x events; event spacing; per-machine beta under homogeneous and "
                                      "heterogeneous truth.")


def exp_rev_ffsens(pool=None):
    cells = [("ff_only__default", dict(network="ff_only")),
             ("ff_only__slow0x", dict(network="ff_only", slow_gain_sd=0.0, slow_add_sd=0.0)),
             ("ff_only__slow2x", dict(network="ff_only", slow_gain_sd=0.1, slow_add_sd=2.0)),
             ("ff_only__cv0.03", dict(network="ff_only", noise_cv=0.03)),
             ("ff_only__gain0", dict(network="ff_only", gain_sd=0.0)),
             ("ff_only__aerosol0.2", dict(network="ff_only", aerosol_gain_sd=0.2)),
             ("ff_only__tracer0", dict(network="ff_only", tracer_err=0.0)),
             ("ff_only__tracer0.4", dict(network="ff_only", tracer_err=0.4)),
             ("ff_only__noclip", dict(network="ff_only", clip_zero=False)),
             ("ff_only__gain0_noclip", dict(network="ff_only", gain_sd=0.0, clip_zero=False))]
    return run_experiment("rev_ffsens", cells, C.N_REP_HEADLINE, pool=pool,
                          description="Paired (common random numbers) single-FF error-source contrasts at 100 "
                                      "replicates, each against the default in the same experiment.")


def exp_rev_discrim(pool=None):
    base = dict(network="full")
    cells = [("full__state__default", dict(base, truth="state")),
             ("full__state__clean", dict(base, truth="state", **CLEAN)),
             ("full__power__default", dict(base, truth="power")),
             ("full__power__clean", dict(base, truth="power", **CLEAN)),
             ("full__state__gain0", dict(base, truth="state", gain_sd=0.0)),
             ("full__state__slow0", dict(base, truth="state", slow_gain_sd=0.0, slow_add_sd=0.0)),
             ("full__state__drift0", dict(base, truth="state", drift_sd_per_week=0.0)),
             ("full__state__tracer0", dict(base, truth="state", tracer_err=0.0)),
             ("ff_only__state__clean", dict(network="ff_only", truth="state", **CLEAN)),
             ("ff_only__power__clean", dict(network="ff_only", truth="power", **CLEAN))]
    return run_experiment("rev_discrim", cells, C.N_REP_SECONDARY, task=task_discrim_full,
                          summarize=summarize_discrim_full, pool=pool, fim=False,
                          description="Model discrimination under default and correctly specified error models, "
                                      "and one error source removed at a time (state-driven truth).")


EXPERIMENTS = dict(checks=run_checks, fim=exp_fim, nodes=exp_nodes, excitation=exp_excitation,
                   duration=exp_duration, logging=exp_logging, sensor=exp_sensor, tracer=exp_tracer,
                   beta=exp_beta, species=exp_species, machines=exp_machines,
                   discrimination=exp_discrimination, profiles=exp_profiles, rev_partial=exp_rev_partial, rev_relgain=exp_rev_relgain, rev_relgain2=exp_rev_relgain2, rev_relgain3=exp_rev_relgain3,
                   rev_gainsens=exp_rev_gainsens, rev_partial_mech=exp_rev_partial_mech,
                   rev_vnf=exp_rev_vnf, rev_scale=exp_rev_scale, rev_logger=exp_rev_logger,
                   rev_combo=exp_rev_combo, rev_ffsens=exp_rev_ffsens, rev_discrim=exp_rev_discrim)
