"""Fisher information with node gains as parameters (structural / practical identifiability of gain ratios).

J columns (whitened, weighted, as in estimate.fim_at_truth): linear params via design.predict(unit vector),
nonlinear params (log beta, k) by central differences, log g_j by the node's own predicted row (dy_j/dlog g_j
= g_j * C_j at g = 1). F = J'J / (1 - rho^2). Gate: without gain columns the CRBs must reproduce
estimate.fim_at_truth. Cases: gains fixed (reproduction), gains free except one anchor node, all gains free.
Writes results/rev_fim_gain.json."""
import sys, json, time, numpy as np
sys.path.insert(0, "code")
import config as C, simulate as sim, estimate as est, experiments as X


def jacobian(cfg, ds):
    prob = est.Problem(cfg, ds, model="power_state", lam=cfg["lam_regimes_h"])
    tp, M = ds["truth"], cfg["M"]
    th = [np.log(ds["beta_vec"].mean())] + ([cfg["k_loss_h"]] if prob.est_k else [])
    th = np.array(th)
    var_u, rho = est.block_ar1_noise(1.0, cfg["noise_phi"], cfg["logging_min"], 0.0)
    f = cfg["logging_min"]
    Cd = ds["C"][:, prob.t0:prob.t0 + prob.Tlog * f].reshape(prob.n_s, prob.Tlog, f).mean(axis=2)
    var_t = var_u * (cfg["noise_add"] ** 2 + (cfg["noise_cv"] * Cd) ** 2) + cfg["quant"] ** 2 / 12.0 / f
    prob.set_weights(1.0 / np.sqrt(var_t))
    phi = np.full(prob.n_s, rho)
    des = prob.design(th, phi)
    lin = np.zeros(des.p)
    lin[:2 * M] = np.r_[tp["e"], tp["i"]]
    for jj, (_, _, _, j) in enumerate(des.bg):
        lin[des.nD + jj] = ds["B"][int(min(max(prob.knots[j], 0), len(ds["B"]) - 1))]
    cols, names = [], []
    for k in range(des.p):
        u = np.zeros(des.p); u[k] = 1.0
        cols.append(des.predict(u).ravel())
        names.append(prob.src_names[k] if k < 2 * M else f"nuis{k}")
    for q, nm in enumerate(prob.nl_names):
        h = 1e-4 if nm.startswith("logbeta") else 1e-4
        tp_, tm_ = th.copy(), th.copy(); tp_[q] += h; tm_[q] -= h
        dp = prob.design(tp_, phi).predict(lin); dm = prob.design(tm_, phi).predict(lin)
        cols.append(((dp - dm) / (2 * h)).ravel()); names.append(nm)
    y0 = des.predict(lin)
    gcols = []
    for j in range(prob.n_s):
        g = np.zeros_like(y0); g[j] = y0[j]
        gcols.append(g.ravel())
    return np.array(cols).T, np.array(gcols).T, names, rho, list(ds["names"]), np.r_[tp["e"], tp["i"]], cfg


def crb(J, names, rho, true_src, cfg, interest):
    F = J.T @ J / (1 - rho ** 2)
    scale = np.ones(F.shape[0])
    for k, n in enumerate(names):
        if n[0] in "ei" and n[1:].isdigit():
            scale[k] = abs(true_src[k])
        if n == "k":
            scale[k] = cfg["k_loss_h"]
    Fs = F * scale[:, None] * scale[None, :]
    ev = np.linalg.eigvalsh(0.5 * (Fs + Fs.T))
    rank_def = int((ev < ev.max() * 1e-12).sum())
    Ci = np.linalg.pinv(Fs, rcond=1e-13)
    idx = [names.index(n) for n in interest]
    se = np.sqrt(np.clip(np.diag(Ci)[idx], 0, None))
    return dict(zip(interest, se.tolist())), rank_def, float(ev.max() / max(ev.min(), 1e-300))



def volume_column(cfg, ds, h=1e-3):
    """d(whitened prediction)/d log(common NF-volume scale) at the truth, by central differences."""
    preds = []
    for sgn in (+1, -1):
        c2 = dict(cfg); c2["V_nf_assumed_scale"] = float(np.exp(sgn * h))
        J, G, names, rho, snames, src, _ = jacobian(c2, ds)
        prob = est.Problem(c2, ds, model="power_state", lam=c2["lam_regimes_h"])
        preds.append(None)
    return None

out = {}
for net in ("full", "ffnf_01", "nfonly_0123", "ff_only"):
    cfg = C.make_cfg(network=net)
    ds = sim.make_dataset(cfg, np.random.SeedSequence(X.seed_for("fim", 0)))
    J0, G0, names, rho, snames, src, _ = jacobian(cfg, ds)
    # prediction at the truth for a perturbed assumed volume scale: rebuild the design and predict with true linear terms
    cols = []
    for sgn in (+1, -1):
        c2 = dict(cfg); c2["V_nf_assumed_scale"] = float(np.exp(sgn * 1e-3))
        prob = est.Problem(c2, ds, model="power_state", lam=c2["lam_regimes_h"])
        tp, M = ds["truth"], c2["M"]
        th = np.array([np.log(ds["beta_vec"].mean())] + ([c2["k_loss_h"]] if prob.est_k else []))
        var_u, rr = est.block_ar1_noise(1.0, c2["noise_phi"], c2["logging_min"], 0.0)
        f = c2["logging_min"]
        Cd = ds["C"][:, prob.t0:prob.t0 + prob.Tlog * f].reshape(prob.n_s, prob.Tlog, f).mean(axis=2)
        prob.set_weights(1.0 / np.sqrt(var_u * (c2["noise_add"] ** 2 + (c2["noise_cv"] * Cd) ** 2) + c2["quant"] ** 2 / 12.0 / f))
        des = prob.design(th, np.full(prob.n_s, rr))
        lin = np.zeros(des.p); lin[:2 * M] = np.r_[tp["e"], tp["i"]]
        for jj, (_, _, _, j) in enumerate(des.bg):
            lin[des.nD + jj] = ds["B"][int(min(max(prob.knots[j], 0), len(ds["B"]) - 1))]
        cols.append(des.predict(lin).ravel())
    dV = (cols[0] - cols[1]) / 2e-3
    interest = [f"e{m+1}" for m in range(4)] + [f"i{m+1}" for m in range(4)]
    Ja = np.hstack([J0, np.delete(G0, 0, axis=1), dV[:, None]])
    na = names + [f"logg_{s}" for s in snames[1:]] + ["logV"]
    se, rd, cond = crb(Ja, na, rho, src, cfg, interest + ["logV"])
    out[net] = dict(rank_deficiency=rd, crb_logV=se["logV"], crb_e=[se[n] for n in interest[:4]])
    print(net, "rank def", rd, "CRB log V scale", round(se["logV"], 4), "e CRB", [round(se[n], 4) for n in interest[:4]])
json.dump(out, open("results/rev_fim_volume.json", "w"), indent=1)
