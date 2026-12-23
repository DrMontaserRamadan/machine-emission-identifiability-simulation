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


out = dict(created=time.strftime("%Y-%m-%d %H:%M:%S"), seed_rule="exp_fim seed ('fim', 0)", cases={})
for net in ("full", "ffnf_01", "nfonly_0123", "ff_only"):
    cfg = C.make_cfg(network=net)
    ds = sim.make_dataset(cfg, np.random.SeedSequence(X.seed_for("fim", 0)))
    J, G, names, rho, snames, src, cfg = jacobian(cfg, ds)
    M = cfg["M"]
    interest = [f"e{m+1}" for m in range(M)] + [f"i{m+1}" for m in range(M)] + ["logbeta"] + (["k"] if "k" in names else [])
    res = {}
    se0, rd0, c0 = crb(J, names, rho, src, cfg, interest)
    ref = est.fim_at_truth(cfg, ds)
    refd = dict(zip(ref["names"], ref["crb_rel_se"]))
    res["gains_known"] = dict(crb=se0, rank_deficiency=rd0, reproduces_fim_at_truth=max(abs(se0[n] - refd[n]) / refd[n] for n in interest))
    gnames = [f"logg_{s}" for s in snames]
    anchor = 0  # first node (FF if present, else NF1)
    Ja = np.hstack([J, np.delete(G, anchor, axis=1)])
    na = names + [g for i, g in enumerate(gnames) if i != anchor]
    se1, rd1, c1 = crb(Ja, na, rho, src, cfg, interest + [g for i, g in enumerate(gnames) if i != anchor])
    res["gains_free_anchor_" + snames[anchor]] = dict(crb=se1, rank_deficiency=rd1, cond=c1)
    Jf = np.hstack([J, G])
    _, rd2, c2 = crb(Jf, names + gnames, rho, src, cfg, interest)
    res["all_gains_free"] = dict(rank_deficiency=rd2, cond=c2)
    out["cases"][net] = dict(sensors=snames, **res)
    print(net, "reproduce max rel diff", round(res["gains_known"]["reproduces_fim_at_truth"], 6),
          "| all free rank def", rd2, "| anchored rank def", rd1)
    print("  known  :", {k: round(v, 4) for k, v in se0.items()})
    print("  anchored:", {k: round(v, 4) for k, v in se1.items()})
json.dump(out, open("results/rev_fim_gain.json", "w"), indent=1)
