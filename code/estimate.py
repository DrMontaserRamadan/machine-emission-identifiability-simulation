"""Estimation: output-error regression on the exactly discretised multizone model.

Given the analyst's knowledge (power P_m, state s_m, production count, door/extractor regime, tracer
estimate of lambda per regime), the predicted sensor signal is LINEAR in the emission parameters
(e_m, i_m or c_m), the background basis coefficients and the sensor offsets (and optional drift), and
NONLINEAR in beta (log scale), k_loss and, for the FF grid, beta_ff. The linear block is solved
exactly for every value of the nonlinear block (variable projection); the nonlinear block is fitted
by damped Gauss-Newton. AR(1) sensor noise is handled by per-sensor prewhitening (feasible GLS with
phi estimated from residuals). Standard errors come from the asymptotic NLS covariance
sigma^2 (J'J)^-1 with J = [X, dyhat/dtheta_nl] (numerical sensitivities).

Background: piecewise-linear basis with knots every bg_knot_h hours, passed through the dynamics as
an input into the FF cells via ventilation. Each basis column is local in time; columns are simulated
in interleaved groups whose windows do not overlap and are then split by window (tail truncated
24 h after the basis support ends; the truncated tail is < exp(-12) of the column scale).
"""
import numpy as np
from scipy.linalg import cho_factor, cho_solve

import simulate as sim

TAIL_MIN = 24 * 60


class Problem:
    """Everything the analyst knows for one dataset, plus the chosen emission model."""

    def __init__(self, cfg, ds, model=None, lam=None, est_k=None, k_known=None, est_beta=None,
                 est_drift=None):
        self.cfg = cfg
        self.M = M = cfg["M"]
        self.n_ff = cfg.get("n_ff_assumed") or cfg["n_ff"]  # analyst may assume a single well-mixed FF
        self.mt = sim.machine_table(M, cfg)
        self.mt["V_nf"] = self.mt["V_nf"] * cfg.get("V_nf_assumed_scale", 1.0)  # analyst's assumed NF volumes
        self.V, self.ff_of = sim.zone_layout(M, self.n_ff, cfg["V_total"], self.mt["V_nf"])
        self.nz = M + self.n_ff
        sch = ds["sched"]
        self.regime = sch["regime"]
        self.T = sch["T"]
        self.t0 = sch["t_data0"]
        self.f = cfg["logging_min"]
        self.y = ds["y"]
        self.n_s, self.Tlog = self.y.shape
        # sensor zones in the analyst's layout: FF cells of the truth collapse to FF cell 0 if a single FF is assumed
        self.zones = [z if (z < M or self.n_ff == cfg["n_ff"]) else M for z in ds["zones"]]
        self.lam = np.asarray(ds["lam_hat"] if lam is None else lam, float)
        self.model = cfg["est_model"] if model is None else model
        self.est_k = cfg["est_k"] if est_k is None else est_k
        kk = cfg["k_known_value"] if k_known is None else k_known
        self.k_known = cfg["k_loss_h"] if kk is None else kk
        self.est_beta = cfg["est_beta"] if est_beta is None else est_beta
        self.est_drift = cfg["est_drift"] if est_drift is None else est_drift
        # source waveforms
        waves, zones, names = [], [], []
        for kind, key, pname in [("power", "P", "e"), ("state", "s", "i"), ("count", "count", "c")]:
            if kind in self.model.split("_"):
                for m in range(M):
                    waves.append((ds.get("sched_obs") or sch)[key][m])
                    zones.append(m)
                    names.append(f"{pname}{m + 1}")
        self.src_names = names
        self.src_zone = np.array(zones)
        self.n_src = len(names)
        # background basis
        self.knots = ds["knots"]
        h = cfg["bg_knot_h"] * 60.0
        nk = len(self.knots)
        self.n_groups = int(np.ceil((2 * h + TAIL_MIN) / h)) + 1
        G = np.zeros((self.n_groups, self.T))
        self.win = []
        t = np.arange(self.T, dtype=float)
        for j in range(nk):
            lo = 0 if j == 0 else int(self.knots[j - 1])
            hi_sup = self.T if j == nk - 1 else int(min(self.T, self.knots[j + 1]))
            e = np.zeros(nk)
            e[j] = 1.0
            seg = slice(lo, hi_sup)
            G[j % self.n_groups, seg] += np.interp(t[seg], self.knots, e)
            w1 = self.T if j == nk - 1 else int(min(self.T, self.knots[j + 1] + TAIL_MIN))
            a = max(0, int(np.floor((lo - self.t0) / self.f)))
            b = min(self.Tlog, int(np.ceil((w1 - self.t0) / self.f)))
            self.win.append((a, b, j % self.n_groups))
        self.U = np.vstack([np.array(waves)] + [G]) if waves else G
        self.nl_names = self._nl_names()
        self._cache = {}
        self._static = {}
        self.weights = None   # (n_s, Tlog) row weights 1/sigma_t (heteroscedastic GLS), or None
        self.wtoken = 0

    def set_weights(self, w):
        self.weights = None if w is None else np.asarray(w, float)
        self.wtoken += 1

    # ----- nonlinear parameter handling -----
    def _nl_names(self):
        nm = []
        if self.est_beta == "per_machine":
            nm += [f"logbeta{m + 1}" for m in range(self.M)]
        else:
            nm += ["logbeta"]
        if self.est_k:
            nm += ["k"]
        if self.n_ff > 1:
            nm += ["logbeta_ff"]
        return nm

    def bounds(self):
        lo, hi = [], []
        for n in self.nl_names:
            if n.startswith("logbeta"):
                lo.append(np.log(0.2))
                hi.append(np.log(300.0))
            elif n == "k":
                lo.append(0.0)
                hi.append(5.0)
        return np.array(lo), np.array(hi)

    def unpack(self, th):
        th = np.asarray(th, float)
        i = 0
        if self.est_beta == "per_machine":
            beta = np.exp(th[:self.M])
            i = self.M
        else:
            beta = np.full(self.M, np.exp(th[0]))
            i = 1
        k = self.k_known
        if self.est_k:
            k = th[i]
            i += 1
        bff = self.cfg["beta_ff"]
        if self.n_ff > 1:
            bff = np.exp(th[i])
        return beta, k, bff

    def start_points(self):
        """Fixed multistart points (independent of the truth): beta starts paired with beta_ff starts."""
        pts = []
        for b0, bff0 in zip(self.cfg["beta_start_grid"], self.cfg["beta_ff_start_grid"]):
            p = [np.log(b0)] * (self.M if self.est_beta == "per_machine" else 1)
            if self.est_k:
                p.append(self.cfg["k_start"])
            if self.n_ff > 1:
                p.append(np.log(bff0))
            pts.append(np.array(p))
        return pts

    # ----- simulation of regressors -----
    def simulate(self, th):
        key = tuple(np.round(np.asarray(th, float), 12))
        if key in self._cache:
            return self._cache[key]
        beta, k, bff = self.unpack(th)
        systems = sim.build_systems(self.M, self.n_ff, self.V, self.ff_of, beta, bff, self.lam, k,
                                    self.cfg["V_total"])
        nreg = len(systems)
        ncols = self.U.shape[0]
        inj = np.zeros((nreg, self.nz, ncols))
        for j in range(self.n_src):
            inj[:, self.src_zone[j], j] = 1.0 / self.V[self.src_zone[j]]
        for r in range(nreg):
            inj[r, self.M:, self.n_src:] = (systems[r]["Qc"] / self.V[self.M:])[:, None]
        out = sim.simulate_columns(systems, self.regime, self.U, inj, self.zones)
        n = self.Tlog * self.f
        out = out[:, :, self.t0:self.t0 + n].reshape(self.n_s, ncols, self.Tlog, self.f).mean(axis=3)
        if len(self._cache) > 6:
            self._cache.pop(next(iter(self._cache)))
        self._cache[key] = out
        return out

    def design(self, th, phi, mask=None, sources=True):
        return Design(self, self.simulate(th), phi, mask, sources)


def whiten(x, phi):
    """AR(1) prewhitening along the last axis; phi broadcast over the sensor axis (axis -2)."""
    w = np.array(x, float, copy=True)
    w[..., 1:] -= phi[:, None] * x[..., :-1]
    w[..., 0] = 0.0
    return w


class DesignNumpy:
    """Prewhitened, masked design: dense columns D (sources, offsets, drift) and local background
    columns stored as interleaved group series gw[g] restricted to non-overlapping windows."""

    def __init__(self, prob, out, phi, mask=None, sources=True):
        n_s, Tl = prob.n_s, prob.Tlog
        phi = np.asarray(phi, float)
        if mask is None:
            mask = np.ones(Tl, bool)
        mask = mask.copy()
        # whitening mixes t-1 into t: drop the first row of every contiguous block
        first = mask & ~np.r_[False, mask[:-1]]
        mask[first] = False
        mask[0] = False
        self.mask = mask
        mf = mask.astype(float)[None, :]
        Wt = np.ones((n_s, Tl)) if prob.weights is None else prob.weights
        self.Wt = Wt
        self.wmf = mf
        skey = (tuple(np.round(phi, 12)), mask.tobytes(), prob.wtoken)
        st = prob._static.get(skey)
        if st is None:
            ycol = whiten(prob.y * Wt, phi) * mf
            cols, names = [], []
            # Offsets: one per sensor. Exactly confounded with the background level only when k_loss = 0
            # is imposed (then the first sensor is the anchor); with k > 0 the background enters with a
            # regime-dependent gain lambda/(lambda+k) and is separable from a constant offset.
            s0 = 1 if (not prob.est_k and prob.k_known == 0) else 0
            for s in range(s0, n_s):
                ind = np.zeros((n_s, Tl))
                ind[s] = 1.0
                cols.append(whiten(ind * Wt, phi) * mf)
                names.append(f"off_{s}")
            if prob.est_drift:
                tw = (np.arange(Tl) * prob.f) / (7 * 1440.0)
                for s in range(s0, n_s):
                    ind = np.zeros((n_s, Tl))
                    ind[s] = tw - tw.mean()
                    cols.append(whiten(ind * Wt, phi) * mf)
                    names.append(f"drift_{s}")
            st = (ycol, cols, names)
            if len(prob._static) > 8:
                prob._static.pop(next(iter(prob._static)))
            prob._static[skey] = st
        self.y = st[0]
        cols, names = [], []
        if sources:
            src = whiten((out[:, :prob.n_src, :] * Wt[:, None, :]).transpose(1, 0, 2), phi) * mf[None]
            cols += list(src)
            names += prob.src_names
        self.n_src = prob.n_src if sources else 0
        cols += st[1]
        names += st[2]
        self.D = np.array(cols) if cols else np.zeros((0, n_s, Tl))
        self.nD = len(cols)
        self.D2 = self.D.reshape(self.nD, -1)
        self.names = names
        self.gw = whiten((out[:, prob.n_src:, :] * Wt[:, None, :]).transpose(1, 0, 2), phi) * mf[None]
        self.ng = self.gw.shape[0]
        csum = np.concatenate([np.zeros((self.ng, 1)), np.cumsum((self.gw ** 2).sum(axis=1), axis=1)], axis=1)
        self.bg = []
        for j, (a, b, g) in enumerate(prob.win):
            if b <= a or mask[a:b].sum() == 0:
                continue
            nrm2 = csum[g, b] - csum[g, a]
            if nrm2 <= 1e-12 * mask[a:b].sum() * n_s:
                continue
            self.bg.append((a, b, g, j))
        self.nB = len(self.bg)
        self.p = self.nD + self.nB
        self.n = int(mask.sum()) * n_s
        # overlapping pairs of kept background columns (different groups)
        self.pairs = []
        for jj in range(self.nB):
            a, b, g, _ = self.bg[jj]
            for kk in range(jj + 1, min(self.nB, jj + 2 * self.ng)):
                a2, b2, g2, _ = self.bg[kk]
                lo, hi = max(a, a2), min(b, b2)
                if hi > lo and g2 != g:
                    self.pairs.append((jj, kk, lo, hi, g, g2))

    def _win_sums(self, arr2d_by_group):
        """arr2d_by_group[g] : (..., Tl) series; returns (..., nB) window sums for kept columns."""
        res = []
        cs = {}
        for jj, (a, b, g, _) in enumerate(self.bg):
            if g not in cs:
                x = arr2d_by_group(g)
                cs[g] = np.concatenate([np.zeros(x.shape[:-1] + (1,)), np.cumsum(x, axis=-1)], axis=-1)
            res.append(cs[g][..., b] - cs[g][..., a])
        return np.stack(res, axis=-1) if res else np.zeros((0,))

    def normal_eq(self, y=None):
        y = self.y if y is None else y
        nD, nB = self.nD, self.nB
        p = nD + nB
        G = np.zeros((p, p))
        b = np.zeros(p)
        G[:nD, :nD] = self.D2 @ self.D2.T
        b[:nD] = self.D2 @ y.ravel()
        if nB:
            if nD:
                G[:nD, nD:] = self._win_sums(lambda g: np.einsum("dst,st->dt", self.D, self.gw[g]))
                G[nD:, :nD] = G[:nD, nD:].T
            b[nD:] = self._win_sums(lambda g: (y * self.gw[g]).sum(axis=0))
            diag = self._win_sums(lambda g: (self.gw[g] ** 2).sum(axis=0))
            G[np.arange(nD, p), np.arange(nD, p)] = diag
            cs = {}
            for jj, kk, lo, hi, g, g2 in self.pairs:
                key = (g, g2)
                if key not in cs:
                    x = (self.gw[g] * self.gw[g2]).sum(axis=0)
                    cs[key] = np.r_[0.0, np.cumsum(x)]
                v = cs[key][hi] - cs[key][lo]
                G[nD + jj, nD + kk] = G[nD + kk, nD + jj] = v
        return G, b, float((y * y).sum())

    def Xt(self, v):
        """X' v for a (n_s, Tl) array v."""
        out = np.zeros(self.p)
        out[:self.nD] = self.D2 @ v.ravel()
        if self.nB:
            out[self.nD:] = self._win_sums(lambda g: (v * self.gw[g]).sum(axis=0))
        return out

    def predict(self, theta):
        yh = np.tensordot(theta[:self.nD], self.D, axes=(0, 0)) if self.nD else np.zeros_like(self.y)
        yh = np.array(yh, float)
        coef = np.zeros((self.ng, self.y.shape[1]))
        for jj, (a, b, g, _) in enumerate(self.bg):
            coef[g, a:b] = theta[self.nD + jj]
        yh += np.einsum("gt,gst->st", coef, self.gw)
        return yh

    def dyn_pred(self, prob, out, theta, phi):
        """Whitened, masked prediction of the theta_nl-dependent part (sources + background) using
        raw regressor output `out` (e.g. at a perturbed theta_nl) and this design's column layout."""
        ns = self.n_src
        yr = np.einsum("j,sjt->st", theta[:ns], out[:, :ns, :]) if ns else np.zeros((prob.n_s, prob.Tlog))
        coef = np.zeros((self.ng, prob.Tlog))
        for jj, (a, b, g, _) in enumerate(self.bg):
            coef[g, a:b] = theta[self.nD + jj]
        yr = yr + np.einsum("gt,sgt->st", coef, out[:, prob.n_src:, :])
        return whiten(yr * self.Wt, np.asarray(phi, float)) * self.wmf


from numba import njit  # noqa: E402  (JIT normal equations; DesignNumpy is the reference implementation)


@njit(cache=True)
def _row(out, y, phi, w, s, t, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD, vals, idx):
    """Non-zero entries of the weighted-then-whitened design row (s, t): W_t x_t - phi W_{t-1} x_{t-1}.
    Returns count and the corresponding value of y."""
    w1 = w[s, t]
    w0 = w[s, t - 1]
    ph = phi[s]
    k = 0
    for j in range(nsrc_used):
        vals[k] = w1 * out[s, src0 + j, t] - ph * w0 * out[s, src0 + j, t - 1]
        idx[k] = j
        k += 1
    if s >= s0:
        vals[k] = w1 - ph * w0
        idx[k] = nsrc_used + s - s0
        k += 1
        if has_drift:
            vals[k] = w1 * tau[t] - ph * w0 * tau[t - 1]
            idx[k] = nsrc_used + n_off + s - s0
            k += 1
    for q in range(act.shape[1]):
        c = act[t, q]
        if c < 0:
            break
        g = bg_g[c]
        vals[k] = w1 * out[s, ng_off + g, t] - ph * w0 * out[s, ng_off + g, t - 1]
        idx[k] = nD + c
        k += 1
    return k, w1 * y[s, t] - ph * w0 * y[s, t - 1]


@njit(cache=True)
def _normal_eq(out, y, phi, w, m, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD, p):
    G = np.zeros((p, p))
    b = np.zeros(p)
    yy = 0.0
    n_s = out.shape[0]
    Tl = out.shape[2]
    vals = np.empty(p)
    idx = np.empty(p, np.int64)
    for s in range(n_s):
        for t in range(1, Tl):
            if not m[t]:
                continue
            k, yv = _row(out, y, phi, w, s, t, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g,
                         nD, vals, idx)
            yy += yv * yv
            for a in range(k):
                ia = idx[a]
                va = vals[a]
                b[ia] += va * yv
                G[ia, ia] += va * va
                for c in range(a + 1, k):
                    G[ia, idx[c]] += va * vals[c]
    for a in range(p):
        for c in range(a + 1, p):
            v = G[a, c] + G[c, a]
            G[a, c] = v
            G[c, a] = v
    return G, b, yy


@njit(cache=True)
def _xt(out, v, phi, w, m, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD, p):
    """X' v for an already whitened-weighted array v (n_s, Tl)."""
    res = np.zeros(p)
    n_s = out.shape[0]
    Tl = out.shape[2]
    vals = np.empty(p)
    idx = np.empty(p, np.int64)
    for s in range(n_s):
        for t in range(1, Tl):
            if not m[t]:
                continue
            k, _ = _row(out, v, phi, w, s, t, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD,
                        vals, idx)
            vt = v[s, t]
            for a in range(k):
                res[idx[a]] += vals[a] * vt
    return res


@njit(cache=True)
def _pred(out, theta, phi, w, m, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD, p, static):
    """Whitened, weighted prediction X theta; static=False drops offset/drift columns."""
    n_s = out.shape[0]
    Tl = out.shape[2]
    yh = np.zeros((n_s, Tl))
    vals = np.empty(p)
    idx = np.empty(p, np.int64)
    for s in range(n_s):
        for t in range(1, Tl):
            if not m[t]:
                continue
            k, _ = _row(out, yh, phi, w, s, t, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g,
                        nD, vals, idx)
            acc = 0.0
            for a in range(k):
                ia = idx[a]
                if (not static) and ia >= nsrc_used and ia < nD:
                    continue
                acc += vals[a] * theta[ia]
            yh[s, t] = acc
    return yh


@njit(cache=True)
def _block_scores(out, r, phi, w, m, block, nb, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g,
                  nD, p):
    """Sum over rows in each time block (all sensors) of x_row * r_row (whitened residual r)."""
    S = np.zeros((nb, p))
    n_s = out.shape[0]
    Tl = out.shape[2]
    vals = np.empty(p)
    idx = np.empty(p, np.int64)
    for s in range(n_s):
        for t in range(1, Tl):
            if not m[t]:
                continue
            k, _ = _row(out, r, phi, w, s, t, nsrc_used, src0, ng_off, s0, n_off, has_drift, tau, act, bg_g, nD,
                        vals, idx)
            rt = r[s, t]
            bb = block[t]
            for a in range(k):
                S[bb, idx[a]] += vals[a] * rt
    return S


class Design:
    """Prewhitened (AR(1) per sensor), weighted and masked design, evaluated by JIT kernels without
    materialising the design matrix. Column order: sources, offsets, drift terms, background knots.
    Numerically equivalent to DesignNumpy (checked in checks.json)."""

    def __init__(self, prob, out, phi, mask=None, sources=True):
        n_s, Tl = prob.n_s, prob.Tlog
        self.phi = np.ascontiguousarray(phi, float)
        if mask is None:
            mask = np.ones(Tl, bool)
        mask = mask.copy()
        first = mask & ~np.r_[False, mask[:-1]]
        mask[first] = False
        mask[0] = False
        self.mask = mask
        w = np.ones((n_s, Tl)) if prob.weights is None else prob.weights
        self.w = np.ascontiguousarray(w, float)
        self.out = np.ascontiguousarray(out)
        self.yraw = np.ascontiguousarray(prob.y, float)
        self.n_src = prob.n_src if sources else 0
        self.src0 = 0
        self.ng_off = prob.n_src
        self.s0 = 1 if (not prob.est_k and prob.k_known == 0) else 0
        self.n_off = n_s - self.s0
        self.has_drift = bool(prob.est_drift)
        tw = (np.arange(Tl) * prob.f) / (7 * 1440.0)
        self.tau = tw - tw.mean()
        self.nD = self.n_src + self.n_off * (2 if self.has_drift else 1)
        self.names = (prob.src_names[:self.n_src] + [f"off_{s}" for s in range(self.s0, n_s)]
                      + ([f"drift_{s}" for s in range(self.s0, n_s)] if self.has_drift else []))
        ng = out.shape[1] - prob.n_src
        self.ng = ng
        gabs = np.abs(out[:, prob.n_src:, :]).max(axis=0)  # (ng, Tl)
        self.bg = []
        for j, (a, b, g) in enumerate(prob.win):
            if b <= a or mask[a:b].sum() == 0:
                continue
            if gabs[g, a:b][mask[a:b]].max(initial=0.0) < 1e-9:
                continue
            self.bg.append((a, b, g, j))
        self.nB = len(self.bg)
        self.p = self.nD + self.nB
        self.n = int(mask.sum()) * n_s
        cover = np.zeros(Tl, int)
        for (a, b, g, j) in self.bg:
            cover[a:b] += 1
        K = max(int(cover.max()), 1)
        act = -np.ones((Tl, K), np.int64)
        fill = np.zeros(Tl, int)
        for c, (a, b, g, j) in enumerate(self.bg):
            act[np.arange(a, b), fill[a:b]] = c
            fill[a:b] += 1
        self.act = act
        self.bg_g = np.array([g for (_, _, g, _) in self.bg] or [0], np.int64)
        self._y = None

    def _args(self):
        return (self.n_src, self.src0, self.ng_off, self.s0, self.n_off, self.has_drift, self.tau, self.act,
                self.bg_g, self.nD, self.p)

    @property
    def y(self):
        if self._y is None:
            yw = self.yraw * self.w
            yw[:, 1:] -= self.phi[:, None] * (self.yraw * self.w)[:, :-1]
            self._y = yw * self.mask[None, :]
        return self._y

    def normal_eq(self, y=None):
        if y is None:
            return _normal_eq(self.out, self.yraw, self.phi, self.w, self.mask, *self._args())
        G, _, _ = _normal_eq(self.out, self.yraw, self.phi, self.w, self.mask, *self._args())
        return G, self.Xt(y), float((y * y).sum())

    def block_scores(self, r, block, nb):
        return _block_scores(self.out, np.ascontiguousarray(r, float), self.phi, self.w, self.mask,
                             np.ascontiguousarray(block, np.int64), nb, *self._args())

    def Xt(self, v):
        return _xt(self.out, np.ascontiguousarray(v, float), self.phi, self.w, self.mask, *self._args())

    def predict(self, theta, static=True):
        return _pred(self.out, np.ascontiguousarray(theta, float), self.phi, self.w, self.mask, *self._args(), static)

    def dyn_pred(self, prob, out, theta, phi):
        """Prediction of the theta_nl-dependent part (sources + background) from regressor output `out`
        (e.g. at a perturbed theta_nl) using this design's column layout."""
        return _pred(np.ascontiguousarray(out), np.ascontiguousarray(theta, float), self.phi, self.w, self.mask,
                     *self._args(), False)


def solve_spd(G, b):
    s = np.sqrt(np.clip(np.diag(G), 1e-300, None))
    Gs = G / s[:, None] / s[None, :]
    try:
        c = cho_factor(Gs + 1e-13 * np.eye(len(b)), lower=False)
        th = cho_solve(c, b / s) / s
        Ginv = cho_solve(c, np.eye(len(b))) / s[:, None] / s[None, :]
    except np.linalg.LinAlgError:
        Ginv_s = np.linalg.pinv(Gs, rcond=1e-12)
        th = Ginv_s @ (b / s) / s
        Ginv = Ginv_s / s[:, None] / s[None, :]
    return th, Ginv


def lin_solve(des, y=None):
    G, b, yy = des.normal_eq(y)
    th, Ginv = solve_spd(G, b)
    rss = max(yy - b @ th, 1e-300)
    return th, Ginv, rss, G


def estimate_noise(prob, th_nl, mask=None):
    """AR(1) coefficient per sensor and heteroscedastic row weights from unweighted OLS residuals.

    Variance model per sensor: sigma_t^2 = c0 + c1 * yhat_t^2 (additive floor + proportional term),
    fitted by least squares to squared prewhitened residuals."""
    w_old = prob.weights
    prob.set_weights(None)
    des0 = prob.design(th_nl, np.zeros(prob.n_s), mask)
    th, _, _, _ = lin_solve(des0)
    yhat = des0.predict(th)
    r = des0.y - yhat
    m = des0.mask
    phi = np.zeros(prob.n_s)
    W = np.ones((prob.n_s, prob.Tlog))
    pair = m[1:] & m[:-1]
    for s in range(prob.n_s):
        a = r[s, 1:][pair]
        bprev = r[s, :-1][pair]
        phi[s] = np.clip((a * bprev).sum() / max((bprev * bprev).sum(), 1e-300), 0.0, 0.995)
        e = np.r_[0.0, r[s, 1:] - phi[s] * r[s, :-1]]
        yh = np.r_[yhat[s]]
        X = np.c_[np.ones(m.sum()), yh[m] ** 2]
        coef = np.linalg.lstsq(X, e[m] ** 2, rcond=None)[0]
        floor = 0.05 * np.mean(e[m] ** 2)
        var = np.maximum(coef[0] + coef[1] * yh ** 2, floor)
        W[s] = 1.0 / np.sqrt(var)
    prob.set_weights(w_old)
    return phi, W


def _fd_steps(prob):
    return np.array([1e-3 if n.startswith("logbeta") else 1e-3 for n in prob.nl_names])


def _sens(prob, des, th, lin, phi, h, hi):
    """Numerical sensitivities d(yhat)/d(theta_nl) (whitened), forward differences."""
    base = des.dyn_pred(prob, prob.simulate(th), lin, phi)
    dY = []
    for q in range(len(th)):
        tq = th.copy()
        step = h[q] if tq[q] + h[q] <= hi[q] else -h[q]
        tq[q] += step
        dY.append((des.dyn_pred(prob, prob.simulate(tq), lin, phi) - base) / step)
    return dY


def gauss_newton(prob, th0, phi, mask=None, maxit=15, tol=1e-5):
    lo, hi = prob.bounds()
    th = np.clip(np.asarray(th0, float), lo, hi)
    des = prob.design(th, phi, mask)
    lin, Ginv, rss, G = lin_solve(des)
    nfev = 1
    mu = 1e-3
    h = _fd_steps(prob)
    converged = False
    stop = "maxit"
    for it in range(maxit):
        yh = des.predict(lin)
        r = des.y - yh
        dY = _sens(prob, des, th, lin, phi, h, hi)
        nfev += len(th)
        XtdY = np.array([des.Xt(d) for d in dY]).T
        AtA = np.array([[(di * dj).sum() for dj in dY] for di in dY]) - XtdY.T @ Ginv @ XtdY
        Atr = np.array([(d * r).sum() for d in dY])
        accepted = False
        for _ in range(8):
            Hm = AtA + mu * np.diag(np.diag(AtA) + 1e-12)
            try:
                dth = np.linalg.solve(Hm, Atr)
            except np.linalg.LinAlgError:
                dth = np.linalg.lstsq(Hm, Atr, rcond=None)[0]
            th_new = np.clip(th + dth, lo, hi)
            des_new = prob.design(th_new, phi, mask)
            lin_new, Ginv_new, rss_new, G_new = lin_solve(des_new)
            nfev += 1
            if rss_new <= rss * (1 + 1e-12):
                accepted = True
                break
            mu *= 10.0
        if not accepted:
            converged = True
            stop = "no_descent"
            break
        small = np.max(np.abs(th_new - th)) < tol or (rss - rss_new) < 1e-10 * rss
        th, des, lin, Ginv, rss, G = th_new, des_new, lin_new, Ginv_new, rss_new, G_new
        mu = max(mu / 5.0, 1e-6)
        if small:
            converged = True
            stop = "small_step"
            break
    return dict(th=th, des=des, lin=lin, Ginv=Ginv, rss=rss, G=G, nfev=nfev, converged=converged, stop=stop)


HAC_BLOCK_MIN = 120   # min; time-block length for the HAC sandwich covariance
HAC_LAGS = 3          # neighbouring blocks with Bartlett weights (covers ~6-8 h error correlation)


def covariance(prob, res, phi, mask=None, hac=True, extra_dY=None):
    """Asymptotic covariance of [linear params, nonlinear params (, extra params)] at the solution.
    extra_dY: optional list of additional whitened sensitivity arrays (e.g. log node gains), appended
    after the nonlinear parameters; the HAC sandwich then includes their uncertainty."""
    th, des, lin = res["th"], res["des"], res["lin"]
    lo, hi = prob.bounds()
    h = _fd_steps(prob)
    dY = list(_sens(prob, des, th, lin, phi, h, hi)) + list(extra_dY or [])
    XtdY = np.array([des.Xt(d) for d in dY]).T
    dd = np.array([[(di * dj).sum() for dj in dY] for di in dY])
    p1 = des.p
    q = len(dY)
    JJ = np.zeros((p1 + q, p1 + q))
    JJ[:p1, :p1] = res["G"]
    JJ[:p1, p1:] = XtdY
    JJ[p1:, :p1] = XtdY.T
    JJ[p1:, p1:] = dd
    dof = max(des.n - p1 - q, 1)
    sigma2 = res["rss"] / dof
    _, JJinv = solve_spd(JJ, np.zeros(p1 + q))
    if not hac or not hasattr(des, "block_scores"):
        return sigma2 * JJinv, sigma2, JJ, dY
    # Heteroscedasticity- and autocorrelation-consistent (HAC) sandwich: scores summed over time blocks
    # of HAC_BLOCK_MIN minutes across all sensors (captures residual autocorrelation and common-mode
    # errors), Bartlett weights over HAC_LAGS neighbouring blocks.
    r = des.y - des.predict(lin)
    bl = max(1, int(round(HAC_BLOCK_MIN / prob.f)))
    block = np.arange(prob.Tlog) // bl
    nb = int(block[-1]) + 1
    Sb = np.zeros((nb, p1 + q))
    Sb[:, :p1] = des.block_scores(r, block, nb)
    for qq, d in enumerate(dY):
        Sb[:, p1 + qq] = np.bincount(block, weights=(d * r).sum(axis=0), minlength=nb)
    meat = Sb.T @ Sb
    for lag in range(1, HAC_LAGS + 1):
        wl = 1.0 - lag / (HAC_LAGS + 1.0)
        X = Sb[lag:].T @ Sb[:-lag]
        meat += wl * (X + X.T)
    meat *= dof / max(dof, 1)  # (no small-sample inflation)
    cov = JJinv @ meat @ JJinv
    return cov, sigma2, JJ, dY


def fit(prob, mask=None, noise_fixed=None, maxit=15):
    """Feasible GLS fit (AR(1) prewhitening + heteroscedastic weights). Returns estimates and SEs."""
    n_s = prob.n_s
    nfev = 0

    def distinct(ths):
        out = []
        for t in ths:
            if all(np.max(np.abs(t - u)) > 1e-3 for u in out):
                out.append(t)
        return out

    starts = prob.start_points()
    if noise_fixed is None:
        # Stage A (unweighted, no prewhitening): short Gauss-Newton from EVERY start
        prob.set_weights(None)
        resA = [gauss_newton(prob, p0, np.zeros(n_s), mask, maxit=3) for p0 in starts]
        nfev += sum(r["nfev"] for r in resA)
        bestA = min(resA, key=lambda r: r["rss"])
        phi, W = estimate_noise(prob, bestA["th"], mask)
        cand = distinct([r["th"] for r in sorted(resA, key=lambda r: r["rss"])])
    else:
        phi, W = noise_fixed
        cand = starts
    # Stage B: full Gauss-Newton under the common noise model from every distinct candidate;
    # keep the lowest weighted objective (true multistart)
    prob.set_weights(W)
    runs = [gauss_newton(prob, c, phi, mask, maxit=maxit) for c in cand]
    nfev += sum(r["nfev"] for r in runs)
    res = min(runs, key=lambda r: r["rss"])
    ths = np.array([r["th"] for r in runs])
    n_starts, start_spread = len(runs), float(np.max(np.ptp(ths, axis=0))) if len(runs) > 1 else 0.0
    if noise_fixed is None:
        phi2, W2 = estimate_noise(prob, res["th"], mask)
        if np.max(np.abs(phi2 - phi)) > 0.02 or np.max(np.abs(np.log(W2 / W))) > 0.2:
            phi, W = phi2, W2
            prob.set_weights(W)
            res2 = gauss_newton(prob, res["th"], phi, mask, maxit=6)
            nfev += res2["nfev"]
            res = res2
    cov, sigma2, JJ, _ = covariance(prob, res, phi, mask)
    nfev += len(res["th"])
    des = res["des"]
    p1 = des.p
    ns = des.n_src
    idx = list(range(ns)) + list(range(p1, p1 + len(res["th"])))
    est = np.r_[res["lin"][:ns], res["th"]]
    se = np.sqrt(np.clip(np.diag(cov)[idx], 0, None))
    names = prob.src_names[:ns] + prob.nl_names
    n, p = des.n, p1 + len(res["th"])
    # Gaussian log-likelihood of the weighted, whitened residuals (comparable across models with the
    # same noise model): -0.5 n log(RSS/n) + sum log w
    loglik_w = float(np.log(prob.weights[:, des.mask]).sum())
    return dict(names=names, est=est, se=se, cov=cov[np.ix_(idx, idx)], phi=phi, weights=W, sigma2=sigma2,
                rss=res["rss"], n=n, p=p, nfev=nfev, converged=bool(res["converged"]), stop=res["stop"],
                n_starts=n_starts, start_spread=start_spread,
                th_nl=res["th"], lin=res["lin"], bic=n * np.log(res["rss"] / n) - 2 * loglik_w + p * np.log(n),
                aic=n * np.log(res["rss"] / n) - 2 * loglik_w + 2 * p)


def _relgain_design(prob, th, logg, y0, W, phi):
    g = np.exp(logg)
    prob.y = y0 / g[:, None]
    prob.set_weights(W * g[:, None])
    des = prob.design(th, phi)
    lin, Ginv, rss, G = lin_solve(des)
    return des, lin, Ginv, rss, G


def fit_relgain(prob, anchor=0, maxit=40, tol=1e-6):
    """Blind relative calibration: each node's gain relative to an anchor node (gain 1) is estimated jointly
    with the emission and transport parameters.
    Exact reparametrisation: with gains g, the weighted residuals on the original scale equal those of the
    data y_j / g_j with weights w_j * g_j, so the variable-projection machinery is reused unchanged and the
    whitened response des.y = whiten(w * y) does not depend on g (objectives are comparable across g).
    Joint damped Gauss-Newton over (theta_nl, log g_j for j != anchor): the sensitivity of the whitened
    prediction to log g_j is node j's own predicted row (the row scales with g_j); sensitivities to theta_nl
    are finite differences as in gauss_newton; both are projected on the linear-parameter complement.
    The noise model (AR(1) phi, weights) is estimated at the unit-gain fit and then held fixed. Only the
    anchor's gain (one global scale) remains unidentified. SEs come from the HAC sandwich over
    [emission and background terms, theta_nl, log gains], so they include the gain-ratio uncertainty.
    Log gains are bounded to [-1, 1]; logg_at_bound flags fits that reach the bound."""
    y0 = np.array(prob.y, float, copy=True)
    base = fit(prob)
    phi, W = base["phi"], base["weights"]
    n_s = prob.n_s
    free = [j for j in range(n_s) if j != anchor]
    th = np.asarray(base["th_nl"], float)
    logg = np.zeros(n_s)
    lo, hi = prob.bounds()
    h = _fd_steps(prob)
    des, lin, Ginv, rss, G = _relgain_design(prob, th, logg, y0, W, phi)
    mu, converged, stop, it = 1e-3, False, "maxit", 0
    for it in range(maxit):
        yh = des.predict(lin)
        r = des.y - yh
        dY = list(_sens(prob, des, th, lin, phi, h, hi))
        for j in free:
            d = np.zeros_like(yh)
            d[j] = yh[j]
            dY.append(d)
        XtdY = np.array([des.Xt(d) for d in dY]).T
        AtA = np.array([[(di * dj).sum() for dj in dY] for di in dY]) - XtdY.T @ Ginv @ XtdY
        Atr = np.array([(d * r).sum() for d in dY])
        q = len(th)
        accepted = False
        for _ in range(10):
            Hm = AtA + mu * np.diag(np.diag(AtA) + 1e-12)
            try:
                step = np.linalg.solve(Hm, Atr)
            except np.linalg.LinAlgError:
                step = np.linalg.lstsq(Hm, Atr, rcond=None)[0]
            th_new = np.clip(th + step[:q], lo, hi)
            logg_new = logg.copy()
            logg_new[free] = np.clip(logg[free] + step[q:], -1.0, 1.0)
            des_n, lin_n, Ginv_n, rss_n, G_n = _relgain_design(prob, th_new, logg_new, y0, W, phi)
            if rss_n <= rss * (1 + 1e-12):
                accepted = True
                break
            mu *= 10.0
        if not accepted:
            converged, stop = True, "no_descent"
            break
        small = max(np.max(np.abs(th_new - th)), np.max(np.abs(logg_new - logg))) < tol or (rss - rss_n) < 1e-12 * rss
        th, logg, des, lin, Ginv, rss, G = th_new, logg_new, des_n, lin_n, Ginv_n, rss_n, G_n
        mu = max(mu / 5.0, 1e-7)
        if small:
            converged, stop = True, "small_step"
            break
    res = dict(th=th, des=des, lin=lin, Ginv=Ginv, rss=rss, G=G)
    yh = des.predict(lin)
    gcols = []
    for j in free:
        d = np.zeros_like(yh)
        d[j] = yh[j]
        gcols.append(d)
    # HAC covariance of [linear, theta_nl, log gains]: the emission SEs include the gain-ratio uncertainty
    cov, sigma2, JJ, _ = covariance(prob, res, phi, None, extra_dY=gcols)
    ns = des.n_src
    q = len(th)
    idx = list(range(ns)) + list(range(des.p, des.p + q))
    gidx = list(range(des.p + q, des.p + q + len(free)))
    est_v = np.r_[lin[:ns], th]
    se = np.sqrt(np.clip(np.diag(cov)[idx], 0, None))
    se_logg = np.zeros(n_s)
    se_logg[free] = np.sqrt(np.clip(np.diag(cov)[gidx], 0, None))
    names = prob.src_names[:ns] + prob.nl_names
    prob.y = y0
    prob.set_weights(W)
    return dict(names=names, est=est_v, se=se, cov=cov[np.ix_(idx, idx)], gains=np.exp(logg), se_logg=se_logg,
                logg_at_bound=bool(np.any(np.abs(logg[free]) >= 1.0 - 1e-9)), n_iter=it + 1,
                converged=converged, stop=stop, phi=phi, base_est=base["est"], base_se=base["se"],
                base_converged=base["converged"])


def holdout_rmse(prob, fitres, test_mask):
    """Held-out error: freeze emission and nonlinear parameters from the training fit, re-estimate
    only nuisance terms (background, offsets, drift) on the test block, report RMSE in ug/m3 of the
    unwhitened residual."""
    th = fitres["th_nl"]
    phi0 = np.zeros(prob.n_s)
    w_old = prob.weights
    prob.set_weights(None)
    des_full = prob.design(th, phi0, test_mask, sources=True)
    ns = des_full.n_src
    theta = np.zeros(des_full.p)
    theta[:ns] = fitres["lin"][:ns]
    src_pred = des_full.predict(theta)
    des_nuis = prob.design(th, phi0, test_mask, sources=False)
    ytil = des_nuis.y - src_pred
    th_n, _, rss, _ = lin_solve(des_nuis, ytil)
    prob.set_weights(w_old)
    return float(np.sqrt(rss / des_nuis.n))


def profile(prob, fitres, beta_grid, k_grid=None, params=("e1", "i1"), n_vals=61):
    """Profile likelihood for selected linear parameters and for beta (and k).

    The linear-parameter profile at fixed nonlinear parameters is exactly quadratic:
    RSS(v) = RSS_min(theta_nl) + (v - hat v(theta_nl))^2 / [G^-1]_jj; the profile is then minimised
    over the nonlinear grid. Deviance = n log(RSS/RSS_min).
    """
    from scipy.optimize import minimize_scalar
    phi = fitres["phi"]
    th_hat = fitres["th_nl"]
    names_nl = prob.nl_names
    kidx = names_nl.index("k") if "k" in names_nl else None
    beta_grid = np.unique(np.r_[beta_grid, np.exp(th_hat[0])])
    pos = {p: prob.src_names.index(p) for p in params if p in prob.src_names}

    def solve_at(lb, kv):
        th = th_hat.copy()
        th[0] = lb
        if kv is not None:
            th[kidx] = kv
        lin, Ginv, rss, _ = lin_solve(prob.design(th, phi))
        return rss, lin, Ginv

    # beta profile: k (if estimated) re-optimised continuously at every beta; other nonlinear
    # parameters (beta_ff) held at their estimates
    grid_rss = np.zeros(len(beta_grid))
    lin_hat = {p: np.zeros(len(beta_grid)) for p in params}
    cjj = {p: np.zeros(len(beta_grid)) for p in params}
    for a, bt in enumerate(beta_grid):
        kv = None
        if kidx is not None:
            k0 = th_hat[kidx]
            r = minimize_scalar(lambda kk: solve_at(np.log(bt), kk)[0], bounds=(max(0.0, k0 - 0.6), k0 + 0.6),
                                method="bounded", options=dict(xatol=1e-4))
            kv = r.x
        rss, lin, Ginv = solve_at(np.log(bt), kv)
        grid_rss[a] = rss
        for p, j in pos.items():
            lin_hat[p][a] = lin[j]
            cjj[p][a] = Ginv[j, j]
    if k_grid is not None and kidx is not None:
        k_grid = np.unique(np.r_[k_grid, th_hat[kidx]])
        k_rss = []
        for kv in k_grid:
            r = minimize_scalar(lambda lb: solve_at(lb, kv)[0], bounds=(np.log(0.2), np.log(300.0)),
                                method="bounded", options=dict(xatol=1e-4))
            k_rss.append(solve_at(r.x, kv)[0])
        k_rss = np.array(k_rss)
    else:
        k_grid = None
    grid_rss = grid_rss[:, None]
    lin_hat = {p: v[:, None] for p, v in lin_hat.items()}
    cjj = {p: v[:, None] for p, v in cjj.items()}
    rss_min = min(grid_rss.min(), fitres["rss"])
    n = fitres["n"]
    out = dict(beta_grid=list(map(float, beta_grid)),
               beta_profile_deviance=(n * np.log(grid_rss.min(axis=1) / rss_min)).tolist())
    if k_grid is not None:
        rss_min = min(rss_min, k_rss.min())
        out["beta_profile_deviance"] = (n * np.log(grid_rss.min(axis=1) / rss_min)).tolist()
        out["k_grid"] = list(map(float, k_grid))
        out["k_profile_deviance"] = (n * np.log(k_rss / rss_min)).tolist()
    out["note"] = ("working-likelihood profile (AR(1)-prewhitened, weighted Gaussian); its curvature matches the "
                   "model-based SE, not the HAC SE")
    for p, j in pos.items():
        v0 = fitres["est"][fitres["names"].index(p)]
        se = fitres["se"][fitres["names"].index(p)]
        span = max(6 * se, 0.5 * abs(v0))
        vals = np.linspace(v0 - span, v0 + span, n_vals)
        rss_v = np.min(grid_rss[None] + (vals[:, None, None] - lin_hat[p][None]) ** 2 / cjj[p][None],
                       axis=(1, 2))
        out[f"{p}_values"] = vals.tolist()
        out[f"{p}_profile_deviance"] = (n * np.log(rss_v / rss_min)).tolist()
    return out


# --------------------------------------------------------------------------------------------
# Fisher information at the truth
# --------------------------------------------------------------------------------------------
def block_ar1_noise(sd, phi, f, quant):
    """Variance and lag-1 correlation of f-sample block means of AR(1)+white quantisation noise."""
    idx = np.arange(f)
    lag = idx[None, :] - idx[:, None]
    var = sd ** 2 * (phi ** np.abs(lag)).sum() / f ** 2 + (quant ** 2 / 12.0) / f
    cov1 = sd ** 2 * (phi ** (lag + f)).sum() / f ** 2
    return var, cov1 / var


def fim_at_truth(cfg, ds):
    """Fisher information of the analyst's model evaluated at the true parameters, true lambda,
    no gain error; noise approximated as AR(1) at the logging interval. Returns CRB relative SEs,
    correlation matrix and condition number of the interest block (Schur complement over nuisance)."""
    prob = Problem(cfg, ds, model="power_state", lam=cfg["lam_regimes_h"])
    tp = ds["truth"]
    M = cfg["M"]
    th = []
    if prob.est_beta == "per_machine":
        th += list(np.log(ds["beta_vec"]))
    else:
        th += [np.log(ds["beta_vec"].mean())]
    if prob.est_k:
        th.append(cfg["k_loss_h"])
    if prob.n_ff > 1:
        th.append(np.log(cfg["beta_ff"]))
    th = np.array(th)
    var_u, rho = block_ar1_noise(1.0, cfg["noise_phi"], cfg["logging_min"], 0.0)
    f = cfg["logging_min"]
    Cd = ds["C"][:, prob.t0:prob.t0 + prob.Tlog * f].reshape(prob.n_s, prob.Tlog, f).mean(axis=2)
    var_t = var_u * (cfg["noise_add"] ** 2 + (cfg["noise_cv"] * Cd) ** 2) + cfg["quant"] ** 2 / 12.0 / f
    prob.set_weights(1.0 / np.sqrt(var_t))
    phi = np.full(prob.n_s, rho)
    des = prob.design(th, phi)
    # true linear coefficients: sources, offsets (relative to anchor), background at knots
    lin = np.zeros(des.p)
    src_true = np.r_[tp["e"], tp["i"]]
    lin[:M * 2] = src_true
    B = ds["B"]
    for jj, (_, _, _, j) in enumerate(des.bg):
        lin[des.nD + jj] = B[int(min(max(prob.knots[j], 0), len(B) - 1))]
    res = dict(th=th, des=des, lin=lin, G=des.normal_eq()[0], rss=1.0)
    _, _, JJ, _ = covariance(prob, res, phi, hac=False)
    sig_inn2 = 1 - rho ** 2
    F = JJ / sig_inn2
    p1 = des.p
    q = len(th)
    idx = list(range(2 * M)) + list(range(p1, p1 + q))
    scale = np.ones(p1 + q)
    scale[:2 * M] = np.where(src_true != 0, np.abs(src_true), 1.0)
    for qq, n in enumerate(prob.nl_names):
        if n == "k":
            scale[p1 + qq] = cfg["k_loss_h"] if cfg["k_loss_h"] > 0 else 1.0
    Fs = F * scale[:, None] * scale[None, :]
    _, Cinv = solve_spd(Fs, np.zeros(len(scale)))
    Ci = Cinv[np.ix_(idx, idx)]
    rel_se = np.sqrt(np.clip(np.diag(Ci), 0, None))
    FI = np.linalg.pinv(Ci, rcond=1e-15)
    FI = 0.5 * (FI + FI.T)
    ev = np.linalg.eigvalsh(FI)
    cond = float(ev.max() / max(ev.min(), 1e-300)) if ev.min() > 0 else float("inf")
    rank = int((ev > ev.max() * 1e-12).sum())
    d = np.sqrt(np.diag(Ci))
    corr = Ci / d[:, None] / d[None, :]
    names = [f"e{m + 1}" for m in range(M)] + [f"i{m + 1}" for m in range(M)] + prob.nl_names
    return dict(names=names, crb_rel_se=rel_se.tolist(), cond=cond, rank=rank, n_interest=len(idx),
                corr=corr.tolist(), noise_rho_logged=rho,
                note="fast noise only (AR(1)+proportional+additive); slow error, gain, drift, tracer error excluded")
