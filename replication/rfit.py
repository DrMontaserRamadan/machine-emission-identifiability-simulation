"""Independent replication: estimator.

Known to the analyst: P_m(t), s_m(t), ventilation regime sequence, regime air-change rates with
tracer error (lam_hat), NF volumes, hall volume, sensor noise spec (for weights).
Fitted: e_m, i_m (linear), sensor offsets (linear), background as a piecewise-linear 12-h knot basis
(linear), and log beta, log k (nonlinear, profiled by variable projection / Nelder-Mead).
Standard errors: sandwich on the full Jacobian (linear columns + finite-difference columns for
log beta, log k), with scores summed over sensors within non-overlapping time blocks (block
lengths 120 and 480 min) and, for comparison, the iid (model-based) SE.
"""
import numpy as np
from scipy.linalg.blas import dsyrk
from rsim import disc_mats, sim_cols, V_NF


class Problem:
    def __init__(self, d, knot_h=12, noise_cv=0.10, noise_add=1.0, fix_beta=None, fix_k=None, drop_zero=True):
        self.d = d
        P, s, reg, t0 = d["P"], d["s"], d["reg"], d["t0"]
        self.M = P.shape[1]
        self.T = reg.shape[0]
        self.t0 = t0
        self.Td = self.T - t0
        self.rows = np.asarray(d["rows"], np.int64)
        self.S = len(self.rows)
        y = d["y"]
        # fixed weights from the sensor noise spec applied to a 15-min smoothed reading
        ker = np.ones(15) / 15
        ysm = np.column_stack([np.convolve(y[:, j], ker, mode="same") for j in range(self.S)])
        w = 1.0 / (noise_cv * np.maximum(ysm, 0) + noise_add) ** 2
        if drop_zero:  # readings at the firmware floor (0) are censored: give them zero weight
            w = np.where(y == 0, 0.0, w)
        self.sw = np.sqrt(w.T.reshape(-1))           # sensor-major ordering
        self.w0 = w.T.reshape(-1).copy()
        self.noise_cv, self.noise_add = noise_cv, noise_add
        self.yv = y.T.reshape(-1)
        self.yw = self.yv * self.sw
        # background knots (data period); flat before the first knot
        tk = np.arange(0, self.Td + 1, knot_h * 60)
        if tk[-1] < self.Td - 1:
            tk = np.append(tk, self.Td - 1)
        self.K = len(tk)
        tt = np.arange(self.T) - t0
        H = np.zeros((self.T, self.K))
        for j in range(self.K):
            e = np.zeros(self.K)
            e[j] = 1
            H[:, j] = np.interp(tt, tk, e)  # np.interp holds end values flat outside
        M = self.M
        self.U = np.ascontiguousarray(np.column_stack([P, s, H]))
        self.slot = np.array(list(range(M)) + list(range(M)) + [M] * self.K, np.int64)
        self.n_sim = 2 * M + self.K
        self.p_lin = self.n_sim + self.S
        self.X = np.zeros((self.S * self.Td, self.p_lin), order="F")
        self.reg = np.asarray(reg, np.int64)
        self.lam_hat = d["lam_hat"]
        self.fix_beta, self.fix_k = fix_beta, fix_k
        self.n_eval = 0

    def build(self, lb, lk):
        Ad, Gd = disc_mats(np.exp(lb), np.exp(lk), self.lam_hat)
        sim_cols(Ad, Gd, self.reg, self.slot, self.U, self.rows, self.t0, self.X, 0)
        for j in range(self.S):
            self.X[:, self.n_sim + j] = 0.0
            self.X[j * self.Td:(j + 1) * self.Td, self.n_sim + j] = 1.0
        self.n_eval += 1
        return self.X

    @staticmethod
    def wls(Xw, yw):
        """Weighted LS on already-weighted design (Fortran order); returns b, residual."""
        G = dsyrk(1.0, Xw, trans=1)
        G = np.triu(G) + np.triu(G, 1).T
        nrm = np.sqrt(np.diag(G)).copy()
        z = nrm == 0  # e.g. a background knot with every sample excluded: coefficient set to 0
        nrm[z] = 1
        Gs = G / np.outer(nrm, nrm)
        Gs[z, z] = 1.0
        try:
            bs = np.linalg.solve(Gs, (Xw.T @ yw) / nrm)
        except np.linalg.LinAlgError:
            bs = np.linalg.lstsq(Gs, (Xw.T @ yw) / nrm, rcond=None)[0]
        b = bs / nrm
        return b, yw - Xw @ b

    def solve(self, lb, lk):
        X = self.build(lb, lk)
        X *= self.sw[:, None]
        b, r = self.wls(X, self.yw)
        return b, float(r @ r)

    def pred(self, lb, lk, b):
        X = self.build(lb, lk)
        return X @ b

    def _unpack(self, z):
        lb = self.fix_beta if self.fix_beta is not None else z[0]
        lk = self.fix_k if self.fix_k is not None else z[-1]
        return lb, lk

    def fit(self, beta_grid=(2.0, 6.0, 20.0), k_start=0.3, h=1e-4, max_it=15):
        fb, fk = self.fix_beta is not None, self.fix_k is not None
        if fb and fk:
            lb, lk = self.fix_beta, self.fix_k
            b, rss = self.solve(lb, lk)
        else:
            lk = self.fix_k if fk else np.log(k_start)
            cands = [(self.fix_beta, lk)] if fb else [(np.log(g), lk) for g in beta_grid]
            vals = [self.solve(*c) for c in cands]
            j = int(np.argmin([v[1] for v in vals]))
            (lb, lk), (b, rss) = cands[j], vals[j]
            mu = 1e-3
            for it in range(max_it):
                # residual and nonlinear Jacobian columns (weighted)
                f0 = self.pred(lb, lk, b) * self.sw
                r = self.yw - f0
                Jc = []
                if not fb:
                    Jc.append((self.pred(lb + h, lk, b) * self.sw - f0) / h)
                if not fk:
                    Jc.append((self.pred(lb, lk + h, b) * self.sw - f0) / h)
                Jn = np.column_stack(Jc)
                # project out the linear columns (Kaufman variable projection step)
                Xw = self.build(lb, lk)
                Xw *= self.sw[:, None]
                Q = np.column_stack([self.wls(Xw, Jn[:, q])[1] for q in range(Jn.shape[1])])
                A = Q.T @ Q
                g = Q.T @ r
                improved = False
                for _ in range(6):
                    step = np.linalg.solve(A + mu * np.diag(np.diag(A)), g)
                    step = np.clip(step, -1.0, 1.0)
                    nlb = lb if fb else float(np.clip(lb + step[0], np.log(0.05), np.log(300)))
                    nlk = lk if fk else float(np.clip(lk + step[-1], np.log(1e-3), np.log(5)))
                    nb, nrss = self.solve(nlb, nlk)
                    if nrss < rss:
                        improved = True
                        break
                    mu *= 10
                if not improved:
                    break
                rel = (rss - nrss) / rss
                lb, lk, b, rss = nlb, nlk, nb, nrss
                mu = max(mu / 10, 1e-6)
                if rel < 1e-8 or np.max(np.abs(step)) < 1e-4:
                    break
            self.n_it = it + 1
        self.lb, self.lk, self.b, self.rss = lb, lk, b, rss
        return self

    def fit_censor_aware(self, n_sd=3.0, **kw):
        """Step 1: fit with zero readings dropped (truncation-biased). Step 2: drop every sample whose
        fitted reading is within n_sd noise SDs of the zero floor (selection on the model prediction,
        not on the noisy reading), restore the weight of all other samples, refit from step-1 values."""
        self.fit(**kw)
        yhat = self.pred(self.lb, self.lk, self.b)
        sd = self.noise_cv * np.maximum(yhat, 0) + self.noise_add
        keep = yhat > n_sd * sd
        w = np.where(keep, 1.0 / sd ** 2, 0.0)
        self.sw = np.sqrt(w)
        self.yw = self.yv * self.sw
        self.frac_dropped = float(1 - keep.mean())
        return self.fit(beta_grid=(float(np.exp(self.lb)),), k_start=float(np.exp(self.lk)))

    def covariances(self, blocks=(30, 120, 480), h=1e-4):
        """Return dict of covariance matrices for theta = [lin..., (logbeta), (logk)]."""
        X = self.build(self.lb, self.lk).copy()
        cols = [X]
        nl = []
        if self.fix_beta is None:
            yp = self.build(self.lb + h, self.lk) @ self.b
            ym = self.build(self.lb - h, self.lk) @ self.b
            cols.append(((yp - ym) / (2 * h))[:, None])
            nl.append("logbeta")
        if self.fix_k is None:
            yp = self.build(self.lb, self.lk + h) @ self.b
            ym = self.build(self.lb, self.lk - h) @ self.b
            cols.append(((yp - ym) / (2 * h))[:, None])
            nl.append("logk")
        J = np.hstack(cols) * self.sw[:, None]
        r = self.yw - (X @ self.b) * self.sw
        nrm = np.sqrt((J ** 2).sum(0))
        nrm[nrm == 0] = 1
        Js = J / nrm
        Hs = Js.T @ Js
        zc = np.diag(Hs) < 1e-24
        Hs[zc, zc] = 1.0  # unsupported nuisance columns (all samples excluded)
        Hinv = np.linalg.pinv(Hs, hermitian=True)
        n, p = J.shape
        sig2 = (r @ r) / (n - p)
        out = {"iid": Hinv * sig2 / np.outer(nrm, nrm)}
        Gs = (Js * r[:, None]).reshape(self.S, self.Td, p).sum(0)  # sum over sensors per minute
        for L in blocks:
            nb = self.Td // L
            Bsum = Gs[:nb * L].reshape(nb, L, p).sum(1)
            rest = Gs[nb * L:].sum(0, keepdims=True)
            Bsum = np.vstack([Bsum, rest])
            Meat = Bsum.T @ Bsum
            out[f"blk{L}"] = Hinv @ Meat @ Hinv / np.outer(nrm, nrm)
        # one-at-a-time (conditional) information: SE of e_m with all i fixed, and of i_m with all
        # e fixed (nuisance = offsets, background, beta, k still profiled), model-based scale
        M = self.M
        idx_e = np.arange(M)
        idx_i = np.arange(M, 2 * M)
        nuis = np.r_[np.arange(2 * M, p)]
        H = Hs * np.outer(nrm, nrm)
        def cond_se(keep):
            sub = np.r_[keep, nuis]
            Ci = np.linalg.pinv(H[np.ix_(sub, sub)], hermitian=True)
            return np.sqrt(np.diag(Ci)[:len(keep)] * sig2)
        out["oaat_e"] = cond_se(idx_e)
        out["oaat_i"] = cond_se(idx_i)
        self.names = ([f"e{m+1}" for m in range(M)] + [f"i{m+1}" for m in range(M)]
                      + [f"bg{j}" for j in range(self.K)] + [f"off{j}" for j in range(self.S)] + nl)
        self.theta = np.r_[self.b, [v for v, f in ((self.lb, self.fix_beta), (self.lk, self.fix_k)) if f is None]]
        return out
