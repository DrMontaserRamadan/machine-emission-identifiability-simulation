"""Independent replication: minimal two-zone (NF per machine + well-mixed FF) simulator.

Written from the model statement in 00_DESIGN_SPEC.md and the defaults in code/config.py only.
Nothing from code/simulate.py or code/estimate.py is imported or copied. Synthetic data only.

Time unit: minute. State x = [C_ff, C_nf_1..C_nf_M]. Inputs u = [E_1..E_M, B].
  V_ff dC_ff/dt   = sum_m beta (C_nf,m - C_ff) + Q (B - C_ff) - k V_ff C_ff,   Q = lam V_ff
  V_nf dC_nf,m/dt = E_m - beta (C_nf,m - C_ff) - k V_nf C_nf,m
Exact zero-order-hold discretisation per ventilation regime (inputs constant within a minute).
"""
import numpy as np
from numba import njit
from scipy.linalg import expm

P_MAX = np.array([15.0, 25.0, 10.0, 20.0])
IDLE = np.array([0.30, 0.25, 0.35, 0.30])
E_TRUE = np.array([30.0, 20.0, 40.0, 25.0])
I_TRUE = np.array([200.0, 300.0, 150.0, 250.0])
V_NF = np.array([4.0, 2.0, 6.0, 3.0])
LAM_H = np.array([0.5, 1.5, 3.0, 4.0])  # regime r = door + 2*extractor

BASE = dict(V_total=3000.0, beta=3.5, k_h=0.5, weeks=4, spin_days=2,
            schedule="realistic", n_exc=0, exc_dur=30, exc_sep=60,
            stop_rate_h=1 / 3.0, stop_mean=12.0, job_mean=20.0, p_idle=0.2, load_lo=0.3, load_hi=1.0,
            ramp=3, startup=10, startup_amp=1.0, p_extr=0.8, door_rate_h=0.4, door_dur=(5, 30),
            bg0=12.0, bg_step=0.3, bg_min=3.0,
            noise_cv=0.10, noise_add=1.0, phi=0.7, slow_gain=0.05, slow_add=1.0, slow_tau=180.0,
            quant=1.0, gain_sd=0.15, offset_sd=3.0, drift_wk=0.25, clip=True, tracer_err=0.25,
            network="full")


def disc_mats(beta, k_h, lam_h_vec, V_total=3000.0, vnf=V_NF):
    """Return Ad[r], Gd[r] for each regime r (ZOH, dt = 1 min)."""
    M = len(vnf)
    n = M + 1
    vff = V_total - vnf.sum()
    k = k_h / 60.0
    betas = np.broadcast_to(np.asarray(beta, float), (M,))
    Ads, Gds = [], []
    for lam_h in lam_h_vec:
        lam = lam_h / 60.0
        A = np.zeros((n, n))
        G = np.zeros((n, M + 1))
        A[0, 0] = -(betas.sum() / vff + lam + k)
        for m in range(M):
            A[0, m + 1] = betas[m] / vff
            A[m + 1, 0] = betas[m] / vnf[m]
            A[m + 1, m + 1] = -(betas[m] / vnf[m] + k)
            G[m + 1, m] = 1.0 / vnf[m]
        G[0, M] = lam
        aug = np.zeros((n + M + 1, n + M + 1))
        aug[:n, :n] = A
        aug[:n, n:] = G
        F = expm(aug)
        Ads.append(F[:n, :n])
        Gds.append(F[:n, n:])
    return np.array(Ads), np.array(Gds)


@njit(cache=True)
def sim_full(Ad, Gd, reg, U, x0):
    T = reg.shape[0]
    n = Ad.shape[1]
    q = U.shape[1]
    out = np.empty((T, n))
    x = x0.copy()
    xn = np.empty(n)
    for t in range(T):
        r = reg[t]
        for a in range(n):
            acc = 0.0
            for b in range(n):
                acc += Ad[r, a, b] * x[b]
            for j in range(q):
                acc += Gd[r, a, j] * U[t, j]
            xn[a] = acc
        for a in range(n):
            x[a] = xn[a]
            out[t, a] = x[a]
    return out


@njit(cache=True)
def sim_cols(Ad, Gd, reg, slot, U, obs_rows, t0, X, col0):
    """Unit-coefficient response of every column (input series U[:,c] on input slot slot[c]),
    written into X[s*Td + t - t0, col0 + c] for observed state rows obs_rows."""
    T = reg.shape[0]
    n = Ad.shape[1]
    Td = T - t0
    S = obs_rows.shape[0]
    x = np.zeros(n)
    xn = np.zeros(n)
    for c in range(slot.shape[0]):
        j = slot[c]
        for a in range(n):
            x[a] = 0.0
        for t in range(T):
            r = reg[t]
            u = U[t, c]
            for a in range(n):
                acc = Gd[r, a, j] * u
                for b in range(n):
                    acc += Ad[r, a, b] * x[b]
                xn[a] = acc
            for a in range(n):
                x[a] = xn[a]
            if t >= t0:
                for s in range(S):
                    X[s * Td + t - t0, col0 + c] = x[obs_rows[s]]


def _ou(rng, T, sd, tau, size=None):
    a = np.exp(-1.0 / tau)
    shape = (T,) if size is None else (T, size)
    z = rng.standard_normal(shape) * sd * np.sqrt(1 - a * a)
    out = np.empty(shape)
    out[0] = rng.standard_normal(shape[1:]) * sd
    for t in range(1, T):
        out[t] = a * out[t - 1] + z[t]
    return out


def make_schedule(cfg, rng):
    """Power P[T,M], state s[T,M], regime reg[T]; T includes spin-up (Sat-Sun, machines off)."""
    M = len(P_MAX)
    day = 1440
    t0 = cfg["spin_days"] * day
    T = t0 + cfg["weeks"] * 7 * day
    on = np.zeros((T, M), bool)
    shifts = []  # (start, end) of each working day's 06:00-22:00 window
    for d in range(cfg["weeks"] * 7):
        if d % 7 < 5:  # Mon-Fri; data start on Monday 00:00
            s0 = t0 + d * day + 6 * 60
            shifts.append((s0, s0 + 16 * 60))
    for (a, b) in shifts:
        for m in range(M):
            if cfg["schedule"] == "sync":
                on[a:b, m] = True
            else:  # realistic: shared shifts, jittered start/end, independent unplanned stops
                aa = a + rng.integers(0, 11)
                bb = b - rng.integers(0, 11)
                on[aa:bb, m] = True
                t = aa
                while True:
                    t += int(rng.exponential(60.0 / cfg["stop_rate_h"]))
                    if t >= bb:
                        break
                    dur = 3 + int(rng.exponential(cfg["stop_mean"]))
                    on[t:min(t + dur, bb), m] = False
                    t += dur
    # planned excitation (off) events
    placed = 0
    req = cfg["n_exc"] * cfg["weeks"] * M
    if cfg["n_exc"] > 0:
        ev_times = []
        for w in range(cfg["weeks"]):
            wk_shifts = [s for s in shifts if (s[0] - t0) // (7 * day) == w]
            for m in range(M):
                got, tries = 0, 0
                while got < cfg["n_exc"] and tries < 2000:
                    tries += 1
                    a, b = wk_shifts[rng.integers(len(wk_shifts))]
                    st = rng.integers(a + 30, b - cfg["exc_dur"] - 30)
                    if any(abs(st - t2) < cfg["exc_dur"] + cfg["exc_sep"] for (t2, m2) in ev_times):
                        continue
                    ev_times.append((st, m))
                    on[st:st + cfg["exc_dur"], m] = False
                    got += 1
                placed += got
    # load and power
    P = np.zeros((T, M))
    s = np.zeros((T, M))
    for m in range(M):
        load = np.zeros(T)
        t = 0
        while t < T:
            dur = 1 + int(rng.exponential(cfg["job_mean"]))
            lv = 0.0 if rng.random() < cfg["p_idle"] else rng.uniform(cfg["load_lo"], cfg["load_hi"])
            load[t:t + dur] = lv
            t += dur
        pw = P_MAX[m] * (IDLE[m] + (1 - IDLE[m]) * load) * on[:, m]
        st = on[:, m].astype(float)
        starts = np.flatnonzero(on[1:, m] & ~on[:-1, m]) + 1
        for t in starts:
            L = min(cfg["ramp"], T - t)
            pw[t:t + L] *= (np.arange(1, L + 1) / (cfg["ramp"] + 1))
            e = min(t + cfg["startup"], T)
            seg = on[t:e, m]
            st[t:e][seg] += cfg["startup_amp"]
        P[:, m] = pw
        s[:, m] = st
    # ventilation regimes: extractor per shift half, door openings during shifts
    door = np.zeros(T, bool)
    extr = np.zeros(T, bool)
    for (a, b) in shifts:
        for (h0, h1) in ((a, a + 480), (a + 480, b)):
            if rng.random() < cfg["p_extr"]:
                extr[h0:h1] = True
            t = h0
            while True:
                t += int(rng.exponential(60.0 / cfg["door_rate_h"]))
                if t >= h1:
                    break
                door[t:t + rng.integers(cfg["door_dur"][0], cfg["door_dur"][1] + 1)] = True
    reg = (door.astype(np.int64) + 2 * extr.astype(np.int64))
    return dict(P=P, s=s, reg=reg, t0=t0, T=T, placed=placed, requested=req)


def obs_rows_for(network, M=4):
    if network == "full":
        return np.arange(M + 1)
    if network == "ff_only":
        return np.array([0])
    raise KeyError(network)


def simulate(cfg, rng):
    sch = make_schedule(cfg, rng)
    T, t0 = sch["T"], sch["t0"]
    M = len(P_MAX)
    # background: hourly reflected random walk, linearly interpolated
    nh = T // 60 + 2
    bh = np.empty(nh)
    bh[0] = cfg["bg0"]
    for h in range(1, nh):
        v = bh[h - 1] + rng.normal(0, cfg["bg_step"])
        bh[h] = v if v >= cfg["bg_min"] else 2 * cfg["bg_min"] - v
    B = np.interp(np.arange(T) / 60.0, np.arange(nh), bh)
    E = sch["P"] * E_TRUE + sch["s"] * I_TRUE
    U = np.column_stack([E, B])
    Ad, Gd = disc_mats(cfg["beta"], cfg["k_h"], LAM_H, cfg["V_total"])
    vff = cfg["V_total"] - V_NF.sum()
    x0 = np.full(M + 1, cfg["bg0"] * LAM_H[0] / (LAM_H[0] + cfg["k_h"]))
    C = sim_full(Ad, Gd, sch["reg"], U, x0)[t0:]
    rows = obs_rows_for(cfg["network"], M)
    Cs = C[:, rows]
    Td, S = Cs.shape
    # sensor model
    g = 1.0 + rng.normal(0, cfg["gain_sd"], S)
    off = rng.normal(0, cfg["offset_sd"], S)
    drift = rng.normal(0, cfg["drift_wk"], S) / (7 * 1440)
    slow_g = _ou(rng, Td, cfg["slow_gain"], cfg["slow_tau"]) if cfg["slow_gain"] > 0 else np.zeros(Td)
    slow_a = _ou(rng, Td, cfg["slow_add"], cfg["slow_tau"], S) if cfg["slow_add"] > 0 else np.zeros((Td, S))
    # AR(1) unit-variance noise scaled by heteroscedastic SD
    z = np.empty((Td, S))
    eps = rng.standard_normal((Td, S)) * np.sqrt(1 - cfg["phi"] ** 2)
    z[0] = rng.standard_normal(S)
    for t in range(1, Td):
        z[t] = cfg["phi"] * z[t - 1] + eps[t]
    sd = cfg["noise_cv"] * np.abs(Cs) + cfg["noise_add"]
    tt = np.arange(Td)[:, None]
    y = g * (1 + slow_g[:, None]) * Cs + off + drift * tt + slow_a + sd * z
    if cfg["quant"] > 0:
        y = np.round(y / cfg["quant"]) * cfg["quant"]
    if cfg["clip"]:
        y = np.maximum(y, 0.0)
    lam_hat = LAM_H * (1 + rng.normal(0, cfg["tracer_err"], 4))
    lam_hat = np.maximum(lam_hat, 0.05)
    return dict(y=y, P=sch["P"], s=sch["s"], reg=sch["reg"], t0=t0, rows=rows, lam_hat=lam_hat,
                placed=sch["placed"], requested=sch["requested"], C=Cs,
                corr_Ps=[float(np.corrcoef(sch["P"][t0:, m], sch["s"][t0:, m])[0, 1]) for m in range(M)])
