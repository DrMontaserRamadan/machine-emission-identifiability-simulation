"""Forward simulator: machine power/state traces, multizone mass balance, sensor model.

Mass balance per zone i (spec):
    dC_i/dt = (S_i + sum_j beta_ij (C_j - C_i) + Q_i (B - C_i)) / V_i - k C_i
Zones 0..M-1 are near-field (NF) zones, one per machine; zones M..M+n_ff-1 are far-field (FF) cells.
Ventilation Q = lambda * V_total is split equally over FF cells. The system is linear and, within each
ventilation regime, time invariant; it is discretised exactly (zero-order hold on 1-min inputs) via the
eigen-decomposition of the symmetrisable system matrix, and each mode is propagated with
scipy.signal.lfilter. Sensor sample at minute index k is the state at the end of minute k.
"""
import numpy as np
from scipy.signal import lfilter

try:  # optional JIT kernel; the pure numpy/scipy path below gives identical results (checked in checks.json)
    from numba import njit
    HAVE_NUMBA = True
except ImportError:  # pragma: no cover
    HAVE_NUMBA = False
USE_NUMBA = HAVE_NUMBA

from config import MACHINES

DAY = 1440
SHIFTS = [(360, 840), (840, 1320)]          # 06:00-14:00, 14:00-22:00
BREAKS = [(600, 615), (720, 750), (1080, 1110)]  # 10:00-10:15, 12:00-12:30, 18:00-18:30
SHIFT_CHANGE = (840, 850)                   # 10-min stop at 14:00 (sync/realistic)
GRID_ADJ = [(0, 1), (0, 2), (1, 3), (2, 3)]  # 2x2 FF grid adjacency


def machine_table(M, cfg=None):
    mt = {k: np.asarray(v[:M], float) for k, v in MACHINES.items()}
    if cfg is not None:
        mt["V_nf"] = mt["V_nf"] * cfg["V_nf_scale"]
    return mt


def dow(d, spin):
    """Day of week (0=Mon) for day index d; spin-up days precede Monday."""
    return (d - spin) % 7


# --------------------------------------------------------------------------------------------
# Schedules
# --------------------------------------------------------------------------------------------
def _stoppages(mask, rng, rate_per_min, mean_extra):
    on_idx = np.flatnonzero(mask)
    if on_idx.size == 0:
        return mask
    n = rng.poisson(rate_per_min * on_idx.size)
    for t in rng.choice(on_idx, size=n, replace=True) if n else []:
        dur = int(round(3 + rng.exponential(mean_extra)))
        mask[t:t + dur] = False
    return mask


def generate_schedule(cfg, rng):
    """Return dict with on, P, s, count (M,T), regime (T,), and metadata."""
    M = cfg["M"]
    mt = machine_table(M)
    spin = cfg["spinup_days"]
    n_days = spin + 7 * cfg["weeks"]
    T = n_days * DAY
    on = np.zeros((M, T), bool)
    sched = cfg["schedule"]
    rate = cfg["stop_rate_per_h"] / 60.0
    for d in range(n_days):
        if dow(d, spin) >= 5:
            continue
        base = d * DAY
        for m in range(M):
            mask = np.zeros(DAY, bool)
            if sched == "sync":
                for a, b in SHIFTS:
                    mask[a + rng.integers(0, 4): b - rng.integers(0, 4)] = True
                for a, b in BREAKS + [SHIFT_CHANGE]:
                    j = rng.integers(0, 3)
                    mask[a + j: b + j] = False
            elif sched == "realistic":
                for a, b in SHIFTS:
                    mask[a + rng.integers(0, 21): b - rng.integers(0, 16)] = True
                for a, b in BREAKS + [SHIFT_CHANGE]:
                    j = rng.integers(-5, 6)
                    mask[a + j: b + j] = False
                mask = _stoppages(mask, rng, rate, cfg["stop_dur_mean_min"])
            elif sched == "staggered":
                a0 = 360 + rng.integers(0, 121)
                b0 = 1320 - rng.integers(0, 121)
                mask[a0:b0] = True
                t = rng.integers(780, 900)          # shift-change stop somewhere 13:00-15:00
                mask[t:t + 10] = False
                t = rng.integers(540, 660)          # 15-min break 09:00-11:00
                mask[t:t + 15] = False
                t = rng.integers(660, 810)          # 30-min break 11:00-13:30
                mask[t:t + 30] = False
                t = rng.integers(1020, 1170)        # 30-min break 17:00-19:30
                mask[t:t + 30] = False
                mask = _stoppages(mask, rng, rate, cfg["stop_dur_mean_min"])
            else:
                raise ValueError(sched)
            on[m, base:base + DAY] = mask
    # planned excitation events
    exc_placed, exc_req = 0, 0
    n_exc = cfg["n_exc_per_week"]
    dur, sep = cfg["exc_dur_min"], cfg["exc_sep_min"]
    events = []
    if n_exc > 0:
        for w in range(cfg["weeks"]):
            for _ in range(n_exc):
                for m in rng.permutation(M):
                    exc_req += 1
                    for _try in range(2000):
                        d = spin + 7 * w + rng.integers(0, 5)
                        t0 = d * DAY + rng.integers(390, 1260 - dur)
                        if on[m, t0:t0 + dur].mean() < 0.8:
                            continue
                        if any(abs(t0 - e0) < dur + sep for e0, _m in events):
                            continue
                        events.append((t0, m))
                        on[m, t0:t0 + dur] = False
                        exc_placed += 1
                        break
    # load process (jobs) and power
    tt = np.arange(T)
    L = np.zeros((M, T))
    for m in range(M):
        nseg = int(T / cfg["job_mean_min"] * 1.6) + 10
        durs = 1 + rng.exponential(cfg["job_mean_min"], nseg)
        ends = np.cumsum(durs)
        loads = np.where(rng.random(nseg) < cfg["p_idle_job"], 0.0, rng.uniform(0.3, 1.0, nseg))
        L[m] = loads[np.searchsorted(ends, tt, side="right")]
    onf = on.astype(float)
    prev = np.zeros_like(on)
    prev[:, 1:] = on[:, :-1]
    start = on & ~prev
    last_start = np.where(start, tt[None, :], -10 ** 9)
    last_start = np.maximum.accumulate(last_start, axis=1)
    since = tt[None, :] - last_start
    ramp = np.clip((since + 1) / cfg["ramp_min"], 0.0, 1.0)
    P_idle = (mt["idle_frac"] * mt["P_max"])[:, None]
    P = onf * ramp * (P_idle + L * (mt["P_max"][:, None] - P_idle))
    s = onf * (1.0 + cfg["startup_amp"] * (since < cfg["startup_min"]))
    count = rng.poisson(mt["rho"][:, None] * L * onf).astype(float)
    # door / extractor regimes
    door = np.zeros(T, bool)
    ext = np.zeros(T, bool)
    for d in range(n_days):
        if dow(d, spin) >= 5:
            continue
        base = d * DAY
        for a, b in SHIFTS:
            if rng.random() < cfg["p_extractor_on"]:
                ext[base + a: base + b] = True
        n_open = rng.poisson(cfg["door_rate_per_h"] * 16)
        for _ in range(n_open):
            t0 = base + rng.integers(360, 1320)
            door[t0:t0 + rng.integers(cfg["door_dur_min"][0], cfg["door_dur_min"][1] + 1)] = True
    regime = door.astype(int) + 2 * ext.astype(int)
    return dict(on=on, P=P, s=s, count=count, L=L, regime=regime, T=T, n_days=n_days,
                t_data0=spin * DAY, exc_placed=exc_placed, exc_requested=exc_req)


def generate_background(cfg, rng, T, knots_min=None):
    if cfg["bg_mode"] == "knots":
        vals = cfg["bg0"] + np.cumsum(rng.normal(0, cfg["bg_step_sd"] * np.sqrt(cfg["bg_knot_h"]),
                                                   len(knots_min)))
        vals = cfg["bg_min"] + np.abs(vals - cfg["bg_min"])
        return np.interp(np.arange(T, dtype=float), knots_min, vals)  # piecewise linear, flat outside
    nh = T // 60 + 2
    w = cfg["bg0"] + np.cumsum(np.r_[0.0, rng.normal(0, cfg["bg_step_sd"], nh - 1)])
    w = cfg["bg_min"] + np.abs(w - cfg["bg_min"])
    return np.interp(np.arange(T), np.arange(nh) * 60.0, w)


def bg_knots(cfg, T, t_data0):
    """Knot times (min) of the piecewise-linear background basis. First basis is flat before knot 0."""
    h = cfg["bg_knot_h"] * 60
    k0 = t_data0 - h
    return np.arange(k0, T + h, h).astype(float)


def hat_basis(knots, T):
    """Dense (n_knots, T) piecewise-linear basis; first is flat to the left, last flat to the right."""
    t = np.arange(T, dtype=float)
    n = len(knots)
    Bm = np.zeros((n, T))
    for j in range(n):
        e = np.zeros(n)
        e[j] = 1.0
        Bm[j] = np.interp(t, knots, e)  # np.interp is flat outside the knot range
    return Bm


# --------------------------------------------------------------------------------------------
# Multizone linear system
# --------------------------------------------------------------------------------------------
def zone_layout(M, n_ff, V_total, V_nf):
    V_ff = (V_total - V_nf.sum()) / n_ff
    V = np.r_[V_nf, np.full(n_ff, V_ff)]
    ff_of = np.arange(M) % n_ff
    return V, ff_of


def build_systems(M, n_ff, V, ff_of, beta_vec, beta_ff, lam_h_list, k_h, V_total, dt=1.0):
    """Per-regime modal decomposition. Returns list of dicts with W, Winv, d, gam, Qc."""
    nz = M + n_ff
    K = np.zeros((nz, nz))
    for m in range(M):
        a, b = m, M + ff_of[m]
        K[a, b] += beta_vec[m]
        K[b, a] += beta_vec[m]
        K[a, a] -= beta_vec[m]
        K[b, b] -= beta_vec[m]
    if n_ff == 4:
        for a, b in GRID_ADJ:
            a, b = M + a, M + b
            K[a, b] += beta_ff
            K[b, a] += beta_ff
            K[a, a] -= beta_ff
            K[b, b] -= beta_ff
    dm = 1.0 / np.sqrt(V)
    dp = np.sqrt(V)
    systems = []
    for lam in lam_h_list:
        Qc = lam / 60.0 * V_total / n_ff
        Kr = K.copy()
        for c in range(n_ff):
            Kr[M + c, M + c] -= Qc
        Asym = dm[:, None] * Kr * dm[None, :] - (k_h / 60.0) * np.eye(nz)
        ev, U = np.linalg.eigh(Asym)
        W = dm[:, None] * U
        Winv = U.T * dp[None, :]
        d = np.exp(ev * dt)
        small = np.abs(ev) < 1e-14
        gam = np.where(small, dt, np.expm1(ev * dt) / np.where(small, 1.0, ev))
        systems.append(dict(W=W, Winv=Winv, d=d, gam=gam, Qc=Qc, ev=ev))
    return systems


if HAVE_NUMBA:
    @njit(cache=True)
    def _kernel(Phi, GI, regime, U, out_rows, x0, out):
        nz = Phi.shape[1]
        ncols, T = U.shape
        x = x0.copy()
        xn = np.empty_like(x)
        no = out_rows.shape[0]
        for t in range(T):
            r = regime[t]
            for c in range(ncols):
                u = U[c, t]
                for i in range(nz):
                    acc = GI[r, i, c] * u
                    for j in range(nz):
                        acc += Phi[r, i, j] * x[j, c]
                    xn[i, c] = acc
            for i in range(nz):
                for c in range(ncols):
                    x[i, c] = xn[i, c]
            for o in range(no):
                for c in range(ncols):
                    out[o, c, t] = x[out_rows[o], c]


def simulate_columns(systems, regime, U, inj, out_zones, x0=None, use_numba=None):
    """Dispatch to the JIT kernel (exact per-step transition matrices) or the modal lfilter path."""
    use = USE_NUMBA if use_numba is None else use_numba
    if not use:
        return simulate_columns_modal(systems, regime, U, inj, out_zones, x0)
    ncols, T = U.shape
    nz = inj.shape[1]
    nreg = len(systems)
    Phi = np.empty((nreg, nz, nz))
    GI = np.empty((nreg, nz, ncols))
    for r, sy in enumerate(systems):
        Phi[r] = (sy["W"] * sy["d"][None, :]) @ sy["Winv"]
        GI[r] = ((sy["W"] * sy["gam"][None, :]) @ sy["Winv"]) @ inj[r]
    out = np.empty((len(out_zones), ncols, T))
    xx = np.zeros((nz, ncols)) if x0 is None else np.ascontiguousarray(x0, float)
    _kernel(Phi, GI, np.ascontiguousarray(regime, np.int64), np.ascontiguousarray(U, float),
            np.asarray(out_zones, np.int64), xx, out)
    return out


def simulate_columns_modal(systems, regime, U, inj, out_zones, x0=None):
    """Simulate ncols independent input columns through the switching linear system.

    systems : list (per regime) from build_systems
    regime  : (T,) int regime index per minute
    U       : (ncols, T) input waveform per column (held constant over each minute)
    inj     : (n_reg, nz, ncols) zone injection vector per regime and column (already divided by V)
    out_zones : zone indices to return
    x0      : (nz, ncols) initial state or None
    returns : (len(out_zones), ncols, T) state at end of each minute
    """
    ncols, T = U.shape
    nz = inj.shape[1]
    out = np.empty((len(out_zones), ncols, T))
    chg = np.flatnonzero(np.diff(regime)) + 1
    bounds = np.r_[0, chg, T]
    x = np.zeros((nz, ncols)) if x0 is None else np.array(x0, float)
    minj = [systems[r]["Winv"] @ inj[r] for r in range(len(systems))]
    for a, b in zip(bounds[:-1], bounds[1:]):
        r = regime[a]
        sy = systems[r]
        z0 = sy["Winv"] @ x
        Z = np.empty((nz, ncols, b - a))
        Useg = U[:, a:b]
        for i in range(nz):
            w = minj[r][i][:, None] * Useg
            Z[i] = lfilter([sy["gam"][i]], [1.0, -sy["d"][i]], w, axis=1,
                           zi=(sy["d"][i] * z0[i])[:, None])[0]
        Wo = sy["W"][out_zones]
        out[:, :, a:b] = np.tensordot(Wo, Z, axes=(1, 0))
        x = sy["W"] @ Z[:, :, -1]
    return out


def steady_state_bg(systems, r, M, n_ff, V, B):
    """Steady state of the system with background B and no sources, regime r."""
    sy = systems[r]
    nz = M + n_ff
    A = sy["W"] @ np.diag(sy["ev"]) @ sy["Winv"]
    b = np.zeros(nz)
    b[M:] = sy["Qc"] * B / V[M:]
    return np.linalg.solve(A, -b)


# --------------------------------------------------------------------------------------------
# Truth
# --------------------------------------------------------------------------------------------
def true_emission_params(cfg):
    M = cfg["M"]
    mt = machine_table(M)
    P_idle = mt["idle_frac"] * mt["P_max"]
    mean_load = (1 - cfg["p_idle_job"]) * 0.65
    P_on = P_idle + mean_load * (mt["P_max"] - P_idle)
    sc = cfg.get("emission_scale", 1.0)
    e, i = mt["e"] * sc, mt["i"] * sc
    tr = cfg["truth"]
    if tr == "mixed":
        return dict(e=e, i=i, c=np.zeros(M))
    if tr == "power":
        return dict(e=e + i / P_on, i=np.zeros(M), c=np.zeros(M))
    if tr == "state":
        return dict(e=np.zeros(M), i=i + e * P_on, c=np.zeros(M))
    if tr == "count":
        return dict(e=np.zeros(M), i=np.zeros(M), c=(e * P_on + i) / (mt["rho"] * mean_load))
    raise ValueError(tr)


def true_betas(cfg, rng):
    M = cfg["M"]
    if cfg["beta_cv"] > 0:
        sig = np.sqrt(np.log(1 + cfg["beta_cv"] ** 2))
        return cfg["beta"] * np.exp(rng.normal(-0.5 * sig ** 2, sig, M))
    return np.full(M, cfg["beta"])


def network_zones(cfg):
    from config import NETWORKS
    nk = cfg["network"]
    if nk in NETWORKS:
        net = NETWORKS[nk]
    elif nk.startswith("ffnf_") or nk.startswith("nfonly_"):
        digits = nk.split("_", 1)[1]
        net = dict(ff=[0] if nk.startswith("ffnf_") else [], nf=[int(c) for c in digits])
    else:
        raise KeyError(nk)
    M = cfg["M"]
    nf = list(range(M)) if net["nf"] == "all" else [m for m in net["nf"] if m < M]
    zones = [M + c for c in net["ff"]] + nf
    names = [f"FF{c + 1}" for c in net["ff"]] + [f"NF{m + 1}" for m in nf]
    return zones, names


def simulate_truth(cfg, sched, B, beta_vec, out_zones, aerosol_gain=None):
    """Noise-free sensor-response concentrations at out_zones, (n_out, T), plus emissions E (M,T).

    aerosol_gain (M,) multiplies each machine's contribution as seen by the sensors (aerosol-type
    dependent response); the true mass concentration is returned as the third output."""
    M, n_ff = cfg["M"], cfg["n_ff"]
    mt = machine_table(M, cfg)
    V, ff_of = zone_layout(M, n_ff, cfg["V_total"], mt["V_nf"])
    systems = build_systems(M, n_ff, V, ff_of, beta_vec, cfg["beta_ff"], cfg["lam_regimes_h"],
                            cfg["k_loss_h"], cfg["V_total"])
    tp = true_emission_params(cfg)
    E = tp["e"][:, None] * sched["P"] + tp["i"][:, None] * sched["s"] + tp["c"][:, None] * sched["count"]
    nz = M + n_ff
    nreg = len(systems)
    inj = np.zeros((nreg, nz, M + 1))
    for m in range(M):
        inj[:, m, m] = 1.0 / V[m]
    for r in range(nreg):
        inj[r, M:, M] = systems[r]["Qc"] / V[M:]
    U = np.vstack([E, B[None, :]])
    x0 = np.zeros((nz, M + 1))
    x0[:, M] = steady_state_bg(systems, sched["regime"][0], M, n_ff, V, B[0])
    out = simulate_columns(systems, sched["regime"], U, inj, out_zones, x0=x0)
    C_mass = out.sum(axis=1)
    if aerosol_gain is None:
        return C_mass, E, C_mass
    w = np.r_[aerosol_gain, 1.0]
    return np.einsum("c,sct->st", w, out), E, C_mass


# --------------------------------------------------------------------------------------------
# Sensor model
# --------------------------------------------------------------------------------------------
def _ou(rng, shape, sd, tau):
    """Ornstein-Uhlenbeck (continuous AR(1)) process at 1-min steps, stationary SD sd, time constant tau."""
    if sd <= 0:
        return np.zeros(shape)
    a = np.exp(-1.0 / tau)
    xi = rng.standard_normal(shape) * sd * np.sqrt(1 - a * a)
    z0 = rng.standard_normal(shape[:-1]) * sd
    return lfilter([1.0], [1.0, -a], xi, axis=-1, zi=(a * z0)[..., None])[0]


def observe(cfg, C, rng, t_data0, gain_trend=None):
    """Low-cost sensor model, per node s and minute t:

        y = g_s (1 + h(t)) C + offset_s + drift_s t + steps_s(t) + a_s(t) + sqrt(add^2 + (cv C)^2) u_s(t)

    g_s unit gain error, h(t) slow hall-wide (RH/T-like) gain modulation (OU, tau hours), a_s(t) slow
    additive error (OU), u_s(t) unit-variance AR(1) fast noise; then quantised, clipped at 0 and
    averaged to the logging interval. Returns y (n_s, Tlog) for the data window and drawn parameters.
    """
    n_s, T = C.shape
    g = 1.0 + cfg["gain_sd"] * rng.standard_normal(n_s)
    off = cfg["offset_sd"] * rng.standard_normal(n_s)
    drate = cfg["drift_sd_per_week"] * rng.standard_normal(n_s)
    t_wk = np.clip((np.arange(T) - t_data0) / (7 * DAY), 0, None)
    phi = cfg["noise_phi"]
    xi = rng.standard_normal((n_s, T)) * np.sqrt(1 - phi ** 2)
    z0 = rng.standard_normal(n_s)
    u = lfilter([1.0], [1.0, -phi], xi, axis=1, zi=(phi * z0)[:, None])[0]
    sd_fast = np.sqrt(cfg["noise_add"] ** 2 + (cfg["noise_cv"] * C) ** 2)
    h = _ou(rng, (1, T), cfg["slow_gain_sd"], cfg["slow_tau_min"])
    a_slow = _ou(rng, (n_s, T), cfg["slow_add_sd"], cfg["slow_tau_min"])
    steps = np.zeros((n_s, T))
    n_steps = np.zeros(n_s, int)
    if cfg["step_rate_per_week"] > 0:
        for s_ in range(n_s):
            k = rng.poisson(cfg["step_rate_per_week"] * (T - t_data0) / (7 * DAY))
            n_steps[s_] = k
            for t0 in rng.integers(t_data0, T, k):
                steps[s_, t0:] += cfg["step_sd"] * rng.standard_normal()
    Cs = C
    p_nl = cfg.get("sensor_nl_exp", 1.0)
    if p_nl != 1.0:  # saturating response above c0 (deterministic; consumes no random numbers)
        c0 = cfg.get("sensor_nl_c0", 20.0)
        Cs = np.where(C > c0, c0 * (np.maximum(C, c0) / c0) ** p_nl, C)
    gt = g[:, None] if gain_trend is None else g[:, None] * (1.0 + gain_trend[:, None] * t_wk[None, :])
    y1 = (gt * (1.0 + h) * Cs + off[:, None] + drate[:, None] * t_wk[None, :] + steps + a_slow
          + sd_fast * u)
    if cfg["quant"] > 0:
        y1 = np.round(y1 / cfg["quant"]) * cfg["quant"]
    n_clipped = int((y1[:, t_data0:] < 0).sum())  # data window only
    if cfg["clip_zero"]:
        y1 = np.clip(y1, 0.0, None)
    f = cfg["logging_min"]
    yd = y1[:, t_data0:]
    n = yd.shape[1] // f
    y = yd[:, :n * f].reshape(n_s, n, f).mean(axis=2)
    return y, dict(gain=g, offset=off, drift_per_week=drate, n_steps=n_steps,
                   frac_clipped=n_clipped / y1[:, t_data0:].size)


def tracer_lambda(cfg, rng):
    lam = np.asarray(cfg["lam_regimes_h"], float)
    eps = rng.normal(0.0, cfg["tracer_err"], lam.size)
    return lam * np.clip(1.0 + eps, 0.2, None)


def observed_schedule(cfg, sched, seed_seq):
    """What the analyst's power/state loggers record: power-meter gain and noise, and a clock offset.
    Uses a 7th spawned stream, so the first six streams (and every earlier result) are unchanged.
    Returns None when the analyst sees the true schedule (the default)."""
    pg, pn, off = cfg.get("power_gain_sd", 0.0), cfg.get("power_noise_cv", 0.0), int(cfg.get("clock_offset_min", 0))
    if pg == 0 and pn == 0 and off == 0:
        return None
    rng = np.random.default_rng(np.random.SeedSequence(seed_seq.entropy, spawn_key=tuple(seed_seq.spawn_key) + (6,)))
    obs = dict(sched)
    P = sched["P"].astype(float).copy()
    if pg > 0:
        P = P * (1.0 + pg * rng.standard_normal(P.shape[0]))[:, None]
    if pn > 0:
        P = P * (1.0 + pn * rng.standard_normal(P.shape))
    P = np.maximum(P, 0.0)
    obs["P"] = P
    if off != 0:
        for k in ("P", "s", "count"):
            a = obs[k] if k == "P" else sched[k]
            sh = np.roll(a, off, axis=1)
            if off > 0:
                sh[:, :off] = a[:, :1]
            else:
                sh[:, off:] = a[:, -1:]
            obs[k] = sh
    return obs


def make_dataset(cfg, seed_seq):
    """Generate one synthetic campaign. seed_seq: np.random.SeedSequence."""
    ss = seed_seq.spawn(6)
    r_sched, r_bg, r_beta, r_sens, r_lam, r_aer = [np.random.default_rng(s) for s in ss]
    sched = generate_schedule(cfg, r_sched)
    T = sched["T"]
    knots = bg_knots(cfg, T, sched["t_data0"])
    B = generate_background(cfg, r_bg, T, knots)
    beta_vec = true_betas(cfg, r_beta)
    zones, names = network_zones(cfg)
    aer = 1.0 + cfg["aerosol_gain_sd"] * r_aer.standard_normal(cfg["M"]) if cfg["aerosol_gain_sd"] > 0 else None
    C, E, C_mass = simulate_truth(cfg, sched, B, beta_vec, zones, aer)
    gtr = None
    if cfg.get("gain_trend_sd", 0.0) > 0:  # node-specific gain drift per week, 8th stream (earlier streams unchanged)
        r_tr = np.random.default_rng(np.random.SeedSequence(seed_seq.entropy, spawn_key=tuple(seed_seq.spawn_key) + (7,)))
        gtr = cfg["gain_trend_sd"] * r_tr.standard_normal(len(zones))
    y, sens = observe(cfg, C, r_sens, sched["t_data0"], gtr)
    lam_hat = tracer_lambda(cfg, r_lam)
    sched_obs = observed_schedule(cfg, sched, seed_seq)
    return dict(sched=sched, sched_obs=sched_obs, B=B, beta_vec=beta_vec, zones=zones, names=names, C=C, C_mass=C_mass, E=E, y=y,
                aerosol_gain=aer,
                sens=sens, lam_hat=lam_hat, knots=knots, truth=true_emission_params(cfg))
