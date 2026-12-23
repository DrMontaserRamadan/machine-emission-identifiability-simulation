"""All parameter defaults and sweep ranges for the machine-emission identifiability simulations.

Every quantity is synthetic. Nothing here is taken from field data. Each value carries a one-line
justification. Values marked "assumed" or "DESIGN ASSUMPTION (no literature source)" are design choices of this
study; values marked "spec" come from 00_DESIGN_SPEC.md; values marked "lit." follow the verified
ranges collected by the sensor-metrology co-author (review/prof5_parameter_flags.md,
sections/table_parameters.md, refs/prof5_refs.json). Revision 2026-11-20: defaults for beta, V_nf,
noise model, slow error, gain, tracer error and the CO2-like error model were changed following
those flags before any sweep was run.

Units: time in minutes inside the code, air-change and loss rates quoted in 1/h, volumes in m3,
interzonal airflow in m3/min, concentrations in ug/m3 (PM-like) or the same numeric scale for the
conservative (CO2-like) species, emission rates in ug/min, power in kW.
"""
import copy

BASE_SEED = 20261120  # fixed master seed; every replicate seed is derived from it deterministically

# Per-machine attributes for up to 8 machines; the M-machine scenario uses the first M entries.
MACHINES = dict(
    P_max=[15.0, 25.0, 10.0, 20.0, 18.0, 12.0, 22.0, 16.0],   # kW rated power; assumed small-factory machine tools / presses
    idle_frac=[0.30, 0.25, 0.35, 0.30, 0.30, 0.25, 0.35, 0.30],  # idle power / rated power; assumed (spindle, hydraulics, fans)
    e=[30.0, 20.0, 40.0, 25.0, 35.0, 28.0, 18.0, 32.0],       # ug/min per kW, power-proportional emission factor; assumed
    i=[200.0, 300.0, 150.0, 250.0, 220.0, 180.0, 280.0, 160.0],  # ug/min while in "on" state (s=1); assumed
    V_nf=[4.0, 2.0, 6.0, 3.0, 8.0, 2.5, 5.0, 1.5],           # m3 near-field volume; DESIGN ASSUMPTION 1.5-8 m3 (measured beta comes from small NFs, Keil & Zhao 2017 0.32 m3); scaled by V_nf_scale
    rho=[0.6, 0.5, 0.8, 0.6, 0.7, 0.5, 0.6, 0.7],             # parts/min at full load (production counter); assumed
)

DEFAULTS = dict(
    # ---------------- hall and zones ----------------
    V_total=3000.0,          # m3 hall volume; spec default; DESIGN ASSUMPTION (no literature source)
    n_ff=1,                  # number of far-field cells; 1 = single well-mixed FF (spec), 4 = optional 2x2 grid
    beta_ff=60.0,            # m3/min exchange between adjacent FF cells (grid variant); DESIGN ASSUMPTION (no literature source)
    M=4,                     # machines; spec default (sweep 2-8)
    beta=3.5,                # m3/min NF-FF interzonal airflow; lit. 0.4-19, GM 3.4 (Keil & Zhao 2017); =0.5*FSA*s for FSA~10 m2, s~0.7 m/min
    V_nf_scale=1.0,          # multiplier on MACHINES.V_nf (swept 0.25-4); DESIGN ASSUMPTION
    beta_cv=0.0,             # coefficient of variation of per-machine beta in truth (0 = common beta)
    k_loss_h=0.5,            # 1/h deposition+filtration loss, PM-like; spec range 0.1-1 /h
    lam_regimes_h=[0.5, 1.5, 3.0, 4.0],  # 1/h air-change rate for (door,extractor)=(0,0),(1,0),(0,1),(1,1); spec range 0.5-5
    p_extractor_on=0.8,      # probability the extractor runs for a given shift; assumed
    door_rate_per_h=0.4,     # door openings per hour during shifts (deliveries); assumed
    door_dur_min=(5, 30),    # door-open duration range, min; assumed
    # ---------------- background ----------------
    bg_mode="rw",            # "rw" = hourly random walk (truth not in estimator span); "knots" = piecewise linear on estimator knots
    bg0=12.0,                # ug/m3 initial background (supply/outdoor air); assumed urban PM2.5 level
    bg_step_sd=0.3,          # ug/m3 per hour random-walk step SD (spec: slow random walk); DESIGN ASSUMPTION (no literature source)
    bg_min=3.0,              # ug/m3 reflecting floor of background; assumed
    # ---------------- schedule ----------------
    schedule="realistic",    # "sync" (strictly synchronous), "realistic" (shared shifts + independent stops), "staggered"
    n_exc_per_week=0,        # planned excitation (30-min off) events per machine per week; swept 0-16
    exc_dur_min=30,          # min duration of a planned off event; assumed tolerable production interruption
    exc_sep_min=60,          # min gap between ANY two excitation events (same or different machine); assumed
    stop_rate_per_h=1 / 3.0, # independent unplanned stoppages per machine-hour (realistic/staggered); assumed
    stop_dur_mean_min=12.0,  # mean extra stoppage duration beyond 3 min; assumed
    job_mean_min=20.0,       # mean job (constant load) duration, min; assumed
    p_idle_job=0.2,          # probability that a job segment is idle (load 0) while machine is on; assumed
    ramp_min=3,              # min power ramp at each start; assumed
    startup_min=10,          # min duration of start-up state term; assumed
    startup_amp=1.0,         # extra state level during start-up (s=1+amp); assumed purge/warm-up emission
    weeks=4,                 # campaign duration in weeks; swept 1-12
    spinup_days=2,           # Sat-Sun spin-up before data start (machines off); removes initial-condition transients
    # ---------------- sensor model ----------------
    network="full",          # sensor network key, see NETWORKS
    logging_min=1,           # logging interval, min; swept 1 vs 5
    species="PM",            # "PM" (ug/m3) or "CO2" (ppm; NDIR-style preset SPECIES_PRESETS applied by make_cfg)
    noise_cv=0.10,           # proportional part of fast noise SD (fraction of reading); lit. CV 7.4-25 % (Sousan 2016), 22+/-13 % (Crilley 2018)
    noise_add=1.0,           # ug/m3 additive floor of fast noise SD; assumed (corrected MAE ~4 ug/m3, Malings 2020, includes other terms)
    noise_phi=0.7,           # AR(1) coefficient of the fast (1-min) noise; assumed, no confirmed numeric value
    slow_gain_sd=0.05,       # SD of a slow, hall-wide multiplicative gain modulation (RH/T-driven), OU process; assumed (Zheng 2018: RH drives error over hours)
    slow_add_sd=1.0,         # ug/m3 SD of a slow per-sensor additive error, OU process; assumed
    slow_tau_min=180.0,      # min correlation time of the slow error components; assumed (hours scale)
    quant=1.0,               # ug/m3 quantisation step; DESIGN ASSUMPTION (integer output of common PM modules, no literature source)
    gain_sd=0.15,            # SD of residual unit-to-unit multiplicative gain after field correction; lit. at best 72 % within 20 % (Tryner 2020)
    aerosol_gain_sd=0.0,     # SD of a per-machine (aerosol-type) response factor; lit. 13->90 % accuracy by aerosol type (Levy Zamora 2019); swept
    offset_sd=3.0,           # ug/m3 SD of sensor offset (estimated for every sensor); assumed
    clip_zero=True,          # readings clipped at 0 (sensor firmware); with negative offsets this censors low FF values
    drift_sd_per_week=0.25,  # ug/m3/week SD of per-sensor linear drift rate; DESIGN ASSUMPTION (no weekly rate in literature), swept
    step_rate_per_week=0.0,  # random step offsets per sensor per week; assumed scenario (jumps reported for NDIR, Mueller 2020)
    step_sd=3.0,             # ug/m3 SD of each step offset; assumed
    # ---------------- analyst knowledge ----------------
    tracer_err=0.25,         # relative SD of per-regime lambda error; lit. mean rel. standard uncertainty 29 % for CO2 decay in the field (Liang & Qiu 2023)
    truth="mixed",           # truth generator: "mixed" (e*P + i*s), "power", "state", "count"
    # ---------------- estimator ----------------
    est_model="power_state", # fitted emission model: "power", "state", "count", "power_state"
    est_k=True,              # estimate k_loss (True) or treat as known (False)
    k_known_value=None,      # value used when est_k is False; None = true value
    est_beta="common",       # "common" single beta, or "per_machine"
    est_drift=False,         # include per-sensor linear drift terms in the estimator
    bg_knot_h=12,            # h, knot spacing of the piecewise-linear background basis
    beta_start_grid=[2.0, 6.0, 20.0],  # m3/min multistart values for beta (fixed, not truth-derived)
    beta_ff_start_grid=[20.0, 60.0, 200.0],  # m3/min multistart values for beta_ff (grid variant), paired with beta starts
    k_start=0.3,             # 1/h starting value for k_loss
    holdout_frac=0.25,       # last fraction of campaign days used for held-out error (model discrimination)
    # ---------------- revision 2026-11-20 (Prof 10 review); defaults reproduce the v2 results exactly ----------------
    emission_scale=1.0,      # multiplies the true e, i, c of every machine (far-field signal-to-noise sweep)
    V_nf_assumed_scale=1.0,  # analyst's NF volumes / true NF volumes (NF-volume misspecification)
    power_gain_sd=0.0,       # SD of a per-machine multiplicative power-meter gain error seen by the analyst
    power_noise_cv=0.0,      # relative SD of independent per-minute power-meter noise seen by the analyst
    clock_offset_min=0,      # analyst's power/state records lag (+) or lead (-) the true schedule by this many minutes
    sensor_nl_exp=1.0,       # response exponent above sensor_nl_c0 (1 = linear); <1 saturates at high concentrations
    sensor_nl_c0=20.0,       # ug/m3 onset of the non-linear response
    gain_trend_sd=0.0,       # SD of a node-specific relative gain drift per week (fouling, ageing)
    n_ff_assumed=None,       # analyst's number of FF cells (None = truth); 1 with a 4-cell truth tests a non-uniform FF
)

# CO2-like species: conservative tracer with an NDIR-style error model. Datasheet-level DESIGN ASSUMPTIONS
# (ppm units; lit. NDIR errors 2-21 ppm, 8-12 ppm long-term: Martin 2017, Mueller 2020, Zimmerman 2018).
# Emission values keep the same numbers as the PM case but are read as ppm*m3/min (emission_scale).
SPECIES_PRESETS = {
    "PM": {},
    "CO2": dict(k_loss_h=0.0, bg0=420.0, bg_step_sd=1.0, bg_min=380.0, noise_add=10.0, noise_cv=0.02,
                noise_phi=0.7, slow_gain_sd=0.0, slow_add_sd=3.0, quant=1.0, gain_sd=0.03, offset_sd=15.0,
                drift_sd_per_week=1.0, step_sd=10.0, est_k=False),
}

# Sensor networks: "ff" = list of FF cells carrying a node, "nf" = list of machine indices with an NF node.
NETWORKS = {
    "full": dict(ff=[0], nf="all"),          # FF node + NF node at every machine (M+1 nodes)
    "ff_only": dict(ff=[0], nf=[]),          # single FF node
    "ff_nf1": dict(ff=[0], nf=[0]),          # FF + NF at machine 1
    "ff_nf2_hi": dict(ff=[0], nf=[0, 1]),    # FF + NF at machines 1-2
    "ff_nf2_lo": dict(ff=[0], nf=[2, 3]),    # FF + NF at machines 3-4
    "nf_all": dict(ff=[], nf="all"),         # NF at every machine, no FF node
    "nf2": dict(ff=[], nf=[0, 1]),           # NF at machines 1-2 only
    # 2x2 far-field grid variants (machine m sits in FF cell m mod 4)
    "grid_ff1": dict(ff=[0], nf=[]),         # one FF node in cell 1
    "grid_ff4": dict(ff=[0, 1, 2, 3], nf=[]),  # one FF node in each cell
    "grid_ff1_nfall": dict(ff=[0], nf="all"),  # one FF node + NF at every machine
}

# ---------------- sweep ranges ----------------
SWEEPS = dict(
    nodes=["ff_only", "ff_nf1", "ff_nf2_hi", "ff_nf2_lo", "full", "nf_all", "nf2"],
    nodes_grid=["grid_ff1", "grid_ff4", "grid_ff1_nfall"],
    excitation=[("sync", 0), ("sync", 1), ("sync", 2), ("sync", 4), ("sync", 8), ("sync", 16),
                ("realistic", 0), ("realistic", 4), ("staggered", 0)],
    weeks=[1, 2, 4, 8, 12],
    logging=[1, 5],
    noise_cv=[0.03, 0.07, 0.10, 0.15, 0.25],
    drift=[0.0, 0.5, 2.0],
    gain_sd=[0.0, 0.05, 0.15, 0.25],
    tracer_err=[0.0, 0.10, 0.20, 0.30, 0.40],
    beta=[0.5, 1.5, 3.5, 8.0, 19.0],
    V_nf_scale=[0.25, 1.0, 4.0],
    M=[2, 3, 4, 6, 8],
)

N_REP_HEADLINE = 100   # Monte Carlo replicates per cell for headline sweeps (spec >= 100)
N_REP_SECONDARY = 30   # replicates for secondary sweeps (instruction >= 30)
N_REP_CHECK = 200      # replicates for the coverage sanity check


def make_cfg(**over):
    cfg = copy.deepcopy(DEFAULTS)
    sp = over.get("species", cfg["species"])
    cfg.update(copy.deepcopy(SPECIES_PRESETS[sp]))
    for k, v in over.items():
        if k not in cfg:
            raise KeyError(k)
        cfg[k] = v
    return cfg
