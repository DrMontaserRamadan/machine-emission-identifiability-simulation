# Simulation code: identifiability of machine-level emission attribution

All inputs are synthetic. No measured data (and none of the repository's factory CSV files) are read.

## Reproduce everything (one command)

    cd code        # from the deposit root
    sh run_sweeps.sh

`run_sweeps.sh` runs each experiment in its own Python process (so an interrupted job loses at most the
cells in progress), then builds the figures and `results/RESULTS_SUMMARY.md`. Equivalent single-process
form: `python run_all.py`. Other forms:

    python run_all.py nodes tracer --no-report   # selected experiments only
    python run_all.py --report                   # figures + summary from existing results/*.json

Completed cells are checkpointed in `results/_partial_v2/<experiment>/<cell>.json`; a re-run skips them.
Delete `results/_partial_v2/` to recompute from scratch. Wall time on the 12-logical-core development
machine is recorded in each JSON (`runtime_s_this_invocation`) and in `results/run_log.txt`.

Requirements: Python 3.13, numpy 2.4, scipy 1.17, matplotlib 3.10, numba 0.65 (used for the
simulation and normal-equation kernels; `simulate.py` also contains a pure numpy/scipy path, and
`estimate.DesignNumpy` is a pure numpy reference for the design operations; agreement is checked).

## Modules

- `config.py` all defaults, sweep ranges and replicate counts, each with a justification comment
  (literature-backed values cite the sensor-metrology co-author's verified sources; others are labelled
  design assumptions). `make_cfg(**overrides)` builds a scenario; `species="CO2"` applies the NDIR preset.
- `simulate.py` schedules (power, state, production count, door/extractor regimes), background, the
  multizone mass balance (exact zero-order-hold discretisation per ventilation regime), and the
  low-cost sensor model (gain, slow gain modulation, offset, drift, steps, proportional + additive
  AR(1) noise, slow additive error, quantisation, clipping at zero, block averaging).
- `estimate.py` output-error estimator: emission terms, background basis and offsets are linear and are
  solved exactly (variable projection); beta, k_loss and beta_ff are fitted by damped Gauss-Newton with a
  true multistart: three fixed starts (beta 2, 6, 20 m3/min paired with beta_ff 20, 60, 200 m3/min, k 0.3 /h;
  none derived from the truth). A short unweighted Gauss-Newton runs from every start, the noise model
  (AR(1) phi, weights) is estimated at the best of these, full Gauss-Newton then runs from every distinct
  stage-1 end point under that common noise model, and the lowest objective is kept. "Converged" means the
  iteration stopped on a small step or because no damped step decreased the objective (stop reason is
  recorded per replicate); replicates that hit the iteration limit are flagged. Each cell JSON gives
  all-replicate summaries (summary/params) and converged-only summaries (summary_conv/params_conv);
  feasible GLS with AR(1) prewhitening and heteroscedastic weights; HAC (time-block sandwich) standard
  errors; profile likelihood; Fisher information at the truth; held-out error.
- `experiments.py` every sweep, the model-discrimination and profile experiments, and the sanity checks.
  Replicate seeds: `SeedSequence([BASE_SEED, crc32(experiment), rep])`, identical across the cells of one
  experiment (common random numbers).
- `figures.py`, `report.py` figures (600 dpi PNG + PDF; main figures `Fig_main1..3`, supplementary
  `fig01..fig12`) and `results/RESULTS_SUMMARY.md`, read only from the JSON files.
- `compare_v1_v2.py` (historical comparison with an earlier code version) runs only when `results_v1/` exists; those archived v1 results are not part of this deposit, so `report.py` skips it.

Code-version record: every results JSON stores the SHA-256 of the computational modules (config,
simulate, estimate, experiments, run_all). figures/report/compare only read JSON; their hashes are listed
in RESULTS_SUMMARY.md.

## Outputs

`results/<experiment>.json` contains, per cell: the overrides and full configuration, seeds, replicate
count, per-parameter bias / RMSE / relative SE / coverage, cell summaries, Fisher-information results for
replicate 0, raw per-replicate estimates and SEs, plus code SHA-256 of every `.py` file and environment
versions. `results/checks.json` holds the sanity checks.

## Notes on specific design choices

- Synchronous schedule ("sync"): machines share the two-shift frame and the common breaks, but each
  machine's shift start and end carry 0-3 min jitter and each common break 0-2 min jitter (drawn per
  machine and day), and machine loads vary independently. Results for the synchronous cells (for example
  the single-FF-node i_m relative SE with no planned events) depend on this residual asynchrony; a strictly
  simultaneous schedule would be less identifiable.
- Clipping at zero: the default sensor model clips readings at 0 and the default estimator fits clipped
  readings as genuine. `results/clipping_check.json` is a sensitivity run (gain SD 0, offset SD 3) with the
  optional `mask_clipped=True` estimator setting, which excludes readings equal to 0 (and the following row,
  because of prewhitening) from the fit. That option is off in every other experiment. Run it with
  `python run_all.py clipping_check`.
