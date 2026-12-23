# Results summary: identifiability of machine-level emission attribution (simulation only)

Every number below was produced by the simulator in `code/` and copied into this file by `code/report.py` from `results/*.json`. No field measurements are used anywhere. Figures are in `figures/` as 600 dpi PNG and PDF.

## Conventions

- Default design: M = 4 machines, V = 3000 m3 hall with one well-mixed FF zone, NF volumes 4, 2, 6, 3 m3, beta = 3.5 m3/min, PM-like species with k_loss = 0.5 /h (estimated), 4 weeks, 1-min logging, 'realistic' two-shift schedule with no planned excitation, network 'full' (FF node plus an NF node at each machine), proportional noise CV 0.1 plus 1 ug/m3 floor (AR(1) phi 0.7 per min), slow hall-wide gain modulation SD 0.05 and slow additive error SD 1 ug/m3 (tau 180 min), unit gain error SD 0.15, offsets SD 3 ug/m3, drift SD 0.25 ug/m3/week, tracer error SD 0.25. Truth generator 'mixed' (E = e P + i s); fitted model power+state.
- 'relSE' = estimator-reported standard error divided by the true value (for beta: SE of log beta). 'max med. relSE e' = largest, over machines, of the Monte Carlo median relative SE of e_m. 'relRMSE' = RMSE of the estimates over replicates divided by the true value (includes bias). 'cov95' = fraction of replicates whose Wald 95 % CI contains the true value. 'reps all e relSE<25%' = fraction of replicates in which every e_m had relative SE < 25 %. 'reps all e err<25%' = fraction of replicates in which every e_m was within 25 % of its true value. 'FIM cond' = condition number of the relative-scaled Fisher information of the interest block (e, i, beta, k) after Schur complement over nuisance terms, evaluated at the truth for replicate 0 (fast noise only).
- Code version: every results JSON carries the same SHA-256 for the computational modules: config.py 3fe3d01a49a0, estimate.py 1ed509ef34f5, experiments.py 9b86f21fecb2, run_all.py adbc5799134f, simulate.py ae34eb78f35f.
- Figure and report scripts (read the JSON files only): figures.py 3d8b9efa2592, report.py 372e7ee6d376, compare_v1_v2.py 64b52eae50f2.
- Estimation: true multistart (fixed starts beta 2, 6, 20 m3/min paired with beta_ff 20, 60, 200 m3/min; k 0.3 /h); Gauss-Newton is run from every start and the lowest objective is kept. 'n conv' = replicates whose Gauss-Newton stopped on a small step or on no further descent (not on the iteration limit); the main columns use all replicates, the 'conv-only' columns only converged ones. 'frac beta at upper bound' = share of replicates with beta at the 300 m3/min search bound.
- Figures: main Figure 1 = Fig_main1_network_gain (a: networks, b-c: gain error SD); main Figure 2 = Fig_main2_excitation_duration (a-b: planned events, c-d: duration); main Figure 3 = Fig_main3_machines_tracer (a-b: machine count, c-d: tracer error). fig01-fig12 are supplementary.
- Identifiability criterion used in the design rules: precision = worst-machine median relSE < 25%; accuracy = worst-machine relRMSE < 25%. The second criterion is affected by model misspecification (gain error, tracer error, slow sensor error, background approximation) that the reported SE does not include.

## Sanity checks (results/checks.json)

- mass_conservation_numba: passed = True; max_rel_error = 1.76e-12
- mass_conservation_modal: passed = True; max_rel_error = 5.07e-13
- steady_state_k0: passed = True; max_rel_error = 2.43e-14
- steady_state_k0.5: passed = True; max_rel_error = 2.36e-15
- exact_discretisation_vs_DOP853: passed = True; max_rel_error = 7.14e-14
- numba_vs_modal_lfilter: passed = True; max_rel_diff = 8.43e-15
- noise_free_recovery_full: passed = True; max_rel_error = 1.39e-07
- noise_free_recovery_ff_only: passed = True; max_rel_error = 1.13e-10
- noise_free_recovery_ff_nf2_hi: passed = True; max_rel_error = 5.21e-12
- coverage_easy_full: passed = True; mean_coverage = 0.943; min_coverage = 0.925; binomial band 0.92-0.98, n = 200
- coverage_easy_ff_only_sync_exc8: passed = True; mean_coverage = 0.931; min_coverage = 0.9; binomial band 0.92-0.98, n = 200
  - coverage_easy_full per parameter: e1 0.945, e2 0.925, e3 0.93, e4 0.955, i1 0.95, i2 0.93, i3 0.945, i4 0.965, beta 0.955, k 0.925
  - coverage_easy_ff_only_sync_exc8 per parameter: e1 0.925, e2 0.9, e3 0.93, e4 0.935, i1 0.94, i2 0.925, i3 0.95, i4 0.94, beta 0.935, k 0.93
- all checks passed: True

## (a) Fisher information and Cramer-Rao bounds (results/fim.json; figure fig01_fim_correlation)

Varied: network and schedule at default settings, one seeded dataset each.

- default_full: rank 10 of 10, condition number 144; CRB relative SE: e1 0.00742, e2 0.00754, e3 0.00776, e4 0.00734, i1 0.00762, i2 0.0062, i3 0.00977, i4 0.00704, logbeta 0.00284, k 0.0105
  - largest |correlations|: e3-i3 -0.695, e1-i1 -0.613, e4-i4 -0.578
  - within-machine corr(P_m, s_m): 0.844, 0.837, 0.867, 0.848
- ff_only: rank 10 of 10, condition number 705; CRB relative SE: e1 0.111, e2 0.0985, e3 0.138, e4 0.106, i1 0.233, i2 0.149, i3 0.325, i4 0.177, logbeta 0.245, k 0.0303
  - largest |correlations|: e3-i3 -0.646, e4-i4 -0.614, e1-i1 -0.591
  - within-machine corr(P_m, s_m): 0.844, 0.837, 0.867, 0.848
- ff_nf2_hi: rank 10 of 10, condition number 3.75e+04; CRB relative SE: e1 0.00829, e2 0.00825, e3 0.112, e4 0.0848, i1 0.00778, i2 0.0066, i3 0.234, i4 0.127, logbeta 0.00398, k 0.0178
  - largest |correlations|: e3-i3 -0.724, e4-i4 -0.672, e1-logbeta 0.607
  - within-machine corr(P_m, s_m): 0.844, 0.837, 0.867, 0.848
- ff_only_sync_exc8: rank 10 of 10, condition number 1.54e+03; CRB relative SE: e1 0.116, e2 0.0986, e3 0.139, e4 0.098, i1 0.284, i2 0.191, i3 0.421, i4 0.229, logbeta 0.219, k 0.0259
  - largest |correlations|: e3-i3 -0.662, e4-i4 -0.602, e1-i1 -0.586
  - within-machine corr(P_m, s_m): 0.863, 0.843, 0.875, 0.859
- ff_only_sync_exc0: rank 10 of 10, condition number 2.00e+04; CRB relative SE: e1 0.115, e2 0.0943, e3 0.145, e4 0.0974, i1 1.11, i2 0.71, i3 1.65, i4 0.874, logbeta 0.276, k 0.0288
  - largest |correlations|: i3-logbeta 0.522, i2-i3 -0.458, logbeta-k -0.447
  - within-machine corr(P_m, s_m): 0.865, 0.842, 0.888, 0.86

## (b) Node count and placement (results/nodes.json; figure fig02_nodes)

Varied: Node count and placement. Single well-mixed FF (first 7) and 2x2 FF grid (machine m in cell m mod 4; beta_ff estimated). Replicates per cell: 100.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ff_only | 0.203 | 0.435 | 0.303 | 0.0578 | 0.392 | 0.548 | 0.0368 | 0.673 | 0.873 | 0.7 | 0.82 | 0.15 | 1.12e+03 | 100 | 98 | 0.09 | 0.392 | 0.679 |
| ff_nf1 | 0.215 | 0.429 | 0.0072 | 0.0453 | 0.393 | 0.6 | 0.0413 | 0.552 | 0.623 | 0.9 | 0.71 | 0.19 | 1.91e+04 | 100 | 100 | 0 | 0.393 | 0.552 |
| ff_nf2_hi | 0.239 | 0.458 | 0.00418 | 0.0418 | 0.389 | 0.777 | 0.0621 | 0.405 | 0.443 | 0.8 | 0.59 | 0.23 | 2.48e+04 | 100 | 100 | 0 | 0.389 | 0.405 |
| ff_nf2_lo | 0.206 | 0.313 | 0.00477 | 0.0426 | 0.419 | 0.527 | 0.05 | 0.378 | 0.413 | 0.9 | 0.87 | 0.27 | 1.09e+04 | 100 | 100 | 0 | 0.419 | 0.378 |
| full | 0.011 | 0.0124 | 0.00329 | 0.0307 | 0.178 | 0.14 | 0.0333 | 0.06 | 0.09 | 1 | 1 | 0.59 | 127 | 100 | 100 | 0 | 0.178 | 0.06 |
| nf_all | 0.0109 | 0.0124 | 0.00326 | 0.0291 | 0.186 | 0.149 | 0.0344 | 0.065 | 0.09 | 1 | 1 | 0.52 | 130 | 100 | 100 | 0 | 0.186 | 0.065 |
| nf2 | 0.33 | 0.672 | 0.00414 | 0.0463 | 0.461 | 0.839 | 0.0411 | 0.448 | 0.498 | 0.6 | 0.09 | 0.1 | 7.54e+04 | 100 | 100 | 0 | 0.461 | 0.448 |
| grid_ff1 | 0.25 | 0.547 | 0.29 | 0.0666 | 0.474 | 0.679 | 0.0712 | 0.67 | 0.83 | 0.545 | 0.43 | 0.08 | 1.52e+03 | 100 | 91 | 0 | 0.488 | 0.662 |
| grid_ff4 | 0.1 | 0.176 | 0.116 | 0.0393 | 0.35 | 0.855 | 0.219 | 0.367 | 0.28 | 1 | 1 | 0.11 | 535 | 100 | 100 | 0 | 0.35 | 0.367 |
| grid_ff1_nfall | 0.011 | 0.0123 | 0.00333 | 0.03 | 0.17 | 0.14 | 0.0298 | 0.065 | 0.09 | 1 | 1 | 0.61 | 1.82e+03 | 100 | 99 | 0 | 0.171 | 0.0631 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0109 (nf_all) to 0.33 (nf2). Cells with all e_m median relative SE < 25 %: 8 of 10 (ff_only, ff_nf1, ff_nf2_hi, ff_nf2_lo, full, nf_all, grid_ff4, grid_ff1_nfall). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full, nf_all, grid_ff1_nfall.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0123 (grid_ff1_nfall) to 0.672 (nf2). Cells with all i_m median relative SE < 25 %: 4 of 10 (full, nf_all, grid_ff4, grid_ff1_nfall). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full, nf_all, grid_ff1_nfall.
- Mean nominal 95 % CI coverage of e_m ranged from 0.06 (full) to 0.673 (ff_only).

## (c) Schedule collinearity and planned excitation events (results/excitation.json; figure fig03_excitation)

Varied: Schedule collinearity (sync/realistic/staggered) and number of planned 30-min off events per machine per week. Replicates per cell: 100.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__sync_exc0 | 0.0116 | 0.0141 | 0.00444 | 0.0312 | 0.168 | 0.152 | 0.0149 | 0.113 | 0.143 | 1 | 1 | 0.64 | 153 | 100 | 100 | 0 | 0.168 | 0.113 |
| full__sync_exc1 | 0.0118 | 0.0141 | 0.00433 | 0.0302 | 0.168 | 0.153 | 0.0135 | 0.0975 | 0.14 | 1 | 1 | 0.61 | 150 | 100 | 100 | 0 | 0.168 | 0.0975 |
| full__sync_exc2 | 0.0115 | 0.0141 | 0.00422 | 0.0301 | 0.169 | 0.151 | 0.0126 | 0.1 | 0.138 | 1 | 1 | 0.63 | 151 | 100 | 100 | 0 | 0.169 | 0.1 |
| full__sync_exc4 | 0.0115 | 0.0138 | 0.00403 | 0.0302 | 0.169 | 0.15 | 0.0144 | 0.11 | 0.145 | 1 | 1 | 0.63 | 151 | 100 | 100 | 0 | 0.169 | 0.11 |
| full__sync_exc8 | 0.0114 | 0.0135 | 0.00384 | 0.0292 | 0.169 | 0.147 | 0.0135 | 0.103 | 0.138 | 1 | 1 | 0.63 | 144 | 100 | 100 | 0 | 0.169 | 0.103 |
| full__sync_exc16 | 0.0114 | 0.0131 | 0.00372 | 0.0306 | 0.17 | 0.145 | 0.0135 | 0.107 | 0.14 | 1 | 1 | 0.61 | 139 | 100 | 100 | 0 | 0.17 | 0.107 |
| full__realistic_exc0 | 0.011 | 0.0125 | 0.00323 | 0.0302 | 0.173 | 0.139 | 0.0159 | 0.0875 | 0.128 | 1 | 1 | 0.62 | 124 | 100 | 100 | 0 | 0.173 | 0.0875 |
| full__realistic_exc4 | 0.0109 | 0.0123 | 0.00303 | 0.0306 | 0.174 | 0.138 | 0.0159 | 0.0825 | 0.12 | 1 | 1 | 0.6 | 125 | 100 | 100 | 0 | 0.174 | 0.0825 |
| full__staggered_exc0 | 0.0114 | 0.0128 | 0.00328 | 0.0359 | 0.175 | 0.133 | 0.0134 | 0.1 | 0.14 | 1 | 1 | 0.6 | 124 | 100 | 100 | 0 | 0.175 | 0.1 |
| ff_only__sync_exc0 | 0.221 | 1.81 | 0.302 | 0.053 | 0.372 | 4.73 | 0.0684 | 0.73 | 0.877 | 0.5 | 0.69 | 0.13 | 2.26e+04 | 100 | 93 | 0.05 | 0.377 | 0.737 |
| ff_only__sync_exc1 | 0.215 | 1 | 0.298 | 0.0546 | 0.387 | 1.24 | 0.0762 | 0.748 | 0.89 | 0.5 | 0.71 | 0.15 | 7.01e+03 | 100 | 96 | 0.05 | 0.391 | 0.745 |
| ff_only__sync_exc2 | 0.215 | 0.837 | 0.285 | 0.0553 | 0.365 | 1.14 | 0.0819 | 0.712 | 0.87 | 0.5 | 0.72 | 0.18 | 3.22e+03 | 100 | 97 | 0.07 | 0.358 | 0.724 |
| ff_only__sync_exc4 | 0.215 | 0.669 | 0.295 | 0.0541 | 0.367 | 0.917 | 0.0761 | 0.72 | 0.892 | 0.5 | 0.73 | 0.1 | 1.69e+03 | 100 | 98 | 0.03 | 0.363 | 0.722 |
| ff_only__sync_exc8 | 0.217 | 0.56 | 0.292 | 0.0541 | 0.372 | 0.677 | 0.0721 | 0.715 | 0.86 | 0.6 | 0.77 | 0.19 | 1.25e+03 | 100 | 98 | 0.05 | 0.367 | 0.722 |
| ff_only__sync_exc16 | 0.216 | 0.517 | 0.275 | 0.0548 | 0.415 | 0.747 | 0.117 | 0.68 | 0.855 | 0.6 | 0.78 | 0.13 | 996 | 100 | 95 | 0.07 | 0.405 | 0.697 |
| ff_only__realistic_exc0 | 0.207 | 0.438 | 0.338 | 0.0555 | 0.365 | 0.539 | 0.0813 | 0.685 | 0.89 | 0.7 | 0.82 | 0.12 | 959 | 100 | 96 | 0.09 | 0.365 | 0.693 |
| ff_only__realistic_exc4 | 0.204 | 0.422 | 0.336 | 0.0566 | 0.389 | 0.568 | 0.0601 | 0.71 | 0.855 | 0.7 | 0.82 | 0.18 | 876 | 100 | 98 | 0.07 | 0.374 | 0.717 |
| ff_only__staggered_exc0 | 0.199 | 0.403 | 0.434 | 0.0714 | 0.342 | 0.515 | 0.0631 | 0.735 | 0.815 | 0.7 | 0.81 | 0.24 | 683 | 100 | 91 | 0.15 | 0.338 | 0.747 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0109 (full__realistic_exc4) to 0.221 (ff_only__sync_exc0). Cells with all e_m median relative SE < 25 %: 18 of 18 (full__sync_exc0, full__sync_exc1, full__sync_exc2, full__sync_exc4, full__sync_exc8, full__sync_exc16, full__realistic_exc0, full__realistic_exc4, full__staggered_exc0, ff_only__sync_exc0, ff_only__sync_exc1, ff_only__sync_exc2, ff_only__sync_exc4, ff_only__sync_exc8, ff_only__sync_exc16, ff_only__realistic_exc0, ff_only__realistic_exc4, ff_only__staggered_exc0). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__sync_exc0, full__sync_exc1, full__sync_exc2, full__sync_exc4, full__sync_exc8, full__sync_exc16, full__realistic_exc0, full__realistic_exc4, full__staggered_exc0.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0123 (full__realistic_exc4) to 1.81 (ff_only__sync_exc0). Cells with all i_m median relative SE < 25 %: 9 of 18 (full__sync_exc0, full__sync_exc1, full__sync_exc2, full__sync_exc4, full__sync_exc8, full__sync_exc16, full__realistic_exc0, full__realistic_exc4, full__staggered_exc0). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__sync_exc0, full__sync_exc1, full__sync_exc2, full__sync_exc4, full__sync_exc8, full__sync_exc16, full__realistic_exc0, full__realistic_exc4, full__staggered_exc0.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0825 (full__realistic_exc4) to 0.748 (ff_only__sync_exc1).

- full: planned events placed / requested per replicate (mean): 1/wk: 16.0/16.0, 2/wk: 32.0/32.0, 4/wk: 64.0/64.0, 8/wk: 128.0/128.0, 16/wk: 147.5/256.0
- ff_only: planned events placed / requested per replicate (mean): 1/wk: 16.0/16.0, 2/wk: 32.0/32.0, 4/wk: 64.0/64.0, 8/wk: 128.0/128.0, 16/wk: 147.5/256.0

## (d) Campaign duration (results/duration.json; figure fig04_duration)

Varied: Campaign duration in weeks. Replicates per cell: 100.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__w1 | 0.021 | 0.0218 | 0.00578 | 0.0502 | 0.191 | 0.146 | 0.0256 | 0.172 | 0.235 | 1 | 1 | 0.52 | 157 | 100 | 100 | 0 | 0.191 | 0.172 |
| full__w2 | 0.0156 | 0.0168 | 0.00453 | 0.0354 | 0.191 | 0.146 | 0.0213 | 0.142 | 0.177 | 1 | 1 | 0.52 | 128 | 100 | 100 | 0 | 0.191 | 0.142 |
| full__w4 | 0.0113 | 0.0124 | 0.00318 | 0.0294 | 0.19 | 0.141 | 0.0207 | 0.0975 | 0.122 | 1 | 1 | 0.51 | 134 | 100 | 100 | 0 | 0.19 | 0.0975 |
| full__w8 | 0.00808 | 0.00899 | 0.00235 | 0.0222 | 0.187 | 0.144 | 0.0207 | 0.06 | 0.07 | 1 | 1 | 0.52 | 132 | 100 | 100 | 0 | 0.187 | 0.06 |
| full__w12 | 0.00665 | 0.00749 | 0.00196 | 0.0185 | 0.189 | 0.143 | 0.0205 | 0.0425 | 0.0725 | 1 | 1 | 0.55 | 129 | 100 | 100 | 0 | 0.189 | 0.0425 |
| ff_only__w1 | 0.342 | 0.746 | 0.587 | 0.0978 | 0.644 | 1.15 | 0.111 | 0.772 | 0.86 | 0.2 | 0.01 | 0.02 | 461 | 100 | 91 | 0.12 | 0.662 | 0.769 |
| ff_only__w2 | 0.272 | 0.575 | 0.41 | 0.0774 | 0.411 | 0.749 | 0.105 | 0.758 | 0.875 | 0.4 | 0.28 | 0.08 | 698 | 100 | 97 | 0.11 | 0.413 | 0.771 |
| ff_only__w4 | 0.202 | 0.429 | 0.327 | 0.0555 | 0.353 | 0.572 | 0.0798 | 0.67 | 0.847 | 0.7 | 0.92 | 0.1 | 365 | 100 | 98 | 0.08 | 0.35 | 0.676 |
| ff_only__w8 | 0.146 | 0.312 | 0.247 | 0.042 | 0.313 | 0.401 | 0.055 | 0.605 | 0.812 | 0.9 | 1 | 0.32 | 981 | 100 | 96 | 0.07 | 0.303 | 0.622 |
| ff_only__w12 | 0.125 | 0.266 | 0.206 | 0.0347 | 0.302 | 0.427 | 0.0607 | 0.532 | 0.757 | 0.9 | 1 | 0.4 | 832 | 100 | 99 | 0.07 | 0.3 | 0.538 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.00665 (full__w12) to 0.342 (ff_only__w1). Cells with all e_m median relative SE < 25 %: 8 of 10 (full__w1, full__w2, full__w4, full__w8, full__w12, ff_only__w4, ff_only__w8, ff_only__w12). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__w1, full__w2, full__w4, full__w8, full__w12.
- state coefficients i_m: worst-machine median relative SE ranged from 0.00749 (full__w12) to 0.746 (ff_only__w1). Cells with all i_m median relative SE < 25 %: 5 of 10 (full__w1, full__w2, full__w4, full__w8, full__w12). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__w1, full__w2, full__w4, full__w8, full__w12.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0425 (full__w12) to 0.772 (ff_only__w1).

## (e) Logging interval (results/logging.json; figure fig09_logging)

Varied: Logging interval (block averages of 1-min samples). Replicates per cell: 30.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__log1 | 0.0113 | 0.0124 | 0.00325 | 0.0278 | 0.208 | 0.166 | 0.0477 | 0.0917 | 0.108 | 1 | 1 | 0.4 | 125 | 30 | 30 | 0 | 0.208 | 0.0917 |
| full__log5 | 0.0146 | 0.0168 | 0.00641 | 0.03 | 0.198 | 0.182 | 0.0451 | 0.142 | 0.15 | 1 | 1 | 0.467 | 184 | 30 | 30 | 0 | 0.198 | 0.142 |
| ff_only__log1 | 0.196 | 0.416 | 0.251 | 0.0513 | 0.364 | 0.537 | 0.108 | 0.742 | 0.833 | 0.7 | 0.933 | 0.167 | 973 | 30 | 29 | 0.0667 | 0.368 | 0.733 |
| ff_only__log5 | 0.192 | 0.389 | 0.251 | 0.0498 | 0.343 | 0.504 | 0.0968 | 0.733 | 0.842 | 0.7 | 0.967 | 0.167 | 923 | 30 | 29 | 0.1 | 0.347 | 0.724 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0113 (full__log1) to 0.196 (ff_only__log1). Cells with all e_m median relative SE < 25 %: 4 of 4 (full__log1, full__log5, ff_only__log1, ff_only__log5). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__log1, full__log5.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0124 (full__log1) to 0.416 (ff_only__log1). Cells with all i_m median relative SE < 25 %: 2 of 4 (full__log1, full__log5). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__log1, full__log5.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0917 (full__log1) to 0.742 (ff_only__log1).

## (f) Sensor noise, gain, slow error, drift and steps (results/sensor.json; figure fig07a_noise_cv, fig07b_gain)

Varied: Sensor error model: proportional noise CV; unit gain error SD; slow error components off (0x) or doubled (2x) relative to default; per-machine aerosol response factor SD 0.2; linear drift with/without drift terms in the estimator; random step offsets (0.5 per sensor-week, SD 3 ug/m3); no clipping at zero. Replicates per cell: 30.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__cv0.03 | 0.00694 | 0.00709 | 0.00124 | 0.0219 | 0.171 | 0.155 | 0.0411 | 0.0417 | 0.0667 | 1 | 1 | 0.633 | 179 | 30 | 30 | 0 | 0.171 | 0.0417 |
| full__cv0.07 | 0.00961 | 0.00993 | 0.0024 | 0.0282 | 0.187 | 0.15 | 0.0435 | 0.0833 | 0.0833 | 1 | 1 | 0.533 | 137 | 30 | 30 | 0 | 0.187 | 0.0833 |
| full__cv0.1 | 0.0114 | 0.012 | 0.00331 | 0.0289 | 0.188 | 0.15 | 0.0438 | 0.075 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.188 | 0.075 |
| full__cv0.15 | 0.0145 | 0.0161 | 0.00475 | 0.0294 | 0.189 | 0.15 | 0.0438 | 0.075 | 0.133 | 1 | 1 | 0.5 | 132 | 30 | 30 | 0 | 0.189 | 0.075 |
| full__cv0.25 | 0.0213 | 0.0245 | 0.0074 | 0.0329 | 0.191 | 0.148 | 0.044 | 0.158 | 0.183 | 1 | 1 | 0.5 | 132 | 30 | 30 | 0 | 0.191 | 0.158 |
| ff_only__cv0.03 | 0.17 | 0.347 | 0.195 | 0.0481 | 0.253 | 0.498 | 0.0394 | 0.8 | 0.775 | 0.8 | 0.933 | 0.367 | 1.09e+03 | 30 | 29 | 0.0333 | 0.249 | 0.828 |
| ff_only__cv0.07 | 0.192 | 0.408 | 0.271 | 0.0516 | 0.274 | 0.518 | 0.023 | 0.792 | 0.842 | 0.7 | 0.9 | 0.333 | 929 | 30 | 29 | 0.0667 | 0.269 | 0.81 |
| ff_only__cv0.1 | 0.213 | 0.47 | 0.333 | 0.0543 | 0.285 | 0.541 | 0.0278 | 0.783 | 0.867 | 0.7 | 0.867 | 0.3 | 899 | 30 | 30 | 0.0667 | 0.285 | 0.783 |
| ff_only__cv0.15 | 0.251 | 0.561 | 0.432 | 0.0607 | 0.302 | 0.571 | 0.0393 | 0.808 | 0.867 | 0.4 | 0.433 | 0.233 | 886 | 30 | 30 | 0.1 | 0.302 | 0.808 |
| ff_only__cv0.25 | 0.332 | 0.778 | 0.615 | 0.0744 | 0.371 | 0.687 | 0.0598 | 0.858 | 0.942 | 0.3 | 0.0333 | 0.1 | 883 | 30 | 30 | 0.167 | 0.371 | 0.858 |
| full__gain0 | 0.0112 | 0.012 | 0.00312 | 0.0284 | 0.0149 | 0.0145 | 0.00426 | 0.925 | 0.95 | 1 | 1 | 1 | 134 | 30 | 30 | 0 | 0.0149 | 0.925 |
| full__gain0.05 | 0.0111 | 0.012 | 0.00319 | 0.0285 | 0.0664 | 0.0505 | 0.0136 | 0.283 | 0.333 | 1 | 1 | 1 | 134 | 30 | 30 | 0 | 0.0664 | 0.283 |
| full__gain0.15 | 0.0114 | 0.012 | 0.00331 | 0.0289 | 0.188 | 0.15 | 0.0438 | 0.075 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.188 | 0.075 |
| full__gain0.25 | 0.0117 | 0.0121 | 0.00337 | 0.0302 | 0.308 | 0.256 | 0.0764 | 0.0583 | 0.05 | 1 | 1 | 0.2 | 134 | 30 | 30 | 0 | 0.308 | 0.0583 |
| ff_only__gain0 | 0.209 | 0.455 | 0.307 | 0.055 | 0.27 | 0.478 | 0.0238 | 0.833 | 0.875 | 0.7 | 0.8 | 0.233 | 899 | 30 | 29 | 0.1 | 0.275 | 0.845 |
| ff_only__gain0.05 | 0.211 | 0.46 | 0.324 | 0.0557 | 0.256 | 0.492 | 0.0271 | 0.825 | 0.875 | 0.7 | 0.833 | 0.233 | 899 | 30 | 30 | 0.0667 | 0.256 | 0.825 |
| ff_only__gain0.15 | 0.213 | 0.47 | 0.333 | 0.0543 | 0.285 | 0.541 | 0.0278 | 0.783 | 0.867 | 0.7 | 0.867 | 0.3 | 899 | 30 | 30 | 0.0667 | 0.285 | 0.783 |
| ff_only__gain0.25 | 0.207 | 0.463 | 0.325 | 0.0537 | 0.334 | 0.58 | 0.0331 | 0.775 | 0.825 | 0.7 | 0.867 | 0.333 | 899 | 30 | 28 | 0.1 | 0.321 | 0.821 |
| full__slow0x | 0.00794 | 0.00946 | 0.00325 | 0.0134 | 0.185 | 0.15 | 0.0465 | 0.05 | 0.0417 | 1 | 1 | 0.5 | 134 | 30 | 30 | 0 | 0.185 | 0.05 |
| full__slow2x | 0.0165 | 0.0172 | 0.00358 | 0.0481 | 0.189 | 0.149 | 0.0415 | 0.117 | 0.15 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.189 | 0.117 |
| ff_only__slow0x | 0.138 | 0.317 | 0.228 | 0.0294 | 0.234 | 0.414 | 0.0257 | 0.692 | 0.825 | 0.9 | 1 | 0.6 | 899 | 30 | 28 | 0.1 | 0.228 | 0.705 |
| ff_only__slow2x | 0.331 | 0.635 | 0.451 | 0.0896 | 0.38 | 0.737 | 0.0826 | 0.842 | 0.842 | 0.3 | 0.0667 | 0.133 | 899 | 30 | 30 | 0.0667 | 0.38 | 0.842 |
| full__aerosol0.2 | 0.0113 | 0.0115 | 0.00324 | 0.0288 | 0.308 | 0.277 | 0.0483 | 0.05 | 0.025 | 1 | 1 | 0.2 | 139 | 30 | 30 | 0 | 0.308 | 0.05 |
| ff_only__aerosol0.2 | 0.209 | 0.453 | 0.317 | 0.0545 | 0.402 | 0.572 | 0.0515 | 0.642 | 0.8 | 0.7 | 0.833 | 0.0667 | 954 | 30 | 29 | 0.1 | 0.396 | 0.655 |
| full__drift0_est0 | 0.0114 | 0.0121 | 0.00329 | 0.0289 | 0.188 | 0.15 | 0.0439 | 0.0833 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.188 | 0.0833 |
| full__drift0_est1 | 0.0113 | 0.0121 | 0.00328 | 0.0283 | 0.188 | 0.15 | 0.0438 | 0.075 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.188 | 0.075 |
| full__drift0.5_est0 | 0.0115 | 0.012 | 0.00331 | 0.0296 | 0.189 | 0.15 | 0.0439 | 0.075 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.189 | 0.075 |
| full__drift0.5_est1 | 0.0113 | 0.012 | 0.00327 | 0.0285 | 0.189 | 0.15 | 0.0441 | 0.075 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.189 | 0.075 |
| full__drift2_est0 | 0.0126 | 0.013 | 0.00346 | 0.0326 | 0.19 | 0.15 | 0.0447 | 0.0667 | 0.1 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.19 | 0.0667 |
| full__drift2_est1 | 0.0114 | 0.0122 | 0.00332 | 0.0316 | 0.191 | 0.151 | 0.0455 | 0.0667 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.191 | 0.0667 |
| full__steps0.5 | 0.0122 | 0.0129 | 0.00344 | 0.03 | 0.189 | 0.154 | 0.0421 | 0.075 | 0.1 | 1 | 1 | 0.567 | 134 | 30 | 30 | 0 | 0.189 | 0.075 |
| ff_only__steps0.5 | 0.216 | 0.465 | 0.365 | 0.0581 | 0.289 | 0.537 | 0.0342 | 0.808 | 0.85 | 0.7 | 0.867 | 0.267 | 899 | 30 | 30 | 0.0667 | 0.289 | 0.808 |
| full__noclip | 0.0114 | 0.012 | 0.0033 | 0.0284 | 0.188 | 0.15 | 0.0432 | 0.0833 | 0.0917 | 1 | 1 | 0.533 | 134 | 30 | 30 | 0 | 0.188 | 0.0833 |
| ff_only__noclip | 0.213 | 0.47 | 0.333 | 0.0548 | 0.292 | 0.528 | 0.0368 | 0.792 | 0.892 | 0.7 | 0.867 | 0.3 | 899 | 30 | 29 | 0.0667 | 0.296 | 0.784 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.00694 (full__cv0.03) to 0.332 (ff_only__cv0.25). Cells with all e_m median relative SE < 25 %: 31 of 34 (full__cv0.03, full__cv0.07, full__cv0.1, full__cv0.15, full__cv0.25, ff_only__cv0.03, ff_only__cv0.07, ff_only__cv0.1, full__gain0, full__gain0.05, full__gain0.15, full__gain0.25, ff_only__gain0, ff_only__gain0.05, ff_only__gain0.15, ff_only__gain0.25, full__slow0x, full__slow2x, ff_only__slow0x, full__aerosol0.2, ff_only__aerosol0.2, full__drift0_est0, full__drift0_est1, full__drift0.5_est0, full__drift0.5_est1, full__drift2_est0, full__drift2_est1, full__steps0.5, ff_only__steps0.5, full__noclip, ff_only__noclip). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__cv0.03, full__cv0.07, full__cv0.1, full__cv0.15, full__cv0.25, full__gain0, full__gain0.05, full__gain0.15, full__slow0x, full__slow2x, ff_only__slow0x, full__drift0_est0, full__drift0_est1, full__drift0.5_est0, full__drift0.5_est1, full__drift2_est0, full__drift2_est1, full__steps0.5, full__noclip.
- state coefficients i_m: worst-machine median relative SE ranged from 0.00709 (full__cv0.03) to 0.778 (ff_only__cv0.25). Cells with all i_m median relative SE < 25 %: 20 of 34 (full__cv0.03, full__cv0.07, full__cv0.1, full__cv0.15, full__cv0.25, full__gain0, full__gain0.05, full__gain0.15, full__gain0.25, full__slow0x, full__slow2x, full__aerosol0.2, full__drift0_est0, full__drift0_est1, full__drift0.5_est0, full__drift0.5_est1, full__drift2_est0, full__drift2_est1, full__steps0.5, full__noclip). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__cv0.03, full__cv0.07, full__cv0.1, full__cv0.15, full__cv0.25, full__gain0, full__gain0.05, full__gain0.15, full__slow0x, full__slow2x, full__drift0_est0, full__drift0_est1, full__drift0.5_est0, full__drift0.5_est1, full__drift2_est0, full__drift2_est1, full__steps0.5, full__noclip.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0417 (full__cv0.03) to 0.925 (full__gain0).

## (g) Tracer (lambda) error (results/tracer.json; figure fig05_tracer)

Varied: Relative SD of the per-regime air-change rate error from tracer decays. Replicates per cell: 100.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__tr0 | 0.0112 | 0.0123 | 0.0032 | 0.0267 | 0.168 | 0.133 | 0.0241 | 0.0925 | 0.135 | 1 | 1 | 0.58 | 123 | 100 | 100 | 0 | 0.168 | 0.0925 |
| full__tr0.1 | 0.0112 | 0.0123 | 0.00322 | 0.0271 | 0.168 | 0.133 | 0.0238 | 0.09 | 0.133 | 1 | 1 | 0.58 | 123 | 100 | 100 | 0 | 0.168 | 0.09 |
| full__tr0.2 | 0.0112 | 0.0123 | 0.00323 | 0.0287 | 0.168 | 0.134 | 0.0225 | 0.0875 | 0.133 | 1 | 1 | 0.58 | 123 | 100 | 100 | 0 | 0.168 | 0.0875 |
| full__tr0.3 | 0.0115 | 0.0124 | 0.00325 | 0.0311 | 0.168 | 0.134 | 0.0203 | 0.0925 | 0.128 | 1 | 1 | 0.58 | 123 | 100 | 100 | 0 | 0.168 | 0.0925 |
| full__tr0.4 | 0.0116 | 0.0124 | 0.00332 | 0.0321 | 0.169 | 0.134 | 0.02 | 0.095 | 0.13 | 1 | 1 | 0.57 | 123 | 100 | 99 | 0 | 0.169 | 0.0934 |
| ff_only__tr0 | 0.196 | 0.411 | 0.273 | 0.052 | 0.267 | 0.53 | 0.0316 | 0.815 | 0.882 | 0.7 | 0.95 | 0.31 | 1.26e+03 | 100 | 100 | 0.01 | 0.267 | 0.815 |
| ff_only__tr0.1 | 0.196 | 0.421 | 0.288 | 0.052 | 0.278 | 0.53 | 0.0206 | 0.787 | 0.87 | 0.7 | 0.91 | 0.26 | 1.26e+03 | 100 | 99 | 0.02 | 0.279 | 0.793 |
| ff_only__tr0.2 | 0.199 | 0.434 | 0.312 | 0.0535 | 0.315 | 0.548 | 0.0332 | 0.742 | 0.863 | 0.7 | 0.89 | 0.18 | 1.26e+03 | 100 | 97 | 0.06 | 0.307 | 0.753 |
| ff_only__tr0.3 | 0.216 | 0.448 | 0.396 | 0.0555 | 0.379 | 0.585 | 0.0648 | 0.665 | 0.85 | 0.6 | 0.78 | 0.15 | 1.26e+03 | 100 | 97 | 0.14 | 0.372 | 0.67 |
| ff_only__tr0.4 | 0.229 | 0.461 | 0.476 | 0.0578 | 0.444 | 0.653 | 0.0935 | 0.622 | 0.843 | 0.6 | 0.63 | 0.11 | 1.26e+03 | 100 | 93 | 0.21 | 0.432 | 0.637 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0112 (full__tr0) to 0.229 (ff_only__tr0.4). Cells with all e_m median relative SE < 25 %: 10 of 10 (full__tr0, full__tr0.1, full__tr0.2, full__tr0.3, full__tr0.4, ff_only__tr0, ff_only__tr0.1, ff_only__tr0.2, ff_only__tr0.3, ff_only__tr0.4). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__tr0, full__tr0.1, full__tr0.2, full__tr0.3, full__tr0.4.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0123 (full__tr0.1) to 0.461 (ff_only__tr0.4). Cells with all i_m median relative SE < 25 %: 5 of 10 (full__tr0, full__tr0.1, full__tr0.2, full__tr0.3, full__tr0.4). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__tr0, full__tr0.1, full__tr0.2, full__tr0.3, full__tr0.4.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0875 (full__tr0.2) to 0.815 (ff_only__tr0).

## (h) Interzonal airflow beta and NF volume (results/beta.json; figure fig08_beta)

Varied: NF-FF interzonal airflow beta; heterogeneous per-machine beta (CV 0.3) fitted with a common beta or with per-machine betas. Replicates per cell: 30.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__beta0.5 | 0.0128 | 0.0158 | 0.00404 | 0.0538 | 0.159 | 0.154 | 0.065 | 0.167 | 0.142 | 1 | 1 | 0.667 | 330 | 30 | 28 | 0 | 0.161 | 0.161 |
| full__beta1.5 | 0.0107 | 0.0128 | 0.00271 | 0.0327 | 0.168 | 0.148 | 0.0707 | 0.125 | 0.142 | 1 | 1 | 0.667 | 169 | 30 | 30 | 0 | 0.168 | 0.125 |
| full__beta3.5 | 0.0109 | 0.0127 | 0.00344 | 0.0285 | 0.183 | 0.144 | 0.0754 | 0.125 | 0.15 | 1 | 1 | 0.633 | 134 | 30 | 30 | 0 | 0.183 | 0.125 |
| full__beta8 | 0.0141 | 0.0139 | 0.00775 | 0.0289 | 0.197 | 0.155 | 0.0853 | 0.117 | 0.158 | 1 | 1 | 0.5 | 159 | 30 | 30 | 0 | 0.197 | 0.117 |
| full__beta19 | 0.0264 | 0.0243 | 0.0225 | 0.0391 | 0.242 | 0.185 | 0.105 | 0.167 | 0.208 | 1 | 1 | 0.367 | 162 | 30 | 30 | 0 | 0.242 | 0.167 |
| ff_only__beta0.5 | 0.239 | 0.64 | 0.124 | 0.0712 | 0.383 | 0.888 | 0.0768 | 0.708 | 0.85 | 0.7 | 0.567 | 0.267 | 2.03e+03 | 30 | 30 | 0 | 0.383 | 0.708 |
| ff_only__beta1.5 | 0.206 | 0.472 | 0.215 | 0.0622 | 0.331 | 0.612 | 0.0782 | 0.7 | 0.808 | 0.7 | 0.8 | 0.3 | 1.30e+03 | 30 | 30 | 0 | 0.331 | 0.7 |
| ff_only__beta3.5 | 0.2 | 0.424 | 0.381 | 0.0604 | 0.325 | 0.541 | 0.0878 | 0.717 | 0.817 | 0.7 | 0.867 | 0.3 | 1.14e+03 | 30 | 29 | 0.1 | 0.328 | 0.707 |
| ff_only__beta8 | 0.2 | 0.42 | 0.721 | 0.0583 | 0.327 | 0.538 | 0.0939 | 0.683 | 0.825 | 0.7 | 0.9 | 0.267 | 2.24e+03 | 30 | 30 | 0.167 | 0.327 | 0.683 |
| ff_only__beta19 | 0.199 | 0.415 | 2.63 | 0.0575 | 0.33 | 0.548 | 0.0977 | 0.667 | 0.817 | 0.7 | 0.9 | 0.233 | 1.00e+04 | 30 | 25 | 0.367 | 0.331 | 0.71 |
| full__vnf0.25x | 0.0115 | 0.0122 | 0.00573 | 0.0274 | 0.17 | 0.152 | 0.0759 | 0.133 | 0.183 | 1 | 1 | 0.633 | 240 | 30 | 30 | 0 | 0.17 | 0.133 |
| full__vnf4x | 0.0136 | 0.0171 | 0.00424 | 0.0291 | 0.182 | 0.152 | 0.0804 | 0.108 | 0.142 | 1 | 1 | 0.633 | 209 | 30 | 30 | 0 | 0.182 | 0.108 |
| ff_only__vnf0.25x | 0.199 | 0.415 | 1.49 | 0.0576 | 0.327 | 0.546 | 0.0962 | 0.675 | 0.808 | 0.7 | 0.9 | 0.267 | 5.73e+03 | 30 | 26 | 0.3 | 0.339 | 0.663 |
| ff_only__vnf4x | 0.219 | 0.537 | 0.157 | 0.0654 | 0.35 | 0.721 | 0.0743 | 0.708 | 0.817 | 0.7 | 0.7 | 0.267 | 1.55e+03 | 30 | 30 | 0 | 0.35 | 0.708 |
| full__betacv0.3_common | 0.0121 | 0.0129 | 0.00549 | 0.0303 | 0.392 | 0.245 | 0.108 | 0.0667 | 0.0833 | 1 | 1 | 0.1 | 126 | 30 | 30 | 0 | 0.392 | 0.0667 |
| full__betacv0.3_permachine | 0.0142 | 0.013 | n/a | 0.0285 | 0.145 | 0.129 | 0.0602 | 0.142 | 0.225 | 1 | 1 | 0.667 | 74.4 | 30 | 30 | n/a | 0.145 | 0.142 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0107 (full__beta1.5) to 0.239 (ff_only__beta0.5). Cells with all e_m median relative SE < 25 %: 16 of 16 (full__beta0.5, full__beta1.5, full__beta3.5, full__beta8, full__beta19, ff_only__beta0.5, ff_only__beta1.5, ff_only__beta3.5, ff_only__beta8, ff_only__beta19, full__vnf0.25x, full__vnf4x, ff_only__vnf0.25x, ff_only__vnf4x, full__betacv0.3_common, full__betacv0.3_permachine). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__beta0.5, full__beta1.5, full__beta3.5, full__beta8, full__beta19, full__vnf0.25x, full__vnf4x, full__betacv0.3_permachine.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0122 (full__vnf0.25x) to 0.64 (ff_only__beta0.5). Cells with all i_m median relative SE < 25 %: 9 of 16 (full__beta0.5, full__beta1.5, full__beta3.5, full__beta8, full__beta19, full__vnf0.25x, full__vnf4x, full__betacv0.3_common, full__betacv0.3_permachine). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__beta0.5, full__beta1.5, full__beta3.5, full__beta8, full__beta19, full__vnf0.25x, full__vnf4x, full__betacv0.3_common, full__betacv0.3_permachine.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0667 (full__betacv0.3_common) to 0.717 (ff_only__beta3.5).

## (i) Species and k_loss handling (results/species.json; figure fig10_species)

Varied: CO2-like species with NDIR-style error model (ppm; datasheet-level design assumption; emission numbers read as ppm*m3/min), a conservative species with the PM error model (isolates k), and PM-like species with k known, estimated, or assumed at a wrong value. Replicates per cell: 30.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__co2_ndir_kknown | 0.0128 | 0.0139 | 0.00745 | n/a | 0.0665 | 0.0471 | 0.0176 | 0.292 | 0.45 | 1 | 1 | 1 | 154 | 30 | 30 | 0 | 0.0665 | 0.292 |
| full__co2_ndir_kest | 0.0108 | 0.0138 | 0.00592 | n/a | 0.0451 | 0.0365 | 0.0174 | 0.308 | 0.425 | 1 | 1 | 1 | 905 | 30 | 24 | 0 | 0.0434 | 0.312 |
| full__conservative_pmnoise_kknown | 0.0179 | 0.0136 | 0.00898 | n/a | 0.187 | 0.145 | 0.0499 | 0.133 | 0.108 | 1 | 1 | 0.5 | 136 | 30 | 30 | 0 | 0.187 | 0.133 |
| full__pm0.5_kknown | 0.0134 | 0.0123 | 0.00495 | n/a | 0.178 | 0.139 | 0.0388 | 0.108 | 0.133 | 1 | 1 | 0.467 | 131 | 30 | 30 | 0 | 0.178 | 0.108 |
| full__pm0.5_kest | 0.0111 | 0.0124 | 0.00318 | 0.028 | 0.181 | 0.141 | 0.0449 | 0.0833 | 0.142 | 1 | 1 | 0.433 | 135 | 30 | 30 | 0 | 0.181 | 0.0833 |
| full__pm0.1_kest | 0.0121 | 0.0132 | 0.00403 | 0.0975 | 0.182 | 0.145 | 0.0477 | 0.0833 | 0.142 | 1 | 1 | 0.5 | 756 | 30 | 25 | 0 | 0.188 | 0.07 |
| full__pm1.0_kest | 0.0108 | 0.012 | 0.00298 | 0.0203 | 0.179 | 0.141 | 0.0458 | 0.0833 | 0.133 | 1 | 1 | 0.433 | 131 | 30 | 30 | 0 | 0.179 | 0.0833 |
| full__pm0.5_kassumed0.25 | 0.0181 | 0.0126 | 0.00951 | n/a | 0.198 | 0.146 | 0.107 | 0.133 | 0.117 | 1 | 1 | 0.4 | 132 | 30 | 30 | 0 | 0.198 | 0.133 |
| ff_only__co2_ndir_kknown | 0.573 | 1.52 | 1.07 | n/a | 0.726 | 1.72 | 0.352 | 0.867 | 0.833 | 0 | 0 | 0.0333 | 741 | 30 | 30 | 0.167 | 0.726 | 0.867 |
| ff_only__co2_ndir_kest | 0.567 | 1.5 | 0.733 | n/a | 0.673 | 1.69 | 0.309 | 0.9 | 0.883 | 0 | 0 | 0.0333 | 2.13e+06 | 30 | 23 | 0.0667 | 0.647 | 0.924 |
| ff_only__conservative_pmnoise_kknown | 0.345 | 0.65 | 0.376 | n/a | 0.525 | 0.986 | 0.107 | 0.775 | 0.792 | 0.222 | 0.233 | 0.0667 | 407 | 30 | 30 | 0.167 | 0.525 | 0.775 |
| ff_only__pm0.5_kknown | 0.239 | 0.493 | 0.238 | n/a | 0.413 | 0.656 | 0.0501 | 0.7 | 0.733 | 0.667 | 0.5 | 0.133 | 245 | 30 | 30 | 0.1 | 0.413 | 0.7 |
| ff_only__pm0.5_kest | 0.235 | 0.452 | 0.259 | 0.0541 | 0.408 | 0.461 | 0.0309 | 0.675 | 0.875 | 0.6 | 0.667 | 0.133 | 556 | 30 | 30 | 0.0333 | 0.408 | 0.675 |
| ff_only__pm0.1_kest | 0.264 | 0.528 | 0.275 | 0.148 | 0.436 | 0.619 | 0.0468 | 0.658 | 0.842 | 0.5 | 0.467 | 0.0333 | 293 | 30 | 26 | 0.0333 | 0.444 | 0.635 |
| ff_only__pm1.0_kest | 0.208 | 0.404 | 0.232 | 0.0436 | 0.383 | 0.427 | 0.0402 | 0.683 | 0.892 | 0.8 | 0.8 | 0.233 | 779 | 30 | 30 | 0 | 0.383 | 0.683 |
| ff_only__pm0.5_kassumed0.25 | 0.248 | 0.466 | 20.3 | n/a | 0.422 | 0.655 | 0.192 | 0.692 | 0.85 | 0.556 | 0.567 | 0 | 315 | 30 | 30 | 0.667 | 0.422 | 0.692 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0108 (full__pm1.0_kest) to 0.573 (ff_only__co2_ndir_kknown). Cells with all e_m median relative SE < 25 %: 12 of 16 (full__co2_ndir_kknown, full__co2_ndir_kest, full__conservative_pmnoise_kknown, full__pm0.5_kknown, full__pm0.5_kest, full__pm0.1_kest, full__pm1.0_kest, full__pm0.5_kassumed0.25, ff_only__pm0.5_kknown, ff_only__pm0.5_kest, ff_only__pm1.0_kest, ff_only__pm0.5_kassumed0.25). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__co2_ndir_kknown, full__co2_ndir_kest, full__conservative_pmnoise_kknown, full__pm0.5_kknown, full__pm0.5_kest, full__pm0.1_kest, full__pm1.0_kest, full__pm0.5_kassumed0.25.
- state coefficients i_m: worst-machine median relative SE ranged from 0.012 (full__pm1.0_kest) to 1.52 (ff_only__co2_ndir_kknown). Cells with all i_m median relative SE < 25 %: 8 of 16 (full__co2_ndir_kknown, full__co2_ndir_kest, full__conservative_pmnoise_kknown, full__pm0.5_kknown, full__pm0.5_kest, full__pm0.1_kest, full__pm1.0_kest, full__pm0.5_kassumed0.25). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__co2_ndir_kknown, full__co2_ndir_kest, full__conservative_pmnoise_kknown, full__pm0.5_kknown, full__pm0.5_kest, full__pm0.1_kest, full__pm1.0_kest, full__pm0.5_kassumed0.25.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0833 (full__pm0.5_kest) to 0.9 (ff_only__co2_ndir_kest).

## (l) Number of machines (results/machines.json; figure fig06_machines)

Varied: Number of machines M (first M entries of the machine table). Replicates per cell: 100.

| cell | max med. relSE e | max med. relSE i | med. relSE beta | med. relSE k | max relRMSE e | max relRMSE i | max abs relbias e | mean cov95 e | mean cov95 i | frac params relSE<25% | reps all e relSE<25% | reps all e err<25% | FIM cond | n | n conv | frac beta at upper bound | conv-only max relRMSE e | conv-only mean cov95 e |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| full__M2 | 0.0107 | 0.0104 | 0.0037 | 0.0397 | 0.149 | 0.132 | 0.00458 | 0.14 | 0.13 | 1 | 1 | 0.82 | 88.7 | 100 | 100 | 0 | 0.149 | 0.14 |
| full__M3 | 0.0108 | 0.0121 | 0.00356 | 0.0331 | 0.158 | 0.13 | 0.00605 | 0.11 | 0.117 | 1 | 1 | 0.66 | 113 | 100 | 100 | 0 | 0.158 | 0.11 |
| full__M4 | 0.0109 | 0.0123 | 0.00322 | 0.0307 | 0.171 | 0.131 | 0.00981 | 0.113 | 0.133 | 1 | 1 | 0.59 | 124 | 100 | 100 | 0 | 0.171 | 0.113 |
| full__M6 | 0.0115 | 0.0129 | 0.00317 | 0.0266 | 0.197 | 0.16 | 0.0241 | 0.1 | 0.125 | 1 | 1 | 0.37 | 179 | 100 | 100 | 0 | 0.197 | 0.1 |
| full__M8 | 0.0149 | 0.0132 | 0.00334 | 0.0235 | 0.223 | 0.16 | 0.0273 | 0.0875 | 0.139 | 1 | 1 | 0.18 | 234 | 100 | 100 | 0 | 0.223 | 0.0875 |
| ff_only__M2 | 0.135 | 0.234 | 0.423 | 0.0772 | 0.253 | 0.335 | 0.00605 | 0.64 | 0.82 | 0.833 | 1 | 0.46 | 1.35e+03 | 100 | 97 | 0.08 | 0.249 | 0.649 |
| ff_only__M3 | 0.181 | 0.38 | 0.321 | 0.0641 | 0.322 | 0.481 | 0.038 | 0.677 | 0.867 | 0.625 | 0.92 | 0.24 | 517 | 100 | 97 | 0.04 | 0.319 | 0.677 |
| ff_only__M4 | 0.206 | 0.436 | 0.298 | 0.0536 | 0.373 | 0.585 | 0.025 | 0.723 | 0.858 | 0.7 | 0.88 | 0.2 | 1.12e+03 | 100 | 98 | 0.04 | 0.354 | 0.73 |
| ff_only__M6 | 0.279 | 0.528 | 0.216 | 0.0445 | 0.447 | 0.668 | 0.0356 | 0.767 | 0.893 | 0.571 | 0.2 | 0.04 | 876 | 100 | 100 | 0.06 | 0.447 | 0.767 |
| ff_only__M8 | 0.331 | 0.614 | 0.221 | 0.0384 | 0.538 | 0.694 | 0.0655 | 0.784 | 0.899 | 0.333 | 0.03 | 0 | 2.61e+03 | 100 | 100 | 0.07 | 0.538 | 0.784 |

- power coefficients e_m: worst-machine median relative SE ranged from 0.0107 (full__M2) to 0.331 (ff_only__M8). Cells with all e_m median relative SE < 25 %: 8 of 10 (full__M2, full__M3, full__M4, full__M6, full__M8, ff_only__M2, ff_only__M3, ff_only__M4). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__M2, full__M3, full__M4, full__M6, full__M8.
- state coefficients i_m: worst-machine median relative SE ranged from 0.0104 (full__M2) to 0.614 (ff_only__M8). Cells with all i_m median relative SE < 25 %: 6 of 10 (full__M2, full__M3, full__M4, full__M6, full__M8, ff_only__M2). Of these, cells whose worst-machine relative RMSE (bias included) was also < 25 %: full__M2, full__M3, full__M4, full__M6, full__M8.
- Mean nominal 95 % CI coverage of e_m ranged from 0.0875 (full__M8) to 0.784 (ff_only__M8).

## (j) Model discrimination (results/discrimination.json; figure fig11_discrimination)

Varied: Model discrimination: power-only, state-only, count-only and power+state models fitted to data from each truth generator; selection by BIC, AIC and held-out error (last 25 % of days, nuisance re-fitted). Replicates per cell: 30.

| cell | correct model | BIC acc. | AIC acc. | held-out acc. | BIC choices | held-out choices | median held-out RMSE power / state / count / power_state |
|---|---|---|---|---|---|---|---|
| full__truth_power | power | 1 | 0.367 | 0.533 | {'power': 30, 'state': 0, 'count': 0, 'power_state': 0} | {'power': 16, 'state': 0, 'count': 0, 'power_state': 14} | 11.2 / 43.1 / 48.1 / 11.2 |
| full__truth_state | state | 0.133 | 0.0667 | 0.8 | {'power': 0, 'state': 4, 'count': 0, 'power_state': 26} | {'power': 0, 'state': 24, 'count': 0, 'power_state': 6} | 41.5 / 12.3 / 58.1 / 12.3 |
| full__truth_count | count | 1 | 1 | 1 | {'power': 0, 'state': 0, 'count': 30, 'power_state': 0} | {'power': 0, 'state': 0, 'count': 30, 'power_state': 0} | 120 / 133 / 17.8 / 120 |
| full__truth_mixed | power_state | 1 | 1 | 1 | {'power': 0, 'state': 0, 'count': 0, 'power_state': 30} | {'power': 0, 'state': 0, 'count': 0, 'power_state': 30} | 21.7 / 24 / 48.8 / 11.4 |
| ff_only__truth_power | power | 0.933 | 0.367 | 0.6 | {'power': 28, 'state': 0, 'count': 0, 'power_state': 2} | {'power': 18, 'state': 0, 'count': 0, 'power_state': 12} | 2.52 / 2.83 / 2.91 / 2.53 |
| ff_only__truth_state | state | 0.967 | 0.333 | 0.7 | {'power': 0, 'state': 29, 'count': 0, 'power_state': 1} | {'power': 0, 'state': 21, 'count': 0, 'power_state': 9} | 3.07 / 2.65 / 3.64 / 2.67 |
| ff_only__truth_count | count | 1 | 1 | 1 | {'power': 0, 'state': 0, 'count': 30, 'power_state': 0} | {'power': 0, 'state': 0, 'count': 30, 'power_state': 0} | 2.93 / 3.56 / 2.56 / 2.91 |
| ff_only__truth_mixed | power_state | 0.967 | 1 | 0.933 | {'power': 0, 'state': 1, 'count': 0, 'power_state': 29} | {'power': 1, 'state': 1, 'count': 0, 'power_state': 28} | 2.64 / 2.74 / 3.08 / 2.58 |

## (k) Profile likelihoods (results/profiles.json; figure fig12_profiles)

Profile likelihood (deviance = n log(RSS/RSS_min)) for e1, i1, e2, beta and k on one seeded dataset per cell; 95 % threshold chi2_1 = 3.84.

- full__realistic: e1: 95 % profile interval narrower than the grid spacing (only the estimate 30.9 inside) (true 30; closed within the scanned range 15.5-46.4); i1: 95 % profile interval narrower than the grid spacing (only the estimate 201 inside) (true 200; closed within the scanned range 100-301); e2: 95 % profile interval [13, 13.4] (true 20; closed within the scanned range 6.6-19.8); beta: profile set within deviance 3.84 spans narrower than the grid spacing (only the estimate 3.51 inside) m3/min (closed on grid 0.5-100); k: set within 3.84 spans narrower than the grid spacing (only the estimate 0.483 inside) /h on grid 0-1.5
- ff_only__realistic: e1: 95 % profile interval [40.8, 56.5] (true 30; closed within the scanned range 9.4-87.9); i1: 95 % profile interval [-19.1, 199] (true 200; closed within the scanned range -274-453); e2: 95 % profile interval [20.9, 30.1] (true 20; closed within the scanned range 2.59-48.4); beta: profile set within deviance 3.84 spans [2.45, 6.19] m3/min (closed on grid 0.5-100); k: set within 3.84 spans narrower than the grid spacing (only the estimate 0.455 inside) /h on grid 0-1.5
- ff_only__sync_exc0: e1: 95 % profile interval [27.2, 42.5] (true 30; closed within the scanned range -3.42-73.1); i1: 95 % profile interval [24.6, 988] (true 200; closed within the scanned range -1.04e+03-2.00e+03); e2: 95 % profile interval [24.1, 31.9] (true 20; closed within the scanned range 8.53-47.4); beta: profile set within deviance 3.84 spans [3.19, 17.9] m3/min (closed on grid 0.5-100); k: set within 3.84 spans narrower than the grid spacing (only the estimate 0.449 inside) /h on grid 0-1.5
- ff_only__sync_exc8: e1: 95 % profile interval [21.9, 36.9] (true 30; closed within the scanned range -15.7-74.5); i1: 95 % profile interval [63.4, 343] (true 200; closed within the scanned range -396-802); e2: 95 % profile interval [11.6, 20.6] (true 20; closed within the scanned range -6.48-38.7); beta: profile set within deviance 3.84 spans [1.88, 3.65] m3/min (closed on grid 0.5-100); k: set within 3.84 spans narrower than the grid spacing (only the estimate 0.458 inside) /h on grid 0-1.5

## v1 versus v2 (results/v1_vs_v2.json)

v1 = archived results_v1/ (start selection instead of multistart, truth-derived beta_ff start, profiles from a different estimate.py); v2 = this run. Same seeds, so replicate r is the same dataset in both. Paired-bootstrap SE of the difference (binomial SE for BIC accuracy); |z| > 3 counted as larger than Monte Carlo error.

| experiment | cell | metric | v1 | v2 | v2 - v1 | SE of difference | z | beyond MC error |
|---|---|---|---|---|---|---|---|---|
| nodes | full | max_rel_rmse_e | 0.178 | 0.178 | 2.10e-08 | 3.44e-07 | 0.061 | False |
| nodes | full | mean_coverage_e | 0.06 | 0.06 | 0 | 0 | 0 | False |
| nodes | full | max_median_rel_se_e | 0.011 | 0.011 | 5.60e-12 | 5.46e-08 | 1.03e-04 | False |
| sensor | full__gain0 | max_rel_rmse_e | 0.0149 | 0.0149 | -1.02e-07 | 2.07e-07 | -0.493 | False |
| sensor | full__gain0.15 | max_rel_rmse_e | 0.188 | 0.188 | 5.29e-07 | 3.27e-07 | 1.62 | False |
| sensor | full__gain0.25 | max_rel_rmse_e | 0.308 | 0.308 | 1.11e-06 | 5.14e-07 | 2.16 | False |
| sensor | full__gain0 | mean_coverage_e | 0.925 | 0.925 | 0 | 0 | 0 | False |
| sensor | full__gain0.15 | mean_coverage_e | 0.075 | 0.075 | 0 | 0 | 0 | False |
| nodes | ff_only | max_median_rel_se_e | 0.203 | 0.203 | 1.27e-05 | 2.02e-04 | 0.0626 | False |
| nodes | ff_only | max_median_rel_se_i | 0.435 | 0.435 | -4.10e-04 | 3.34e-04 | -1.23 | False |
| excitation | ff_only__sync_exc0 | max_median_rel_se_i | 1.81 | 1.81 | 0.00372 | 0.02 | 0.186 | False |
| excitation | ff_only__sync_exc16 | max_median_rel_se_i | 0.517 | 0.517 | -7.75e-05 | 7.92e-05 | -0.978 | False |
| excitation | ff_only__sync_exc0 | max_median_rel_se_e | 0.222 | 0.221 | -0.00102 | 0.00143 | -0.714 | False |
| excitation | ff_only__sync_exc16 | max_median_rel_se_e | 0.216 | 0.216 | 2.14e-05 | 1.34e-04 | 0.16 | False |
| beta | full__betacv0.3_common | max_rel_rmse_e | 0.392 | 0.392 | -1.97e-06 | 2.48e-06 | -0.794 | False |
| beta | full__betacv0.3_permachine | max_rel_rmse_e | 0.145 | 0.145 | 9.60e-06 | 7.45e-06 | 1.29 | False |
| discrimination | full__truth_state | BIC selection accuracy | 0.133 | 0.133 | 0 | 0.0878 | 0 | False |
| discrimination | full__truth_power | BIC selection accuracy | 1 | 1 | 0 | 8.16e-06 | 0 | False |
| discrimination | ff_only__truth_state | BIC selection accuracy | 0.967 | 0.967 | 0 | 0.0463 | 0 | False |

Screen of all Monte Carlo cells (worst-machine median relSE and relRMSE of e_m and i_m): 0 of 512 comparisons had |z| > 3.

## Design rules (conditions under which per-machine attribution was or was not identifiable here)

Criteria as defined under Conventions (precision: worst-machine median relSE < 25%; accuracy: worst-machine relRMSE < 25%). Each rule holds only for the simulated settings; all other factors at their defaults unless stated.

- Network (results/nodes.json):
  - e_m precision met: ff_only, ff_nf1, ff_nf2_hi, ff_nf2_lo, full, nf_all, grid_ff4, grid_ff1_nfall; not met: nf2, grid_ff1; precision and accuracy met: full, nf_all, grid_ff1_nfall.
  - i_m precision met: full, nf_all, grid_ff4, grid_ff1_nfall; not met: ff_only, ff_nf1, ff_nf2_hi, ff_nf2_lo, nf2, grid_ff1; precision and accuracy met: full, nf_all, grid_ff1_nfall.
- planned off events per machine-week (strictly synchronous base schedule) (results/excitation.json):
  - full, e_m: precision criterion met at planned off events per machine-week (strictly synchronous base schedule) = 0, 1, 2, 4, 8, 16; precision and accuracy criteria met at 0, 1, 2, 4, 8, 16 (levels tested: 0, 1, 2, 4, 8, 16).
  - full, i_m: precision criterion met at planned off events per machine-week (strictly synchronous base schedule) = 0, 1, 2, 4, 8, 16; precision and accuracy criteria met at 0, 1, 2, 4, 8, 16 (levels tested: 0, 1, 2, 4, 8, 16).
  - ff_only, e_m: precision criterion met at planned off events per machine-week (strictly synchronous base schedule) = 0, 1, 2, 4, 8, 16; precision and accuracy criteria met at no level tested (levels tested: 0, 1, 2, 4, 8, 16).
  - ff_only, i_m: precision criterion met at planned off events per machine-week (strictly synchronous base schedule) = no level tested; precision and accuracy criteria met at no level tested (levels tested: 0, 1, 2, 4, 8, 16).
- duration (results/duration.json):
  - full, e_m: precision criterion met at duration = 1, 2, 4, 8, 12 weeks; precision and accuracy criteria met at 1, 2, 4, 8, 12 weeks (levels tested: 1, 2, 4, 8, 12).
  - full, i_m: precision criterion met at duration = 1, 2, 4, 8, 12 weeks; precision and accuracy criteria met at 1, 2, 4, 8, 12 weeks (levels tested: 1, 2, 4, 8, 12).
  - ff_only, e_m: precision criterion met at duration = 4, 8, 12 weeks; precision and accuracy criteria met at no level tested weeks (levels tested: 1, 2, 4, 8, 12).
  - ff_only, i_m: precision criterion met at duration = no level tested weeks; precision and accuracy criteria met at no level tested weeks (levels tested: 1, 2, 4, 8, 12).
- tracer error SD (results/tracer.json):
  - full, e_m: precision criterion met at tracer error SD = 0, 0.1, 0.2, 0.3, 0.4; precision and accuracy criteria met at 0, 0.1, 0.2, 0.3, 0.4 (levels tested: 0, 0.1, 0.2, 0.3, 0.4).
  - full, i_m: precision criterion met at tracer error SD = 0, 0.1, 0.2, 0.3, 0.4; precision and accuracy criteria met at 0, 0.1, 0.2, 0.3, 0.4 (levels tested: 0, 0.1, 0.2, 0.3, 0.4).
  - ff_only, e_m: precision criterion met at tracer error SD = 0, 0.1, 0.2, 0.3, 0.4; precision and accuracy criteria met at no level tested (levels tested: 0, 0.1, 0.2, 0.3, 0.4).
  - ff_only, i_m: precision criterion met at tracer error SD = no level tested; precision and accuracy criteria met at no level tested (levels tested: 0, 0.1, 0.2, 0.3, 0.4).
- M (results/machines.json):
  - full, e_m: precision criterion met at M = 2, 3, 4, 6, 8; precision and accuracy criteria met at 2, 3, 4, 6, 8 (levels tested: 2, 3, 4, 6, 8).
  - full, i_m: precision criterion met at M = 2, 3, 4, 6, 8; precision and accuracy criteria met at 2, 3, 4, 6, 8 (levels tested: 2, 3, 4, 6, 8).
  - ff_only, e_m: precision criterion met at M = 2, 3, 4; precision and accuracy criteria met at no level tested (levels tested: 2, 3, 4, 6, 8).
  - ff_only, i_m: precision criterion met at M = 2; precision and accuracy criteria met at no level tested (levels tested: 2, 3, 4, 6, 8).
- beta (results/beta.json):
  - full, e_m: precision criterion met at beta = 0.5, 1.5, 3.5, 8, 19 m3/min; precision and accuracy criteria met at 0.5, 1.5, 3.5, 8, 19 m3/min (levels tested: 0.5, 1.5, 3.5, 8, 19).
  - full, i_m: precision criterion met at beta = 0.5, 1.5, 3.5, 8, 19 m3/min; precision and accuracy criteria met at 0.5, 1.5, 3.5, 8, 19 m3/min (levels tested: 0.5, 1.5, 3.5, 8, 19).
  - ff_only, e_m: precision criterion met at beta = 0.5, 1.5, 3.5, 8, 19 m3/min; precision and accuracy criteria met at no level tested m3/min (levels tested: 0.5, 1.5, 3.5, 8, 19).
  - ff_only, i_m: precision criterion met at beta = no level tested m3/min; precision and accuracy criteria met at no level tested m3/min (levels tested: 0.5, 1.5, 3.5, 8, 19).
- noise CV (results/sensor.json):
  - full, e_m: precision criterion met at noise CV = 0.03, 0.07, 0.1, 0.15, 0.25; precision and accuracy criteria met at 0.03, 0.07, 0.1, 0.15, 0.25 (levels tested: 0.03, 0.07, 0.1, 0.15, 0.25).
  - full, i_m: precision criterion met at noise CV = 0.03, 0.07, 0.1, 0.15, 0.25; precision and accuracy criteria met at 0.03, 0.07, 0.1, 0.15, 0.25 (levels tested: 0.03, 0.07, 0.1, 0.15, 0.25).
  - ff_only, e_m: precision criterion met at noise CV = 0.03, 0.07, 0.1; precision and accuracy criteria met at no level tested (levels tested: 0.03, 0.07, 0.1, 0.15, 0.25).
  - ff_only, i_m: precision criterion met at noise CV = no level tested; precision and accuracy criteria met at no level tested (levels tested: 0.03, 0.07, 0.1, 0.15, 0.25).
- gain error SD (results/sensor.json):
  - full, e_m: precision criterion met at gain error SD = 0, 0.05, 0.15, 0.25; precision and accuracy criteria met at 0, 0.05, 0.15 (levels tested: 0, 0.05, 0.15, 0.25).
  - full, i_m: precision criterion met at gain error SD = 0, 0.05, 0.15, 0.25; precision and accuracy criteria met at 0, 0.05, 0.15 (levels tested: 0, 0.05, 0.15, 0.25).
  - ff_only, e_m: precision criterion met at gain error SD = 0, 0.05, 0.15, 0.25; precision and accuracy criteria met at no level tested (levels tested: 0, 0.05, 0.15, 0.25).
  - ff_only, i_m: precision criterion met at gain error SD = no level tested; precision and accuracy criteria met at no level tested (levels tested: 0, 0.05, 0.15, 0.25).
- logging interval (results/logging.json):
  - full, e_m: precision criterion met at logging interval = 1, 5 min; precision and accuracy criteria met at 1, 5 min (levels tested: 1, 5).
  - full, i_m: precision criterion met at logging interval = 1, 5 min; precision and accuracy criteria met at 1, 5 min (levels tested: 1, 5).
  - ff_only, e_m: precision criterion met at logging interval = 1, 5 min; precision and accuracy criteria met at no level tested min (levels tested: 1, 5).
  - ff_only, i_m: precision criterion met at logging interval = no level tested min; precision and accuracy criteria met at no level tested min (levels tested: 1, 5).
- Other schedules (results/excitation.json): full__realistic_exc0: e precision met, i precision met; full__realistic_exc4: e precision met, i precision met; full__staggered_exc0: e precision met, i precision met; ff_only__realistic_exc0: e precision met, i precision not met; ff_only__realistic_exc4: e precision met, i precision not met; ff_only__staggered_exc0: e precision met, i precision not met
- Species / k handling (results/species.json): full__co2_ndir_kknown: e precision met, accuracy met; full__co2_ndir_kest: e precision met, accuracy met; full__conservative_pmnoise_kknown: e precision met, accuracy met; full__pm0.5_kknown: e precision met, accuracy met; full__pm0.5_kest: e precision met, accuracy met; full__pm0.1_kest: e precision met, accuracy met; full__pm1.0_kest: e precision met, accuracy met; full__pm0.5_kassumed0.25: e precision met, accuracy met; ff_only__co2_ndir_kknown: e precision not met, accuracy not met; ff_only__co2_ndir_kest: e precision not met, accuracy not met; ff_only__conservative_pmnoise_kknown: e precision not met, accuracy not met; ff_only__pm0.5_kknown: e precision met, accuracy not met; ff_only__pm0.5_kest: e precision met, accuracy not met; ff_only__pm0.1_kest: e precision not met, accuracy not met; ff_only__pm1.0_kest: e precision met, accuracy not met; ff_only__pm0.5_kassumed0.25: e precision met, accuracy not met
- Model discrimination (results/discrimination.json): BIC selection accuracy full__truth_power 1; full__truth_state 0.133; full__truth_count 1; full__truth_mixed 1; ff_only__truth_power 0.933; ff_only__truth_state 0.967; ff_only__truth_count 1; ff_only__truth_mixed 0.967.

## Assumptions and what the simulator does not capture

- Each zone is perfectly mixed. Real near fields have gradients within the zone, and the NF node's position relative to the source matters; the simulator has one concentration per NF zone.
- Air-change rate lambda is uniform over the hall and takes one of four regime values set by door and extractor state; spatially varying ventilation, short-circuiting and directional flows are absent. Tracer error is modelled as an independent relative error per regime.
- Interzonal exchange beta is constant in time (except the per-machine heterogeneity cells); in reality it depends on local air speed, which changes with machine fans, doors and extractor operation.
- Sensor response is linear in mass concentration (gain x concentration) with no cross-sensitivity, no saturation and no size-dependent or humidity-dependent non-linear response; humidity is represented only by a slow hall-wide multiplicative modulation. Aerosol-type dependence is represented only by a constant per-machine response factor (aerosol0.2 cells).
- Emission is exactly linear in power, state and part count, with one constant coefficient per machine and term; emission factors do not change with material, tool wear or process step.
- Loss rate k_loss is first order and identical in all zones; for PM2.5 mass a single first-order coefficient is a simplification.
- Background enters only with supply air, uniformly, as a slow random walk; there are no other unmetered indoor sources (forklifts, cleaning, adjacent halls).
- Power, state and production counts are known exactly at 1-min resolution and are time-aligned with the sensors (no clock offsets, no metering error).
- Design assumptions without a literature source (marked in code/config.py): hall volume 3000 m3, FF cell exchange 60 m3/min (grid variant), background step 0.3 ug/m3 per h, quantisation 1 ug/m3, NF volumes, drift rates, step offsets, slow error amplitudes and time constant, emission factors, machine powers and schedules, and the CO2-like NDIR error preset (datasheet-level).
- The FIM uses fast sensor noise only and the true lambda; it is a lower bound on uncertainty for the estimator, whose reported SEs in turn do not include gain error, tracer error, slow error, drift or background-basis misfit.

Wall time recorded in the JSON files of the last invocation of each experiment: 1.13e+04 s (cached cells are not re-timed).
