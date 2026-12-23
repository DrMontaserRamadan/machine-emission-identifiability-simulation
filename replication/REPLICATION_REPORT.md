# Independent replication of the headline identifiability results

Simulation only. No field data was used. The simulator (`rsim.py`) and estimator (`rfit.py`) were written from the model statement in `00_DESIGN_SPEC.md` and the defaults in `code/config.py`. I did not import, copy or read `code/simulate.py` or `code/estimate.py` before my own results existed. I read `estimate.py` afterwards for Section 5, and looked briefly at the schedule generator in `simulate.py` to explain one gap (Claim 2). Seeds come from master 9142026 via `SeedSequence([master, crc32(cell), rep])`. There are 50 replicates per cell, 11 cells and 550 fits, with 0 failed fits.

Monte Carlo SEs (in parentheses) are bootstrap SDs over replicates (2000 resamples) of the reported statistic. Unless stated otherwise, the "relSE" is my primary sandwich SE: scores are summed over all sensors within non-overlapping 120-min blocks. "Worst-machine" means the maximum over the 4 machines of the per-machine statistic (median relSE, or RMSE/true value). These definitions match `RESULTS_SUMMARY.md`.

## 1. What my model does and where it differs

The structure is the same as the brief: one NF zone per machine plus a well-mixed FF zone, with Q = lambda V_ff. I used an exact zero-order-hold discretisation per ventilation regime with a 1-min step, and the defaults of `config.py`:

- M = 4, beta = 3.5 m3/min, k = 0.5 /h, V_nf = 4/2/6/3 m3.
- Noise: CV 0.10 plus a 1 ug/m3 floor, AR(1) with phi 0.7. Slow hall-wide gain error SD 0.05 and slow additive error SD 1 ug/m3 (tau 180 min).
- Offsets SD 3, drift 0.25 /week, quantisation 1, clipping at 0, tracer error SD 0.25.
- Background is an hourly random walk. The estimator uses a 12-h piecewise-linear knot basis.
- 4 weeks plus a 2-day spin-up.

The estimator fits e, i, the offsets and the background by weighted least squares. log beta and log k are profiled by variable projection with Gauss-Newton.

Deliberate simplifications and differences:

1. Weights come from the stated sensor noise spec applied to a smoothed reading, and later to the fitted value. There is no AR(1) prewhitening (the original uses FGLS with estimated phi). My point estimates are therefore somewhat less efficient, and my SEs are about 1.6x the original's in the full network.
2. Censoring at 0. Without special handling, readings clipped at 0 biased beta, and with it every e and i, by up to 6 % in single replicates. One NF sensor with an offset near -7 ug/m3 had 45 % of its readings clipped. My estimator therefore does a second pass that drops every sample whose fitted reading lies within 3 noise SDs of zero. This selects on the model prediction, not on the noisy reading, so it avoids truncation bias. About 15 % of samples are dropped, mostly at night or on weekends. Dropping only the y = 0 readings left a 3 % bias.
3. Schedules are simpler than the original's. They have no scheduled breaks or 14:00 shift-change stop. My "sync" has no per-machine jitter: every machine switches at exactly the same minute. My "realistic" has 0-10 min start/end jitter plus Poisson stops. On reading `simulate.py` afterwards I found that the original sync has 0-3 min jitter and 4 breaks per day. This difference matters for i (Claim 2).
4. Sensors are sampled at the minute instant rather than averaged within the minute. There are no step offsets.

## 2. Claim 1: full network (NF node per machine plus FF node)

| quantity | original | replication (MC SE) | verdict |
|---|---|---|---|
| worst-machine median relSE e, gain sd 0 | 0.0112 | 0.018 (0.0005) | partly: same order (1-2 %), 1.6x larger |
| worst-machine median relSE i, gain sd 0 | 0.012 | 0.021 (0.001) | partly, same reason |
| worst relRMSE e, gain sd 0 | 0.0149 | 0.039 (0.008) | partly: small, but 2.6x larger |
| worst relRMSE i, gain sd 0 | 0.0145 | 0.031 (0.005) | partly |
| worst relRMSE e, gain sd 0.15 | 0.188 | 0.168 (0.014) | replicated |
| worst relRMSE i, gain sd 0.15 | 0.150 | 0.172 (0.013) | replicated |
| worst relRMSE e, gain sd 0.25 | 0.308 | 0.304 (0.023) | replicated |
| worst relRMSE i, gain sd 0.25 | 0.256 | 0.306 (0.021) | replicated (i about 0.05 higher) |
| relSE insensitive to gain error | 0.011 to 0.012 | 0.018 to 0.020 | replicated |
| mean cov95 e at gain 0 / 0.15 / 0.25 | 0.925 / 0.075 / 0.058 (n = 30) | 0.87 (0.04) / 0.18 (0.03) / 0.13 (0.02) | replicated qualitatively |

The headline is replicated. Precision is about 1-2 % and does not depend on the gain error. Accuracy is set by the unit-to-unit gain error: worst-machine relRMSE is about 0.17 at gain SD 0.15 and about 0.30 at gain SD 0.25. The mechanism is direct. In the full network E_m is anchored by beta(C_nf - C_ff), so an NF sensor's gain error goes one-for-one into e_m and i_m, and the reported SE cannot see it.

Two quantitative gaps remain:

- My SEs are about 1.6x larger. This comes from difference 1 (no prewhitening). My iid model-based relSE is 0.005, and my 30-min and 480-min block SEs bracket the 120-min value (0.015 to 0.020).
- My gain-0 relRMSE is larger (0.039 against 0.015). The cause is common-scale (beta-driven) error: errors of e and i co-move across machines with the beta error. I traced part of this to censoring. The rest comes from slow sensor errors and tracer error, which my unwhitened fit absorbs less well. Coverage of 0.87 at gain 0 says this is partly unmodelled error, not only inefficiency.

## 3. Claim 2: single FF node

| quantity | original | replication (MC SE) | verdict |
|---|---|---|---|
| worst median relSE e, realistic, no events | 0.203 (nodes) / 0.207 (excitation) | 0.214 (0.007) | replicated |
| worst median relSE i, realistic, no events | 0.435 / 0.438 | 0.589 (0.028) | partly: same regime (not identifiable at 25 %), about 35 % larger |
| worst relRMSE e / i | 0.392 / 0.548 | 0.338 (0.033) / 0.674 (0.051) | replicated / partly |
| realistic + 4 events/wk, relSE i | 0.422 | 0.488 (0.012) | direction replicated, larger effect |
| sync, events 0 / 2 / 8 / 16 per wk, relSE i | 1.81 / 0.837 / 0.56 / 0.517 | about 350 (non-identified) / 1.11 (0.04) / 0.69 (0.02) / 0.79 (0.02) | partly |
| sync relSE e (0 to 16 events) | 0.215 to 0.222 | 0.218 to 0.243 | replicated (e is unaffected by events) |
| med relSE log beta, FF only | 0.30 | 0.68 | partly (beta weaker in mine) |

Under the defaults, e is near the 25 % precision limit and i is well outside it, as the original found. Planned off events matter most when the schedule is synchronous. From zero to 2 events per week relSE(i) falls by orders of magnitude in my model, and by about 2x in the original. It improves further up to 8 events per week. Beyond that, gains stop: at 16 per week only 154 of 256 requested events could be placed (the original placed 148), and my relSE(i) rose slightly to 0.79. The original's i relRMSE also rose at 16 (0.678 to 0.747). The power coefficients e are insensitive to events in both studies.

Explaining the gaps:

1. In my sync schedule all machines switch at the same minute, so in an FF-only network the four i_m columns differ only through the NF time constants. i_m is then structurally non-identified (relSE in the hundreds). The original's 0-3 min per-machine jitter plus 4 breaks per day gives weak separate identification (relSE 1.81). The original's 1.81 therefore depends on schedule jitter that the paper should describe as such. A real perfectly synchronous line would be worse.
2. My realistic schedule has no scheduled breaks, so it has fewer on/off transitions per day. This explains why i is less precise in mine (0.59 against 0.44), while e, which is driven by load changes, matches.
3. beta is weaker in my FF-only fits. This is consistent with having no prewhitening.

## 4. Claim 3: state terms harder than power terms under collinearity (one at a time)

The knot I turned was within-machine load variability only, with everything else at the FF-only defaults. A low-collinearity cell has p_idle 0.4 and load U(0.05, 1). A high-collinearity cell has p_idle 0 and load U(0.85, 1). I also computed, in every replicate, a one-at-a-time SE: the SE of the i's with all e fixed at their values, and of the e's with all i fixed, with nuisance terms still estimated. The ratio joint/one-at-a-time measures the inflation that the P-s collinearity alone causes.

| cell (FF only) | mean corr(P_m, s_m) | worst med relSE e | worst med relSE i | i/e ratio | inflation e, joint/OAAT (median) | inflation i | OAAT relSE e / i (iid scale) |
|---|---|---|---|---|---|---|---|
| low collinearity | 0.80 | 0.206 (0.006) | 0.522 (0.011) | 2.5 | 1.13 to 1.23 | 1.08 to 1.14 | 0.048 / 0.141 |
| default | 0.86 | 0.214 (0.007) | 0.589 (0.028) | 2.8 | 1.20 to 1.27 | 1.15 to 1.22 | 0.044 / 0.134 |
| high collinearity | 0.935 | 0.324 (0.010) | 0.830 (0.021) | 2.6 | 1.70 to 1.72 | 1.67 to 1.71 | 0.051 / 0.148 |
| full network, default | 0.86 | 0.018 | 0.021 | 1.2 | 1.20 to 1.51 | 1.42 to 1.49 | 0.004 / 0.005 |

Verdict: partly replicated. In an FF-only network, i is clearly much harder than e: relSE is about 2.5-2.8x larger at every collinearity level. Higher P-s collinearity degrades both. However, the one-at-a-time check does not support "harder because of collinearity". The collinearity inflation is almost identical for e and i (1.2 at r = 0.86, 1.7 at r = 0.935). The roughly 3x gap is already present with the other block fixed (OAAT relSE i/e about 3). The main source of the asymmetry is therefore not within-machine P-s collinearity. It is that the s_m columns of different machines are collinear with each other (shared shifts), and that the FF node smooths out the on/off steps that carry information about i. Planned excitation events, which break the between-machine collinearity, help i (Claim 2), while changing load variability helps e and i about equally. In the full network, i and e are about equally precise. A sentence such as "state terms are harder because state and power are collinear" should be reworded to name between-machine schedule collinearity and the FF-only design as the cause.

## 5. Comments on `code/estimate.py` (read after my results)

### HAC SE

The construction is sound:

- AR(1) prewhitening plus a heteroscedastic variance model, estimated from residuals (FGLS).
- A sandwich in which the scores are summed over all sensors within 120-min blocks, so common-mode, cross-sensor error is captured.
- Bartlett weights over 3 neighbouring blocks, which covers about 6-8 h and is adequate for the tau = 180 min slow errors.
- The Jacobian includes the nonlinear (beta, k) columns, so profiling uncertainty is propagated.

My independent block estimator gives SEs in the same relation to the iid SE (about 3x), so the claim of about 1 % precision is not an artefact of the SE method.

Caveats:

1. No small-sample correction (the line `meat *= dof / max(dof, 1)` is a no-op). With about 330 blocks and only 10 interest parameters this is minor. But the 57 background-knot coefficients each have support of only about 12 blocks, so the nuisance block of the meat is poorly estimated. Some under-coverage in the FF-only cells (mean coverage 0.931) is consistent with this.
2. By construction, the HAC SE cannot represent error that is constant over the whole campaign: unit gain, tracer error per regime, and the aerosol response factor. These are biases, not autocorrelated noise. The resulting near-zero coverage in the full network (0.06 to 0.09) is correctly reported as misspecification, not as an SE failure. The paper should keep the precision criterion and the accuracy criterion separate, as `RESULTS_SUMMARY.md` already does.

### Clipping treatment

The estimator does nothing about clipping: zeros are fitted as genuine readings (`clip_zero` appears nowhere in `estimate.py`). This is a gap.

- In my replication, unhandled censoring caused beta-scale bias in e and i of up to 6 % in individual replicates at gain 0. In an NF sensor with a large negative offset, half the night and weekend data were clipped.
- The original's evidence that clipping is harmless is the `full__noclip` cell (relRMSE 0.188 against 0.188). That cell is at gain SD 0.15, where a few percent of extra bias is invisible under the 15 % gain error. It is not evidence for the gain-0 or coverage results.
- `simulate.py` already counts `n_clipped`, so the fix is cheap. Report the clipped fraction per cell, and add a mask or a prediction-based exclusion (as here) or a Tobit likelihood.

### Coverage in `results/coverage_check.json`

The values (mean 0.943 full, 0.931 FF-only sync+8, n = 200) are credible for what was tested. The check removes everything except fast AR(1) noise and quantisation: no gain, tracer, drift or slow error; background inside the knot basis; no clipping. In that setting a correctly prewhitened, HAC-sandwiched NLS should cover at close to the nominal rate.

Two qualifications:

1. The "passed" rule compares the mean over 10 parameters with the binomial band for a single parameter (0.95 +/- 0.030, n = 200). The mean of 10 coverages has a much smaller Monte Carlo SD, so this test is lenient. 0.931 for the FF-only cell is probably genuine mild under-coverage of about 2 points, and the minimum of 0.90 (e2) sits below the single-parameter band. The text should say "close to nominal, slightly liberal in the FF-only design", not "passed".
2. Because clipping, slow errors and background misfit are all switched off, the check validates the SE algebra, not the default design. In the default cells, coverage of 0.06 to 0.09 (full) and 0.67 to 0.75 (FF only) is the realistic picture. My own default-design coverage at gain 0 (0.87 for e) shows that the background/slow-error/censoring misfit costs about 8 points of coverage even without gain error.

## 6. Overall verdicts

| claim | verdict |
|---|---|
| 1. Full network: relSE about 1 %; worst relRMSE about 0.015 / 0.19 / 0.31 at gain SD 0 / 0.15 / 0.25 | replicated for the gain-driven accuracy (0.17 / 0.30) and the gain-invariance of the SE. Partly for absolute precision (relSE 1.8-2.1 %, gain-0 relRMSE 0.04), explained by no prewhitening and censoring/slow-error misfit |
| 2. FF only: relSE about 0.20 (e), 0.44 (i); planned events help i | e replicated (0.214). i partly (0.59, same conclusion: not identifiable). Event effect replicated in direction and saturation, but its size under "sync" depends strongly on per-machine switching jitter, which the original's sync includes and mine did not |
| 3. State terms harder than power terms under P-s collinearity | partly: i is about 2.5-3x harder in FF-only designs, but one-at-a-time analysis shows the within-machine P-s collinearity inflates e and i equally. The asymmetry comes from between-machine schedule collinearity and FF smoothing |

## 7. Runtime

Wall time was 70.5 min for 550 fits on 12 processes, against a 30-min target. A concurrent `run_all.py` sweep of the original code (12 workers, another session) shared the 6-core/12-thread CPU for most of the run. Without it, I estimate roughly half that time. Raw output is in `replication_raw.jsonl` (one line per fit) and the summary in `replication_summary.json`; `summarise.py` regenerates the tables.
