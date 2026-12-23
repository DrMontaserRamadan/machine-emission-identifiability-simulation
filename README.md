# Simulation code and results: machine-level particulate emission attribution with low-cost sensor networks

Supporting material for the article "Attributing industrial particulate emissions to individual machines with
low-cost sensor networks: Identifiability and implications for source control" (Ramadan, Saygın, Alkhedher,
Ghazal and Yousaf; submitted to the Journal of Hazardous Materials Advances).

This deposit contains the simulation and estimation code, the per-replicate Monte Carlo results, the independent
re-implementation used for verification, and the scripts that compute the simulation tables and figures. All
inputs are synthetic. It contains NO measurements from the three factories described in Section 3.7 of the
article: those records can be shared only with the permission of the participating factories (see the article's
Data availability statement), and Supplementary Table S27 is therefore not reproducible from this deposit.

## Contents

| Folder | Content |
|---|---|
| `code/` | simulator (`simulate.py`), estimators (`estimate.py`), experiment definitions (`experiments.py`, `config.py`), runner (`run_all.py`, `run_sweeps.sh`, `run_rev_queue.sh`), figure scripts (`figures.py`, `figures_rev.py`); see `code/README.md` |
| `results/` | one JSON file per Monte Carlo experiment with the configuration, random seeds, per-replicate estimates and source-file digests; run logs; `RESULTS_SUMMARY.md` |
| `results/_partial_v2/rev_relgain2/`, `rev_relgain3/` | per-cell result files read by `analysis/rev_relgain23_analysis.py` |
| `replication/` | separate re-implementation of the simulator and estimator written from the model specification, with its raw output (`replication_raw.jsonl`), summary and report |
| `analysis/` | scripts that compute the summary tables, Fisher-information screens and pooled contrasts from the result files |
| `analysis/prereg/` | the Fisher-information predictions frozen before the partial-network experiment had been read (`fim_predictions.json`) and the script that produced them |
| `sections/` | empty output folder for `analysis/supp_tables_rev.py` |

## Requirements

Python 3.13, NumPy 2.4, SciPy 1.17, Matplotlib 3.10, Numba 0.65, pandas. Run every command from the deposit root.

## Run order

1. Monte Carlo experiments (about a day on 12 cores). To analyse the archived results used in the article,
   go directly to step 2. The experiments ran across four versions of the computational modules, recorded
   in each experiment's `code_sha256`. The deposited code matches `rev_relgain2.json` and `rev_relgain3.json`.
   Earlier versions are not included. To rerun experiments with the supplied code, work in a copy so that
   the archived results are preserved. The runner reuses completed cells in `results/_partial_v2/` by default.

        sh code/run_sweeps.sh
        sh code/run_rev_queue.sh
        cd code && python run_all.py rev_partial rev_relgain2 rev_relgain3 --no-report && cd ..

2. Analyses from the result files:

        python analysis/rev_tables.py
        python analysis/rev_relgain_analysis.py
        python analysis/anchor_slope.py
        python analysis/rev_relgain23_analysis.py
        python analysis/rev_partial_analysis.py
        python analysis/rev_partial_mech_split.py
        python analysis/rev_partial_pooled.py
        python analysis/fim_gain.py
        python analysis/fim_volume.py
        python analysis/rev_discrim_analysis.py
        python analysis/supp_tables_rev.py   # supplementary result tables -> sections/
        python code/figures_rev.py           # Figures 1-3 -> figures/rev/

   `results/rev_gainsens_analysis.json` (used for Supplementary Table S18 and Figure 1b) is included as computed
   from `results/rev_gainsens.json`; the short aggregation script that produced it is not part of this deposit.

3. Independent re-implementation (optional, about 35-70 min; resumes from the records already in
   `replication/replication_raw.jsonl`, delete that file to recompute):

        python replication/run_replication.py
        python replication/summarise.py

## Correspondence with the article

- The supplementary result tables written by `analysis/supp_tables_rev.py` (numbered SA1-SA24 in its output)
  are Supplementary Tables S3-S26 of the article; Tables S1-S2 are descriptive (parameters, model terms) and S27
  holds the factory measurements (not included).
- Table 1 summarises the configurations and replicate counts of 23 Monte Carlo experiments in `results/`
  (320 cells, 19,560 campaigns). The four single-dataset fits in `profiles.json` appear separately in
  Supplementary Table S3. The Fisher-information calculations in `fim.json` are outside these counts.
- Table 2 uses the cell summaries in `results/coverage_check.json` (no input errors), `nodes.json` (default
  errors), `rev_vnf.json` (assumed NF volumes), `rev_logger.json` (clock offsets, including the zero-offset
  reference) and `tracer.json` (single FF, tracer SD 0.4).
- Table 3 uses all ten cells of `results/rev_discrim_analysis.json`, computed by
  `analysis/rev_discrim_analysis.py` from `results/rev_discrim.json`.
- Tables 4 and 5 summarise the simulation evidence and its implications for monitoring. Relative-calibration
  comparisons appear in `results/rev_relgain_analysis.json` and `results/rev_relgain23_analysis.json`.
  For the anchor-gain result, `analysis/anchor_slope.py` reads the 100 replicates in cell `full__gain0.15`
  of `results/rev_relgain.json` (FF and an NF node at every machine). It regresses the mean over machines
  of log(estimated emission rate / true emission rate) on the log of the true FF gain, with an intercept,
  and prints the slope (1.01) and Pearson correlation (0.97).
