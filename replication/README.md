# Separate re-implementation (verification)

A second simulator (`rsim.py`) and estimator (`rfit.py`), written from the model statement in
`../00_DESIGN_SPEC.md` and the default values in `../code/config.py`, without the main simulation or
estimation code. It is used only to check the headline results; nothing in the paper's tables comes from it
except the comparison in the Verification paragraph.

Run (from this folder; 550 fits, about 35 min on 12 cores without other load):

    python run_replication.py      # writes replication_raw.jsonl (one line per fit)
    python summarise.py            # writes replication_summary.json and prints the tables

Seeds: master 9142026, `SeedSequence([master, crc32(cell), rep])`, 50 replicates per cell, 11 cells.
`N_REP=<n>` in the environment changes the replicate count.

`REPLICATION_REPORT.md` compares the results with the main code claim by claim and explains each
difference: no AR(1) prewhitening (SEs about 1.6 times larger), readings clipped at zero (up to 6 % bias of
the airflow and emission terms until excluded), and simpler schedules (no breaks; no per-machine jitter in the
synchronous schedule). The main estimator does not mask clipped readings; the manuscript states this as a
limitation.
