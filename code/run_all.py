"""Reproduce every result, figure and the summary.

    python run_all.py                 # everything (checks, all sweeps, figures, RESULTS_SUMMARY.md)
    python run_all.py nodes tracer    # selected experiments only
    python run_all.py --report        # figures + summary from existing results/*.json
    python run_all.py nodes --no-report  # run one experiment without rebuilding figures

Completed cells are cached in results/_partial_v2/<experiment>/; delete that folder to force a re-run.
"""
import os

for _v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import sys
import time
from multiprocessing import Pool, freeze_support

ORDER = ["checks", "fim", "nodes", "excitation", "duration", "tracer", "machines", "logging", "sensor",
         "beta", "species", "discrimination", "profiles"]


def warmup():
    """Compile the numba kernel once in the parent so workers load it from the on-disk cache."""
    import numpy as np
    import config as C
    import simulate as sim
    sim.make_dataset(C.make_cfg(weeks=1), np.random.SeedSequence([0]))


def main(argv):
    import experiments as X
    report_only = "--report" in argv
    names = [a for a in argv if not a.startswith("--")] or (ORDER if not report_only else [])
    t0 = time.time()
    if names:
        warmup()
        with Pool(X.N_PROC) as pool:
            for n in names:
                t = time.time()
                X.EXPERIMENTS[n](pool=pool)
                print(f"== {n} finished in {time.time() - t:.0f} s", flush=True)
    if "--no-report" not in argv:
        import figures
        import report
        figures.main()
        report.main()
    print(f"total {time.time() - t0:.0f} s")


if __name__ == "__main__":
    freeze_support()
    main(sys.argv[1:])
