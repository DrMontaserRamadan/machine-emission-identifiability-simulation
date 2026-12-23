"""Run the replication Monte Carlo. Own seeds (master 914_2026), 50 replicates per cell, 12 processes."""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")
import json, sys, time, zlib
import numpy as np
from multiprocessing import Pool

MASTER = 9142026
N_REP = int(os.environ.get("N_REP", 50))
HERE = os.path.dirname(os.path.abspath(__file__))

CELLS = {
    # claim 1: full network, gain error sweep (other defaults as in config.py)
    "full_gain0": dict(network="full", gain_sd=0.0),
    "full_gain0.15": dict(network="full", gain_sd=0.15),
    "full_gain0.25": dict(network="full", gain_sd=0.25),
    # claim 2: single FF node, defaults and excitation events
    "ff_realistic_exc0": dict(network="ff_only"),
    "ff_realistic_exc4": dict(network="ff_only", n_exc=4),
    "ff_sync_exc0": dict(network="ff_only", schedule="sync"),
    "ff_sync_exc2": dict(network="ff_only", schedule="sync", n_exc=2),
    "ff_sync_exc8": dict(network="ff_only", schedule="sync", n_exc=8),
    "ff_sync_exc16": dict(network="ff_only", schedule="sync", n_exc=16),
    # claim 3: power/state collinearity one-at-a-time (load variability knob only)
    "ff_hicol": dict(network="ff_only", p_idle=0.0, load_lo=0.85, load_hi=1.0),
    "ff_locol": dict(network="ff_only", p_idle=0.4, load_lo=0.05, load_hi=1.0),
}


def one(task):
    try:
        return _one(task)
    except Exception as ex:  # recorded, never silently dropped
        return dict(cell=task[0], rep=task[1], failed=repr(ex))


def _one(task):
    cell, rep = task
    sys.path.insert(0, HERE)
    from rsim import BASE, simulate, E_TRUE, I_TRUE
    from rfit import Problem
    cfg = dict(BASE, **CELLS[cell])
    rng = np.random.default_rng(np.random.SeedSequence([MASTER, zlib.crc32(cell.encode()), rep]))
    t = time.time()
    d = simulate(cfg, rng)
    pr = Problem(d).fit_censor_aware()
    cov = pr.covariances()
    out = dict(cell=cell, rep=rep, est=pr.b[:8].tolist(), beta=float(np.exp(pr.lb)), k=float(np.exp(pr.lk)),
               corr_Ps=d["corr_Ps"], placed=d["placed"], requested=d["requested"], n_eval=pr.n_eval, frac_dropped=pr.frac_dropped,
               oaat_e=cov["oaat_e"].tolist(), oaat_i=cov["oaat_i"].tolist(), secs=time.time() - t)
    for k in ("iid", "blk30", "blk120", "blk480"):
        sd = np.sqrt(np.diag(cov[k]))
        out["se_" + k] = sd[:8].tolist()
        out["se_" + k + "_logbeta"] = float(sd[-2])
    return out


if __name__ == "__main__":
    cells = sys.argv[1:] or list(CELLS)
    tasks = [(c, r) for c in cells for r in range(N_REP)]
    t0 = time.time()
    path = os.path.join(HERE, "replication_raw.jsonl")
    done = set()
    if os.path.exists(path):
        for line in open(path):
            o = json.loads(line)
            done.add((o["cell"], o["rep"]))
    tasks = [t for t in tasks if t not in done]
    nf = 0
    with Pool(12) as pool, open(path, "a") as fh:
        for i, o in enumerate(pool.imap_unordered(one, tasks, chunksize=1)):
            fh.write(json.dumps(o) + chr(10))
            fh.flush()
            nf += "failed" in o
            if (i + 1) % 25 == 0:
                print(f"{i+1}/{len(tasks)} {time.time()-t0:.0f}s failed={nf}", flush=True)
    print("done", time.time() - t0, "failed", nf, flush=True)
