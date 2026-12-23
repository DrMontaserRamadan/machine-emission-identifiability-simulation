"""PRE-REGISTERED prediction (frozen before any rev_partial fit result was read).
For every NF subset (M = 4, one FF node) compute the Cramer-Rao relative SE at the truth (exp_fim style,
seed stream 'fim_prereg', replicate 0) and two predictors:
  P1 (precision): predicted median HAC relSE = a * CRB, a = 1.55 (median relSE/CRB over 130 stored cells,
     expert 06, review/revision/phase1/06_experimental_design.md section 1.3)
  P2 (accuracy, gain_sd 0.15): sqrt((a*CRB)^2 + 0.15^2) for machines with an NF node; for machines without
     one, sqrt((a*CRB)^2 + (0.7*0.15)^2) (FF gain shared, K about 0.6-0.8 per expert 02)
Validation (after the experiment): Spearman of P1 vs empirical median relSE and of P2 vs relRMSE across
cells x parameters, and 25 % classification."""
import sys, json, time, itertools, numpy as np
sys.path.insert(0, "code")
import config as C, simulate as sim, estimate as est, experiments as X
A = 1.55
out = dict(frozen_at=time.strftime("%Y-%m-%d %H:%M:%S"), a=A, cells={})
for k in range(5):
    for c in itertools.combinations(range(4), k):
        sub = "".join(map(str, c))
        cfg = C.make_cfg(network=f"ffnf_{sub}")
        ds = sim.make_dataset(cfg, np.random.SeedSequence(X.seed_for("fim_prereg", 0)))
        F = est.fim_at_truth(cfg, ds)
        names = F["names"]
        crb = F["crb_rel_se"]
        pred = {}
        for n, v in zip(names, crb):
            if n[0] in "ei" and n[1:].isdigit():
                m = int(n[1:]) - 1
                g = 0.15 if m in c else 0.7 * 0.15
                pred[n] = dict(crb=float(v), P1_relse=A * float(v), P2_relrmse=float(np.sqrt((A * v) ** 2 + g ** 2)))
        out["cells"][f"ffnf_{sub or 'none'}"] = pred
        print(sub or "none", {n: round(p["crb"], 3) for n, p in pred.items()})
json.dump(out, open("analysis/prereg/fim_predictions.json", "w"), indent=1)
