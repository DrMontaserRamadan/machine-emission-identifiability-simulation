"""Regress replicate mean log emission error on log gain of the FF anchor."""
import json
from pathlib import Path

import numpy as np


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "rev_relgain.json"
    with path.open(encoding="utf-8") as stream:
        cell = json.load(stream)["cells"]["full__gain0.15"]

    raw = cell["raw_rel"]
    cols = [raw["names"].index(f"e{m}") for m in range(1, 5)]
    estimates = np.asarray(raw["est"])[:, cols]
    truth = np.asarray(raw["true"])[cols]
    reps = cell["per_rep"]
    if [r["rep"] for r in reps] != list(range(len(estimates))):
        raise ValueError("Unexpected replicate count or order")

    # Node 0 is the far-field anchor. Each replicate contributes one pair.
    with np.errstate(divide="raise", invalid="raise"):
        x = np.log([r["gains_true"][0] for r in reps])
        y = np.log(estimates / truth).mean(axis=1)
    dx, dy = x - x.mean(), y - y.mean()
    slope = (dx @ dy) / (dx @ dx)  # OLS with intercept
    print(f"n = {len(x)}, slope = {slope}, Pearson r = {np.corrcoef(x, y)[0, 1]}")


if __name__ == "__main__":
    main()
