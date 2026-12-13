"""Stratified sample of municipal grid cells for independent, blinded interpretation."""
from pathlib import Path
import numpy as np
import pandas as pd

from pipeline.intraurban import population
from pipeline.validation_grid import validation_grid


def sample(data, n=30, seed=12027):
    random = np.random.default_rng(seed)
    parts = []
    for (_, _), group in data.groupby(["sector", "built"], sort=True):
        k = min(len(group), n)
        rows = group.loc[random.choice(group.index, size=k, replace=False),
                         ["sector", "built", "x", "y"]].copy()
        parts.append(rows.assign(population=len(group), sampled=k, probability=k/len(group)))
    frame = pd.concat(parts, ignore_index=True)
    frame = frame.iloc[random.permutation(len(frame))].reset_index(drop=True)
    frame.insert(0, "id", [f"M{i:04}" for i in range(1, len(frame)+1)])
    blank = frame[["id", "x", "y"]].assign(
        source="", acquired="", interpreter="", built_subcells="", unknown_subcells="", notes="")
    return blank, frame.drop(columns=["x", "y"])


if __name__ == "__main__":
    root = Path.cwd()
    data, _ = population(root, validation_grid(root))
    blank, key = sample(data)
    folder = root/"results/stage12a"
    blank.to_csv(folder/"review_sample.csv", index=False, mode="x")
    key.to_csv(folder/"sampling_key.csv", index=False, mode="x")
