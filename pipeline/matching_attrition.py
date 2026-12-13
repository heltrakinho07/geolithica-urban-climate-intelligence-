"""Post-hoc sector diagnostics on the pre-radar pool. No re-selection or QA."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt

from pipeline.matching_domain import LIMITS, domain, eligible_neighbours
from pipeline.matching_freeze import checked_masks
from pipeline.matching_sources import grid_at
from pipeline.validation_grid import validation_grid, _map_on_grid


def attrition(root):
    checked_masks(root)
    grid = grid_at(root)
    previous = validation_grid(root)
    fields, _, steps, targets, candidates = domain(root, for_optical=True)
    distance = {key: distance_transform_edt(~_map_on_grid(previous.grid, grid, mask))
                for key, mask in previous.sectors().items()}
    rows = []
    for sector, urban in targets.items():
        near = np.logical_and.reduce([distance[sector] < d for k, d in distance.items() if k != sector])
        pool = steps["lcz"] & near
        row = {"sector": sector, **{k: int((near & v).sum()) for k, v in steps.items()},
               "all_limits": int(candidates[sector].sum())}
        for key in LIMITS:
            remaining = {k: v for k, v in LIMITS.items() if k != key}
            result = eligible_neighbours(fields, urban, pool, remaining)
            if (candidates[sector] & ~result).any():
                raise ValueError("Removing a restriction reduced the pool")
            row["without_"+key] = int(result.sum())
        rows.append(row)
    return pd.DataFrame(rows)


if __name__ == "__main__":
    root = Path.cwd()
    table = attrition(root)
    print(table.to_string(index=False))
    table.to_csv(root/"results/stage11b/sector_attrition.csv", mode="x", index=False)
