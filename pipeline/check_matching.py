"""Recount the south sector with dense matrices, without the spatial index or pair routines."""
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from pipeline.matching_ceiling import native
from pipeline.matching_domain import hydro
from pipeline.matching_freeze import checked_masks
from pipeline.matching_holdout import read_holdout
from pipeline.matching_sources import grid_at, load_maps


def exhaustive(edges, far, rural):
    """All admissible rural pairs for each distinct urban neighbourhood."""
    valid = edges & rural
    one = valid.any(axis=1)
    two = np.zeros_like(one)
    for i in np.flatnonzero(one):
        ids = np.flatnonzero(valid[i])
        two[i] = far[np.ix_(ids, ids)].any()
    return one, two


def verify(root):
    root = Path(root)
    out = root/"results/stage11b"
    masks = checked_masks(root)
    active = np.logical_or.reduce(list(masks.values()))
    urban, rural = masks["SOUTH_urban"], masks["SOUTH_fixed"]
    fields, _ = load_maps(root)
    grid = grid_at(root)
    fields.update(hydro(fields["wc"], grid))
    edges = fields["ocean_side"][urban][:, None] == fields["ocean_side"][rural]
    for name, limit in (("srtm", 10), ("copernicus", 10), ("river", 4),
                        ("slope", 4), ("broad", 2), ("channel", 2)):
        v = fields[name]
        edges &= np.abs(v[urban].astype(float)[:, None] - v[rural].astype(float)) <= limit
    xy = np.column_stack(np.nonzero(rural)) * grid.scale
    far = cdist(xy, xy, "sqeuclidean") >= 2000**2
    bands, _ = native(root, active)
    table = pd.read_csv(out/"feasibility.csv")
    ceiling = pd.read_csv(out/"support_ceiling.csv").set_index(["season", "domain"])
    with np.load(out/"supported_indices.npz", allow_pickle=False) as saved:
        for season in ("warm", "cool"):
            temp = bands[season+"_temp"]
            u, r = urban[active], rural[active]
            native_one, native_two = exhaustive(edges, far, temp[r])
            for name, mask in (("one_native", native_one), ("two_native", native_two)):
                np.testing.assert_equal(int((mask & temp[u]).sum()), int(ceiling.loc[(season, name), "cells"]))
            info, qa = read_holdout(root, season, active)
            for scenario, level in (("PRIMARY", 3), ("A", 2), ("B", 1)):
                days = defaultdict(lambda: np.zeros((3, int(urban.sum())), bool))
                for p, valid in zip(info["passes"], qa >= level, strict=True):
                    if valid[r].sum() < 100 or valid[r].mean() < .5 or valid[u].mean() < .05:
                        continue
                    one, two = exhaustive(edges, far, valid[r])
                    days[p["date"]] |= np.vstack([valid[u], valid[u] & one, valid[u] & two])
                counts = np.zeros((3, int(urban.sum())), dtype=int)
                for day in days.values():
                    counts += day
                ok = counts >= 3
                match = table[(table.sector == "SOUTH") & (table.season == season)
                              & (table.design == "main") & (table.min_urban_pct == 5)
                              & (table.scenario == scenario)]
                keys = ["paired_dates", "plain_3dates", "one_3dates", "two_3dates"]
                np.testing.assert_array_equal(match[keys].values, [[len(days), *ok.sum(axis=1)]])
                if scenario == "PRIMARY":
                    np.testing.assert_array_equal(np.flatnonzero(urban)[ok[2]], saved["SOUTH_"+season])
                print(season, scenario, len(days), ok.sum(axis=1), "OK")


if __name__ == "__main__":
    verify(Path.cwd())
