"""Supplementary checks for 12A using raw valid cells and a separate aggregation."""
from collections import defaultdict
import numpy as np
import pandas as pd

from pipeline.experiment_grid import Grid
from pipeline.expanded_evidence import read_json
from pipeline.thermal_passages import load_period
from pipeline.urban_contrasts import ARMS
from pipeline.validation_grid import _map_on_grid, SECTORS


def periods(root, context):
    result = {}
    land = context.vector(context.land)
    old_grid = Grid(**read_json(root/"results/qa_manifest_2025.json")["grid"])
    with np.load(root/"results/qa_aligned_2025.npz", allow_pickle=False) as old:
        for year, season in [(2025, "warm"), (2025, "cool"), (2023, "cool"), (2026, "cool")]:
            p = load_period(root, context, year, season)
            dates = np.asarray([x["date"] for x in p.passes])
            temp = np.where(p.tier[:, land] == 3, p.lst[:, land], np.nan)
            distinct = np.unique(dates)
            available = np.array([np.isfinite(temp[dates == d]).any(0) for d in distinct])
            counts = available.sum(0)
            if year == 2025:
                raw = old[season+"_qa3_distance100_obs3_obs"]
                np.testing.assert_array_equal(counts, _map_on_grid(old_grid, context.grid, raw)[context.land])
            if season == "cool":
                result[year] = dates, temp, counts >= 3
    return result


def recount(groups, dates, temp, support):
    """Independent medians. A masked cell never contributes a synthetic value."""
    daily = defaultdict(lambda: defaultdict(list))
    for (x, y, _, _), (aa, bb) in groups.items():
        a, b = aa[support[aa]], bb[support[bb]]
        if min(a.size, b.size) < 5:
            continue
        for i, d in enumerate(dates):
            left, right = temp[i, a], temp[i, b]
            left, right = left[np.isfinite(left)], right[np.isfinite(right)]
            if min(left.size, right.size) >= 5:
                daily[(x, y, d)][i].append(float(np.median(left) - np.median(right)))
    blocks = defaultdict(list)
    for (x, y, d), passes in daily.items():
        blocks[x*10000+y].append(np.median([np.median(values) for values in passes.values()]))
    return {k: np.median(v) for k, v in blocks.items() if len(v) >= 3}


def collect(data, sector, feature):
    a, b = ARMS[feature]
    view = data[data.sector == sector]
    result = {}
    for key, part in view.groupby([view.x//2000, view.y//2000, view.coast, view.height//20]):
        ia = part.index[part[feature] == a].to_numpy()
        ib = part.index[part[feature] == b].to_numpy()
        if min(len(ia), len(ib)) >= 5:
            result[key] = (ia, ib)
    return result


def verify(root, context, data, summary):
    p = periods(root, context)
    shared = np.logical_and.reduce([x[2] for x in p.values()])
    rows = []
    def record(kind, year, blocks, omitted=None):
        delta = np.median(list(blocks.values())) if blocks else np.nan
        rows.append({"sector": sector, "feature": feature, "year": year, "check": kind,
                     "omitted": omitted, "blocks": len(blocks), "delta": delta,
                     "positive": sum(v > 0 for v in blocks.values())})
        return delta
    for sector in SECTORS:
        for feature in ARMS:
            groups = collect(data, sector, feature)
            fixed = {}
            for year, (dates, temp, support) in p.items():
                blocks = recount(groups, dates, temp, support)
                value = record("independent", year, blocks)
                expected = summary[(summary.year == year) & (summary.season == "cool") &
                                   (summary.qa == "PRIMARY") & (summary["shift"] == 0) &
                                   (summary.sector == sector) & (summary.feature == feature)].iloc[0]
                np.testing.assert_equal(len(blocks), int(expected.blocks))
                np.testing.assert_allclose(value, expected.delta, rtol=0, atol=1e-5, equal_nan=True)
                fixed[year] = recount(groups, dates, temp, shared)
            common = set.intersection(*(set(d) for d in fixed.values()))
            for year, values in fixed.items():
                record("common_cells_and_blocks", year, {k: values[k] for k in common})
            dates, temp, _ = p[2025]
            for d in np.unique(dates):
                keep = dates != d
                days = np.unique(dates[keep])
                supported = np.sum([np.isfinite(temp[dates == t]).any(0) for t in days], axis=0) >= 3
                record("full_delete_day", 2025, recount(groups, dates[keep], temp[keep], supported), d)
    return pd.DataFrame(rows)
