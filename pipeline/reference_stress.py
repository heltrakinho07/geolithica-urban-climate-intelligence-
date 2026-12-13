"""Post-selection diagnostics for stage 10B. No temperature values or approval."""
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from pipeline.coastal_exposure import centres
from pipeline.expanded_validation import classify, distances, profiles, optical_screen
from pipeline.reference_redesign import MIN_NATIVE_YEARS
from pipeline.validation_grid import SECTORS


def shifted_groups(xy, dx, dy):
    """Half-open 1 km squares with origins translated in metres."""
    e, n = np.floor((xy - (dx, dy))/1000).astype(int).T
    return e + 10000*n


def spatial_stress(context, previous, old, data, count, fixed):
    history = optical_screen(data)
    benchmarks = profiles(previous, old)
    distance = distances(context, previous)
    xy = centres(context, np.ones(len(count), bool))
    records = []
    for dx, dy in [(0, 0), (500, 0), (0, 500), (500, 500)]:
        groups = shifted_groups(xy, dx, dy)
        table, masks = classify(groups, distance, benchmarks, data, history, count,
                                MIN_NATIVE_YEARS)
        for sector in SECTORS:
            reference = fixed[sector]
            provisional = masks[sector]
            if (dx, dy) == (0, 0) and not np.array_equal(reference, provisional):
                raise ValueError("The original membership could not be reproduced")
            n_union = int((reference | provisional).sum())
            common = int((reference & provisional).sum())
            for margin in (0, 1, 2, 3):
                p95 = np.percentile(benchmarks[sector]["coast_km"], 95)
                selected = table[(table.nearest_sector == sector)
                                 & (table.decision == "provisional_match")
                                 & (table.median_coast_km <= p95 + margin)
                                 & (table.median_coast_km >=
                                    np.percentile(benchmarks[sector]["coast_km"], 5) - margin)]
                records.append({"east_shift_m": dx, "north_shift_m": dy,
                                "sector": sector, "coast_margin_km": margin,
                                "profile_coast_p95_km": p95,
                                "blocks": len(selected), "cells": int(selected.fixed_cells.sum()),
                                "common_with_original": common if margin == 3 else None,
                                "jaccard": common/n_union if margin == 3 and n_union else None})
    return pd.DataFrame(records)


def summarize(a, b):
    """Urban and rural univariate overlap. No statistical independence assumed."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    if min(len(a), len(b)) < 2 or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Incomplete comparison")
    sd = np.sqrt((a.var(ddof=1) + b.var(ddof=1))/2)
    lo, hi = max(a.min(), b.min()), min(a.max(), b.max())
    result = {"standardized_mean_difference": (a.mean()-b.mean())/sd if sd else None,
              "range_gap": max(0., lo-hi), "urban_in_rural_range_pct":
              100*np.mean((a >= b.min()) & (a <= b.max())),
              "rural_in_urban_range_pct": 100*np.mean((b >= a.min()) & (b <= a.max()))}
    for k, v in [("urban", a), ("rural", b)]:
        result[k+"_n"] = len(v)
        for p in (0, 5, 50, 95, 100):
            result[f"{k}_p{p}"] = np.percentile(v, p)
    return result


def potential_matches(urban, rural, tolerances):
    """Optimistic support: any cell within all tolerances, allowing re-use."""
    limits = np.asarray(tolerances, float)
    if (limits <= 0).any() or not np.isfinite(limits).all():
        raise ValueError("Tolerances must be positive")
    if not len(urban) or not len(rural):
        raise ValueError("Empty environmental domain")
    a, b = np.asarray(urban)/limits, np.asarray(rural)/limits
    dist, _ = cKDTree(b).query(a, p=np.inf)
    return dist <= 1 + 1e-12


def read_sets(root, context):
    path = Path(root) / "results/stage10b/expanded_fixed_cores.npz"
    with np.load(path, allow_pickle=False) as masks:
        return {s: context.vector(masks["EXP_"+s]) for s in SECTORS}
