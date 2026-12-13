"""Date-level validation of frozen external cells. No surface temperatures."""
import numpy as np
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist

from pipeline.matching_domain import LIMITS, matrix


def links(fields, urban, rural, water_limit=2):
    limits = {**LIMITS, "channel": water_limit, "broad": water_limit}
    if not rural.any():
        return [[] for _ in range(int(urban.sum()))]
    return cKDTree(matrix(fields, rural, limits)).query_ball_point(
        matrix(fields, urban, limits), r=1+1e-10, p=np.inf, return_sorted=True)


def separated(xy, minimum=2000):
    """Exact diameter test with cheap lower and upper bounds."""
    if len(xy) < 2:
        return False
    span = np.ptp(xy, axis=0)
    if span.max() >= minimum:
        return True
    if np.linalg.norm(span) < minimum:
        return False
    return bool(np.any(pdist(xy, metric="sqeuclidean") >= minimum**2))


def pair_masks(neighbours, xy, valid):
    one = np.zeros(len(neighbours), bool)
    two = np.zeros_like(one)
    for i, idx in enumerate(neighbours):
        if len(idx):
            indices = np.asarray(idx)
            active = indices[valid[indices]]
            one[i] = active.size > 0
            two[i] = separated(xy[active])
    return one, two


def distinct_days(masks, dates):
    if len(dates) != len(masks):
        raise ValueError("Date count mismatch")
    unique = np.unique(dates)
    if not len(unique):
        return np.empty((0, masks.shape[1]), bool)
    return np.stack([masks[dates == date].any(axis=0) for date in unique])


def feasibility(urban, rural, dates, neighbours, xy, min_share):
    if len(urban) != len(rural) or len(dates) != len(urban) or not urban.shape[1]:
        raise ValueError("Misaligned passages or missing target")
    total = urban.shape[1]
    possible_one, possible_two = pair_masks(neighbours, xy, np.ones(rural.shape[1], bool))
    required = max(100, int(np.ceil(.5*rural.shape[1])))
    rural_ok = rural.sum(1) >= required
    admitted = rural_ok & (urban.sum(1) >= np.ceil(total*min_share))
    # Test both rural partners on the same passage before deduplicating by date.
    plain = admitted[:, None] & urban
    single = np.zeros_like(plain)
    double = np.zeros_like(plain)
    for i in np.flatnonzero(admitted):
        one, two = pair_masks(neighbours, xy, rural[i])
        single[i] = plain[i] & one
        double[i] = plain[i] & two
    observed = distinct_days(double[admitted], dates[admitted])
    supported = observed.sum(0) >= 3
    jack = [int(((observed.sum(0) - day) >= 3).sum()) for day in observed]
    def covered(a):
        return int((distinct_days(a, dates).sum(0) >= 3).sum())
    passed = int(supported.sum()) >= max(100, np.ceil(.5*total))
    if rural.shape[1] < 100 or total < 100:
        reason = "insufficient_domain"
    elif possible_two.sum() < max(100, np.ceil(.5*total)):
        reason = "insufficient_environmental_support"
    elif not passed:
        reason = "insufficient_simultaneous_support"
    else:
        reason = "eligible_for_review_only"
    row = {
        "urban_cells": total, "rural_cells": rural.shape[1], "required_rural": required,
        "potential_one": int(possible_one.sum()), "potential_two": int(possible_two.sum()),
        "urban_only_3dates": covered(urban), "rural_passes": int(rural_ok.sum()),
        "paired_dates": len(observed), "paired_passes": int(admitted.sum()),
        "plain_3dates": covered(plain), "one_3dates": covered(single),
        "two_3dates": int(supported.sum()), "two_pct": 100*supported.mean(),
        "delete_date_min": min(jack, default=None), "delete_date_max": max(jack, default=None),
        "status": reason,
    }
    return row, supported, np.column_stack([urban.sum(1), rural.sum(1), admitted,
                                          single.sum(1), double.sum(1)])
