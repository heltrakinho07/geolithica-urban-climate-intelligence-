"""12A. Within-passage comparisons and sensitivity to spatial and temporal support."""
import numpy as np
import pandas as pd

ARMS = {"built": ("dense", "sparse"), "ndvi": ("low", "high")}


def classify(values, support, thresholds, labels):
    good = support >= .90
    if not np.isfinite(values[good]).all() or not ((0 <= support) & (support <= 1)).all():
        raise ValueError("Invalid optical support or values")
    return np.where(good, np.take(labels, np.digitize(values, thresholds)), "unknown")


def day_support(valid, dates):
    if len(dates) != len(valid) or not len(valid):
        raise ValueError("Missing or inconsistent dates")
    dates = np.asarray(dates)
    return np.sum([valid[dates == d].any(axis=0) for d in np.unique(dates)], axis=0)


def strata(x, y, height, coast, shift):
    bx, by = (x-shift)//2000, (y-shift)//2000
    block = bx*10000 + by
    # Remap distinct tuples rather than making assumptions about elevation ranges.
    key = pd.MultiIndex.from_arrays([block, height//20, coast]).factorize()[0]
    return block, key


def differences(values, groups, side, valid, minimum=5):
    """A minus B with both arms valid in the same acquisition and stratum."""
    keep = valid & (side >= 0)
    if not keep.any():
        return pd.DataFrame()
    table = pd.DataFrame({"group": groups[keep], "side": side[keep], "lst": values[keep]})
    if not np.isfinite(table.lst).all():
        raise ValueError("Missing valid temperature")
    g = table.groupby(["group", "side"]).lst.agg(["size", "median"])
    g = g[g["size"] >= minimum]
    if g.empty or g.index.get_level_values("side").nunique() != 2:
        return pd.DataFrame()
    result = g.xs(0, level="side").join(g.xs(1, level="side"), how="inner",
                                        lsuffix="_a", rsuffix="_b")
    result["delta"] = result.median_a - result.median_b
    return result


def daily_blocks(detail):
    # Multiple strata per block and multiple passages per day do not add dates.
    if detail.empty:
        return pd.DataFrame(columns=["block", "date", "delta"])
    by_pass = detail.groupby(["block", "date", "pass_id"]).delta.median()
    return by_pass.groupby(["block", "date"]).median().reset_index()


def by_block(days):
    result = days.groupby("block").delta.agg(["size", "median"])
    return result[result["size"] >= 3]


def summarize(days, shift, counts):
    blocks = by_block(days)
    dates = days.loc[days.block.isin(blocks.index), "date"].unique()
    x = (blocks.index//10000)*2000 + shift + 1000
    y = (blocks.index%10000)*2000 + shift + 1000
    regions = len(set(zip(x//5000, y//5000)))
    n = len(blocks)
    ready = (n >= 10 and regions >= 3 and len(dates) >= 5 and
             all(k >= 100 and k*2 >= total for total, k in counts))
    out = {"blocks": n, "regions5km": regions, "days": len(dates), "screen": bool(ready),
           "delta": None, "p25": None, "p75": None, "positive": 0,
           "drop_day_min": None, "drop_day_max": None, "drop_day_lost": 0,
           "drop_block_min": None, "drop_block_max": None}
    if n:
        v = blocks["median"]
        out.update(delta=v.median(), p25=v.quantile(.25), p75=v.quantile(.75),
                   positive=int((v > 0).sum()))
        removed = [by_block(days[days.date != date])["median"].median() for date in dates]
        out["drop_day_lost"] = int(np.isnan(removed).sum())
        finite = [a for a in removed if np.isfinite(a)]
        if finite:
            out.update(drop_day_min=min(finite), drop_day_max=max(finite))
        if n > 1:
            removed = [v.drop(b).median() for b in v.index]
            out.update(drop_block_min=min(removed), drop_block_max=max(removed))
    return out


def compare(data, valid, lst, passes, support, shift, sector, feature):
    subset = data.sector.to_numpy() == sector
    a, b = ARMS[feature]
    labels = data[feature].to_numpy()
    side = np.where(labels == a, 0, np.where(labels == b, 1, -1))
    counts = [(int((subset & (side == s)).sum()), int((subset & (side == s) & support).sum()))
              for s in (0, 1)]
    block, groups = strata(data.x.values, data.y.values, data.height.values, data.coast.values, shift)
    unique, idx = np.unique(groups, return_index=True)
    lookup = pd.DataFrame({"block": block[idx], "coast": data.coast.values[idx],
                           "alt20": data.height.values[idx]//20}, index=unique)
    parts = []
    for i, p in enumerate(passes):
        g = differences(lst[i], groups, side, valid[i] & support & subset)
        if not g.empty:
            parts.append(g.join(lookup).assign(date=p["date"], pass_id=p["pass_id"]))
    details = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    days = daily_blocks(details)
    row = summarize(days, shift, counts)
    for arm, (total, k) in zip(("a", "b"), counts):
        row["target_"+arm], row["observed_"+arm] = total, k
    return row, details
