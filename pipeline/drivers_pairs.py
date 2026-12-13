"""12B. Match without using temperatures, then evaluate simultaneous paired differences."""
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

from pipeline.urban_contrasts import daily_blocks, by_block, day_support

GEO = {"fraction": .10, "broad": 1., "channel": 1., "river": 1.}
RULES = {"stratum": {}, "physical": GEO, "moisture": {**GEO, "ndmi": .05},
         "soil": {**GEO, "bsi": .05}, "joint": {**GEO, "ndmi": .05, "bsi": .05}}


def admissible(values, low, high, rule):
    costs = np.zeros((len(low), len(high)))
    if rule != "stratum":
        lc = values["lcz"]
        costs[(lc[low, None] != lc[high]) | (lc[low, None] <= 0)] = np.inf
    for k, margin in RULES[rule].items():
        v = values[k].astype(float, copy=False)
        gap = np.abs(v[low, None]-v[high])/margin
        costs += np.where(gap <= 1 + 1e-7, gap, np.inf)
    return costs


def assign(costs):
    # One forbidden link costs more than every feasible edge in a solution combined.
    good = np.isfinite(costs)
    if not good.any():
        return np.array([], dtype=int), np.array([], dtype=int)
    penalty = (costs[good].max()+1)*(min(costs.shape)+1)
    ia, ib = linear_sum_assignment(np.where(good, costs, penalty))
    take = good[ia, ib]
    return ia[take], ib[take]


def audit(frame, period, land):
    values = {k: frame[k].to_numpy() for k in ("lcz", *RULES["joint"])}
    valid = period.valid("PRIMARY")[:, land]
    temp = period.lst[:, land]
    dates = [p["date"] for p in period.passes]
    support = frame.complete & (day_support(valid, dates) >= 3)
    results, details = [], []
    for sector in ("NORTH", "SOUTH", "ISLAND"):
        base = frame[support & (frame.sector == sector)]
        strata = []
        for key, part in base.groupby(["block", "alt20", "coast"]):
            low = part.index[part.ndvi == "low"].to_numpy()
            high = part.index[part.ndvi == "high"].to_numpy()
            if min(len(low), len(high)) >= 5:
                strata.append((key, low, high))
        for rule in RULES:
            rows, total, max_pairs = [], 0, 0
            used_low, used_high = set(), set()
            for (block, alt, coast), low, high in strata:
                costs = admissible(values, low, high, rule)
                n = len(assign(costs)[0])
                max_pairs += n
                if n < 5:
                    continue
                for i, p in enumerate(period.passes):
                    a, b = np.flatnonzero(valid[i, low]), np.flatnonzero(valid[i, high])
                    if min(len(a), len(b)) < 5:
                        continue
                    u, v = assign(costs[np.ix_(a, b)])
                    if len(u) < 5:
                        continue
                    left, right = low[a[u]], high[b[v]]
                    used_low.update(left)
                    used_high.update(right)
                    total += len(left)
                    rows.append({"block": block, "alt20": alt, "coast": coast, "date": p["date"],
                                 "pass_id": p["pass_id"], "sector": sector, "rule": rule,
                                 "pairs": len(left), "delta": np.median(temp[i, left]-temp[i, right]),
                                 **{k: np.mean(np.abs(values[k][left]-values[k][right]))
                                    for k in RULES["joint"]}})
            details.extend(rows)
            days = daily_blocks(pd.DataFrame(rows))
            kept = by_block(days)
            blocks = kept.index.to_numpy()
            regions = {((x//10000*2000+1000)//5000, (x%10000*2000+1000)//5000) for x in blocks}
            nd = days[days.block.isin(blocks)].date.nunique()
            results.append({"sector": sector, "rule": rule, "low": int((base.ndvi=="low").sum()),
                            "high": int((base.ndvi=="high").sum()), "possible_pairs": max_pairs,
                            "pair_events": total, "low_used": len(used_low), "high_used": len(used_high),
                            "blocks": len(blocks), "regions": len(regions), "dates": nd,
                            "spatial_support": len(blocks) >= 10 and len(regions) >= 3 and nd >= 5,
                            "median_c": kept["median"].median() if len(blocks) else None,
                            "positive": int((kept["median"] > 0).sum())})
    return pd.DataFrame(results), pd.DataFrame(details)


def detector_audit(data, folder):
    # Use the sampling design only. Never add pseudo-labels to the blind sheet.
    blank = pd.read_csv(folder/"review_sample.csv", usecols=["id", "x", "y"])
    key = pd.read_csv(folder/"sampling_key.csv")
    sample = blank.merge(key, on="id", validate="1:1").merge(
        data, on=["x", "y", "sector", "built"], validate="1:1")
    if len(sample) != 270 or sample.block.isna().any():
        raise ValueError("Review sample changed")
    results, spatial = [], []
    for sector, part in data.groupby("sector"):
        sel = sample[sample.sector == sector]
        w = 1/sel.probability
        if not np.isclose(w.sum(), len(part)):
            raise ValueError("Design weights do not recover population")
        for k in ("n75", "n90"):
            for metric in ("any", "agreement"):
                def indicator(d):
                    present = d[k] > 0
                    return present if metric == "any" else present == d.daily
                variance = 0.
                for _, group in sel.groupby("built"):
                    n, N = len(group), int(group.population.iloc[0])
                    variance += (N/len(part))**2 * (1-n/N) * indicator(group).var(ddof=1)/n
                results.append({"sector": sector, "threshold": k, "metric": metric,
                                "sampling_se_pp": 100*np.sqrt(variance),
                                "cells": len(part), "sample": len(sel),
                                "blocks_sampled": sel.block.nunique(),
                                "weighted_pct": 100*np.average(indicator(sel), weights=w),
                                "population_pct": 100*indicator(part).mean()})
            for block, g in part.groupby("block"):
                spatial.append({"sector": sector, "block": block, "threshold": k, "cells": len(g),
                                "dw10": g.daily.sum(), "detected": (g[k] > 0).sum(),
                                "both": (g.daily & (g[k] > 0)).sum()})
    return pd.DataFrame(results), pd.DataFrame(spatial)
