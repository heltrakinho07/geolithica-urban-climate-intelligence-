"""12B. Retrospective spatiotemporal evaluation on supported KaTembe cells only."""
import warnings

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.ensemble import RandomForestRegressor

SEED = 12027
BASE = ["height", "slope", "broad", "channel", "river", "ocean_side", "fraction"]
LCZ = [f"zone{i}" for i in range(18)]
SETS = {"base": BASE+LCZ, "spectral": BASE+LCZ+["ndmi", "bsi"],
        "full": BASE+LCZ+["ndmi", "bsi", "ndvi20"]}


def partition(xy, fold, buffer):
    """Remove every potential training centre within the test halo, in all years."""
    a, b = (xy//5000).T
    test = (a+2*b) % 4 == fold
    if not test.any():
        raise ValueError("Empty spatial holdout")
    distance = cKDTree(xy[test]).query(xy)[0]
    train = ~test & (distance >= buffer)
    if not train.any() or (test & train).any():
        raise ValueError("Invalid training footprint")
    return train, test, float(distance[train].min())


def centred(temp, dates, train):
    """Seasonal response. The same-day spatial baseline never uses test locations."""
    if temp.shape != (len(dates), len(train)) or not train.any():
        raise ValueError("Missing training territory")
    records, by_date = [], {}
    for t, d in zip(temp, dates):
        ref = t[train & np.isfinite(t)]
        admitted = len(ref) >= .30*train.sum()
        location = float(np.median(ref)) if admitted else None
        records.append((len(ref), admitted, location))
        if admitted:
            by_date.setdefault(d, []).append(t-location)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        if len(by_date) < 3:
            return np.full(len(train), np.nan), records
        daily = np.stack([np.nanmedian(v, axis=0) for v in by_date.values()])
        eligible = np.isfinite(daily).sum(0) >= 3
        target = np.full(len(train), np.nan)
        target[eligible] = np.nanmedian(daily[:, eligible], axis=0)
    return target, records


def metrics(actual, predicted):
    if not len(actual) or not np.isfinite([actual, predicted]).all():
        raise ValueError("Incomplete model evaluation")
    error = predicted-actual
    sse = float(np.sum(error**2))
    sst = float(np.sum((actual-actual.mean())**2))
    return {"n": len(actual), "mae": np.abs(error).mean(), "rmse": np.sqrt(sse/len(actual)),
            "bias": error.mean(), "r2": 1-sse/sst if sst > 0 else None}


def prepare(annual, land, buffer, fold):
    base = annual[2025][0]
    south = (base.sector=="SOUTH").to_numpy()
    xy = base.loc[south, ["x","y"]].to_numpy()
    train, test, nearest = partition(xy, fold, buffer)
    sets, centres, sizes = {}, [], []
    for year, (df, period) in annual.items():
        assert np.array_equal(xy, df.loc[df.sector=="SOUTH", ["x","y"]].to_numpy())
        part = df[south].copy()
        temp = np.where(period.valid("PRIMARY")[:, land][:, south], period.lst[:, land][:, south], np.nan)
        target, refs = centred(temp, [p["date"] for p in period.passes], train)
        for p, (count, eligible, loc) in zip(period.passes, refs, strict=True):
            centres.append({"buffer": buffer, "fold": fold, "year": year, "pass_id": p["pass_id"],
                            "reference_cells": train.sum(), "observed": count,
                            "admitted": eligible, "reference_c": loc})
        active = test if year == 2026 else train
        used = active & np.isfinite(target) & part.complete.to_numpy()
        if used.sum() < 100:
            raise ValueError("Insufficient supported train/test cells")
        sizes.append({"buffer": buffer, "fold": fold, "year": year, "eligible": int(used.sum()),
                      "land": int(active.sum()), "nearest_m": nearest})
        part["target"] = target
        part["region"] = part.x//5000*10000 + part.y//5000
        for i, col in enumerate(LCZ):
            part[col] = (part.lcz == i).astype(int)
        sets[year] = part[used]
    fit = pd.concat([sets[2023], sets[2025]])
    hold = sets[2026]
    if set(fit.region) & set(hold.region):
        raise ValueError("Train and test share a region")
    return fit, hold, centres, sizes


def score_models(fit, hold):
    import xgboost as xgb
    actual = hold.target.to_numpy()
    results = [("zero", "none", np.zeros_like(actual))]
    explanations = []
    for name, cols in SETS.items():
        x = fit[cols].to_numpy(float)
        t = hold[cols].to_numpy(float)
        if not np.isfinite(x).all() or not np.isfinite(t).all():
            raise ValueError("Missing predictors")
        for method in ("RF", "XGB"):
            if method == "RF":
                model = RandomForestRegressor(n_estimators=120, max_depth=6, min_samples_leaf=10,
                                              random_state=SEED, n_jobs=3)
            else:
                model = xgb.XGBRegressor(n_estimators=120, max_depth=6, learning_rate=.05,
                                         min_child_weight=10, random_state=SEED, n_jobs=3,
                                         objective="reg:squarederror", tree_method="hist")
            model.fit(x, fit.target.to_numpy())
            pred = model.predict(t).astype(float)
            results.append((method, name, pred))
            if method == "XGB" and name == "full":
                v = model.get_booster().predict(xgb.DMatrix(t), pred_contribs=True).astype(float)
                residual = float(abs(v.sum(1)-pred).max())
                if residual > 1e-4:
                    raise ValueError("TreeSHAP failed additivity")
                for k in BASE + ["lcz", "ndmi", "bsi", "ndvi20"]:
                    idx = [cols.index(a) for a in LCZ] if k == "lcz" else [cols.index(k)]
                    explanations.append({"feature": k, "n": len(t), "max_add_error": residual,
                                         "mean_abs": np.mean(abs(v[:, idx].sum(1)))})
    return results, explanations


def evaluate(annual, land):
    output = {k: [] for k in ("scores", "regions", "shap", "centres", "partitions")}
    for buffer in (1000, 2000):
        seen = set()
        pooled = {}
        for fold in range(4):
            pars = {"buffer": buffer, "fold": fold}
            fit, hold, centres, sizes = prepare(annual, land, buffer, fold)
            if seen.intersection(hold.index):
                raise ValueError("Repeated holdout cell")
            seen.update(hold.index)
            output["partitions"].extend(sizes)
            output["centres"].extend(centres)
            models, shap = score_models(fit, hold)
            output["shap"].extend({**pars, **s} for s in shap)
            actual = hold.target.to_numpy()
            for method, name, pred in models:
                pooled.setdefault((method, name), []).append(np.column_stack([actual, pred]))
                k = {**pars, "model": method, "features": name}
                output["scores"].append({**k, **metrics(actual, pred)})
                for region, idx in hold.groupby("region").indices.items():
                    output["regions"].append({**k, "region": region, **metrics(actual[idx], pred[idx])})
            print("Fold", buffer, fold, len(fit), len(hold), flush=True)
        for (method, name), rows in pooled.items():
            actual, pred = np.vstack(rows).T
            output["scores"].append({"buffer": buffer, "fold": -1, "model": method,
                                     "features": name, **metrics(actual, pred)})
    return {k: pd.DataFrame(v) for k, v in output.items()}
