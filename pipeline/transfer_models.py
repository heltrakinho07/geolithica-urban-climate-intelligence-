"""12C. Hold out whole years and geographical areas before calculating reference temperatures."""
import warnings

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression

from pipeline.drivers_models import BASE, LCZ, SEED, SETS, centred, partition

MODELS = ("zero", "OLS_full", "RF_full", "XGB_full", "OLS_ndmi", "RF_ndmi", "XGB_ndmi")
TRAIN = (2023, 2025)
TEST = (2026, 2022)


def split(data, sector, fold):
    xy = data[["x","y"]].to_numpy()
    south = data.sector.eq("SOUTH").to_numpy()
    if sector == "SOUTH":
        fit, hold, nearest = partition(xy[south], fold, 2000)
        train, test = np.zeros(len(data), bool), np.zeros(len(data), bool)
        train[south], test[south] = fit, hold
    elif sector == "NORTH":
        test = data.sector.eq("NORTH").to_numpy()
        distance = cKDTree(xy[test]).query(xy)[0]
        train = south & (distance >= 2000)
        nearest = float(distance[train].min())
    else:
        raise ValueError(sector)
    if nearest < 2000 or np.any(train & test) or not south[train].all():
        raise ValueError("Geographic overlap")
    return train, test, nearest


def response(temp, dates, train):
    """Exact 12B anomaly and two medians needed to reconstruct seasonal absolute LST."""
    target, records = centred(temp, dates, train)
    obs, ref = {}, {}
    for v, d, (_, admitted, centre) in zip(temp, dates, records, strict=True):
        if admitted:
            obs.setdefault(d, []).append(v)
            ref.setdefault(d, []).append(np.where(np.isfinite(v), centre, np.nan))
    if not obs:
        return target, target.copy(), target.copy(), np.zeros(len(train), int), records
    def days(data):
        return np.stack([np.nanmedian(v, axis=0) for v in data.values()])
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        daily = days(obs)
        n = np.isfinite(daily).sum(axis=0)
        observed, reference = np.nanmedian(daily, axis=0), np.nanmedian(days(ref), axis=0)
    if not np.array_equal(n >= 3, np.isfinite(target)):
        raise ValueError("Date alignment failed")
    observed[n < 3], reference[n < 3] = np.nan, np.nan
    return target, observed, reference, n, records


def predict(fit, test):
    import xgboost as xgb
    y = fit.target.to_numpy()
    output = {"zero": np.zeros(len(test))}
    modal = "zone"+str(fit.lcz.mode().iloc[0])
    for key, cols in (("full", SETS["full"]), ("ndmi", BASE+LCZ+["ndmi"])):
        x, t = fit[cols].to_numpy(float), test[cols].to_numpy(float)
        if not (np.isfinite(x).all() and np.isfinite(t).all() and np.isfinite(y).all()):
            raise ValueError("Missing model input")
        keep = (np.ptp(x, axis=0) > 0) & (np.array(cols) != modal)
        ols = LinearRegression().fit(x[:, keep], y)
        rf = RandomForestRegressor(n_estimators=120, max_depth=6, min_samples_leaf=10,
                                   random_state=SEED, n_jobs=3).fit(x, y)
        boosted = xgb.XGBRegressor(n_estimators=120, max_depth=6, learning_rate=.05,
                                   min_child_weight=10, random_state=SEED, n_jobs=3,
                                   objective="reg:squarederror", tree_method="hist").fit(x, y)
        output["OLS_"+key] = ols.predict(t[:, keep])
        output["RF_"+key] = rf.predict(t)
        output["XGB_"+key] = boosted.predict(t).astype(float)
    return output


def run_models(study, land):
    baseline = study[2025][0]
    sizes, references, outputs = [], [], []
    for sector, fold in [("SOUTH", i) for i in range(4)]+[("NORTH", -1)]:
        train, test, nearest = split(baseline, sector, fold)
        parts = {}
        for year in TRAIN + TEST:
            frame, p = study[year]
            np.testing.assert_array_equal(baseline[["x", "y"]], frame[["x", "y"]])
            dates = [s["date"] for s in p.passes]
            if len({s["pass_id"] for s in p.passes}) != len(dates) or not all(
                    d.startswith((f"{year}-06-", f"{year}-07-", f"{year}-08-")) for d in dates):
                raise ValueError("Invalid Landsat period")
            temp = np.where(p.valid("PRIMARY")[:, land], p.lst[:, land], np.nan)
            target, observed, ref, n, records = response(temp, dates, train)
            eligible = train if year in TRAIN else test
            used = eligible & np.isfinite(target) & frame.complete.to_numpy()
            pars = {"sector": sector, "fold": fold, "year": year}
            for scene, (k, ok, location) in zip(p.passes, records, strict=True):
                references.append({**pars, "pass_id": scene["pass_id"], "date": scene["date"],
                                   "source_land": train.sum(), "observed": k, "used": ok,
                                   "reference_c": location})
            sizes.append({**pars, "land": eligible.sum(), "thermal": (eligible & (n >= 3)).sum(),
                          "used": used.sum(), "nearest_m": nearest})
            part = frame.loc[used].copy()
            part["target"], part["observed"], part["reference"] = target[used], observed[used], ref[used]
            part["days"], part["fold"] = n[used], fold
            for i, col in enumerate(LCZ):
                part[col] = part.lcz.eq(i).astype(int)
            parts[year] = part
        fit = pd.concat([parts[y] for y in TRAIN])
        hold = pd.concat([parts[y] for y in TEST]).copy()
        if set(fit.index) & set(hold.index) or fit.empty or hold.empty:
            raise ValueError("Invalid model partitions")
        hold["new_zone"] = ~hold.lcz.isin(fit.lcz)
        for model, values in predict(fit, hold).items():
            hold[model] = values
        hold["estimated"] = hold.reference + hold.RF_full
        hold["error"] = hold.RF_full - hold.target
        hold["absolute_error_signed"] = hold.estimated-hold.observed
        outputs.append(hold)
        print(sector, fold, len(fit), len(hold), flush=True)
    result = pd.concat(outputs)
    if result.duplicated(["year", "x", "y"]).any():
        raise ValueError("Repeated test centre")
    return result, pd.DataFrame(sizes), pd.DataFrame(references)
