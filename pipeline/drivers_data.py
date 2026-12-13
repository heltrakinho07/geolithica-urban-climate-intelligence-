"""Join stage 12 observations on the unchanged municipal land support."""
from pathlib import Path
import numpy as np
import pandas as pd

from pipeline.drivers_sources import FEATURES, read
from pipeline.expanded_evidence import read_json
from pipeline.intraurban import population
from pipeline.matching_sources import load_maps, grid_at
from pipeline.matching_domain import hydro
from pipeline.reference_validation import sha
from pipeline.thermal_passages import load_period, _cache_path
from pipeline.validation_grid import _map_on_grid


def static(root, c):
    data, meta = population(root, c)
    prior = read_json(root/"results/stage12a/manifest.json")
    if prior["optical"] != meta:
        raise ValueError("Optical evidence differs from 12A")
    for k, digest in prior["inputs"].items():
        if sha(root/k) != digest:
            raise ValueError(f"Changed 12A dependency {k}")
    grid = grid_at(root)
    fields, _ = load_maps(root)
    fields.update(hydro(fields["wc"], grid))
    for k in ("broad", "channel", "river", "slope", "ocean_side"):
        data[k] = _map_on_grid(grid, c.grid, fields[k])[c.land]
        if not (np.isfinite(data[k]) & (data[k] >= 0)).all():
            raise ValueError("Missing geography")
    data["block"] = data.x//2000*10000 + data.y//2000
    data["alt20"] = data.height//20
    return data


def annual(root, c, frame, year):
    previous = read_json(root/"results/stage12a/manifest.json")
    key = previous["archive"][f"{year}-cool"]
    if sha(_cache_path(root, c, year, "cool")) != key["sha256"]:
        raise ValueError("Changed thermal archive")
    period = load_period(root, c, year, "cool")
    if period.passes != key["passes"]:
        raise ValueError("Acquisition mismatch")
    raw, sr = read(root, c, year, "sr")
    dw, dm = read(root, c, year, "dw")
    if year == 2025 and sr["ids"] != previous["optical"]["s2"]["ids"]:
        raise ValueError("Changed 2025 catalogue")
    for support in (raw["sr_support"], dw["dw_support"]):
        if not ((0 <= support) & (support <= 1)).all():
            raise ValueError("Invalid optical coverage")
    valid = raw["sr_support"] >= .90
    data = frame.copy()
    for name in FEATURES:
        v = raw[name].astype(float)
        if not (np.isfinite(v[valid]) & (np.abs(v[valid]) <= 1)).all():
            raise ValueError("Invalid spectral index")
        data[name] = np.where(valid, v, np.nan)
    if not np.allclose(data.ndmi[valid], -data.ndbi[valid], atol=1e-6, rtol=0):
        raise ValueError("NDMI/NDBI contradiction")
    data["fraction"] = np.where(dw["dw_support"] >= .90, dw["built"], np.nan)
    data["complete"] = valid & data.fraction.notna()
    data["year"] = year
    records = []
    for sector, d in data.groupby("sector"):
        sel = d[d.complete]
        row = {"year": year, "sector": sector, "cells": len(d), "sr": d.ndvi20.count(),
               "dw": d.fraction.count(), "complete": len(sel),
               "ndmi_ndbi_error": (sel.ndmi + sel.ndbi).abs().max()}
        for k in (*FEATURES, "fraction"):
            row[k] = sel[k].median()
        for a, b in (("ndvi20","bsi"), ("ndvi20","ndmi"), ("ndmi","bsi")):
            row[a+"_"+b+"_rho"] = sel[a].corr(sel[b], method="spearman")
        records.append(row)
    return data, period, {"s2": sr, "dw": dm, "thermal": key}, records


if __name__ == "__main__":
    from pipeline.validation_grid import validation_grid
    from pipeline.drivers_pairs import audit, detector_audit
    root = Path.cwd()
    c = validation_grid(root)
    f = static(root, c)
    d, p, _, stats = annual(root, c, f, 2025)
    print(pd.DataFrame(stats).round(3).to_string(index=False))
    print(detector_audit(f, root/"results/stage12a")[0].round(2).to_string(index=False))
    print(audit(d, p, c.vector(c.land))[0].round(3).to_string(index=False))
