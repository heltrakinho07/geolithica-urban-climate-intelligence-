"""Isolated Earth Engine acquisition for the reserved 2022 cool season."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from pipeline.drivers_sources import FEATURES, extract, read
from pipeline.expanded_evidence import read_json
from pipeline.experiment import save_json
from pipeline.reference_validation import sha
from pipeline.thermal_passages import _cache_path, load_period
from pipeline.validation_grid import initialize, validation_grid

YEAR = 2022


def acquire(root):
    context = validation_grid(root)
    work = root/"results/stage12c_cache"
    (work/"results").mkdir(parents=True, exist_ok=True)
    if (work/"inventory.json").exists():
        reserved(root, context, None)
        return
    initialize()
    with ThreadPoolExecutor(2) as pool:
        future = pool.submit(load_period, work, context, YEAR, "cool")
        for kind in ("sr", "dw"):
            extract(work, context, YEAR, kind)
        p = future.result()
    save_json(work/"inventory.json", {
        "thermal": {"sha256": sha(_cache_path(work, context, YEAR, "cool")), "passes": p.passes},
        "s2": read(work, context, YEAR, "sr")[1], "dw": read(work, context, YEAR, "dw")[1]})


def reserved(root, context, frame):
    work = root/"results/stage12c_cache"
    info = read_json(work/"inventory.json")
    if info["thermal"]["sha256"] != sha(_cache_path(work, context, YEAR, "cool")):
        raise ValueError("Changed thermal archive")
    period = load_period(work, context, YEAR, "cool")
    sr, a = read(work, context, YEAR, "sr")
    dw, b = read(work, context, YEAR, "dw")
    if a != info["s2"] or b != info["dw"] or info["thermal"]["passes"] != period.passes:
        raise ValueError("Reserved archive changed")
    if frame is None:
        return
    data = frame.copy()
    for k in FEATURES:
        data[k] = np.where(sr["sr_support"] >= .90, sr[k].astype(float), np.nan)
        if not data[k].dropna().between(-1, 1).all():
            raise ValueError(k)
    np.testing.assert_allclose(data.ndmi, -data.ndbi, atol=1e-6, rtol=0, equal_nan=True)
    data["fraction"] = np.where(dw["dw_support"] >= .90, dw["built"], np.nan)
    data["complete"] = data[list(FEATURES)+["fraction"]].notna().all(axis=1)
    data["year"] = YEAR
    return data, period, info


if __name__ == "__main__":
    acquire(Path.cwd())
