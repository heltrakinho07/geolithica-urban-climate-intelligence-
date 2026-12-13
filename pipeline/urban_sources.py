"""12A. Extract optical fractions and an external building detection proxy."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path

import json
from hashlib import sha256

import ee
import numpy as np

from pipeline.expanded_evidence import read_json, save_npz
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.matching_optical import daily
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize, validation_grid

OB = "GOOGLE/Research/open-buildings/v3/polygons"
S2 = "COPERNICUS/S2_SR_HARMONIZED"
DW = "GOOGLE/DYNAMICWORLD/V1"


def proxy(window):
    # Sum detections at centroids. A zero denotes no detections at the threshold.
    from pipeline.matching_sources import rectangle
    src = ee.FeatureCollection(OB).filterBounds(rectangle(window).buffer(500))
    def point(f):
        score = f.getNumber("confidence")
        return ee.Feature(f.geometry().centroid(1), {"n75": score.gte(.75), "n90": score.gte(.90)})
    points = src.filter(ee.Filter.gte("confidence", .75)).map(point)
    counts = ee.Image.cat([points.reduceToImage([k], ee.Reducer.sum()).rename(k)
                           for k in ("n75", "n90")])
    return counts.unmask(0, False).toInt32()


def optical(context, name):
    g = context.grid
    fine = ee.Projection(g.crs, [10, 0, g.west, 0, -10, g.north])
    coarse = ee.Projection(g.crs, [100, 0, g.west, 0, -100, g.north])
    source = ee.ImageCollection(name).filterBounds(context.rectangle()).filterDate(
        "2025-06-01", "2025-09-01")
    def evidence(i):
        if name == DW:
            band = i.select("built").gte(.6).And(i.select("label").eq(6))
        else:
            scl = i.select("SCL")
            band = i.normalizedDifference(["B8", "B4"]).updateMask(
                scl.eq(4).Or(scl.eq(5)))
        return band.rename("value").toFloat().copyProperties(i, ["system:time_start"])
    col = daily(source.map(evidence))
    count = col.count().setDefaultProjection(fine)
    valid = count.gte(3)
    def fraction(image):
        return image.toFloat().setDefaultProjection(fine).reduceResolution(
            ee.Reducer.mean(), maxPixels=256).reproject(coarse)
    if name == DW:
        v = fraction(col.mean().setDefaultProjection(fine).gte(.3).And(valid).unmask(0, False))
        key = "built"
    else:
        v = fraction(col.median().setDefaultProjection(fine).updateMask(valid)).unmask(-9999, False)
        key = "ndvi"
    image = v.rename(key).addBands(fraction(valid.unmask(0, False)).rename(key+"_support"))
    return image, {"source": name, "ids": source.aggregate_array("system:index").sort().getInfo()}


def folder(root):
    return root/"results/stage12a_cache"


def load(root, c, key):
    p = folder(root)/(key+".npz")
    meta = read_json(p.with_suffix(".json"))
    if meta["sha256"] != sha(p) or meta["grid"] != asdict(c.grid) or meta["source_hash"] != sha(Path(__file__)):
        raise ValueError("Changed 12A inputs")
    with np.load(p, allow_pickle=False) as f:
        if not np.array_equal(f["cells"], np.flatnonzero(c.land)):
            raise ValueError("Mismatched municipal land")
        return {k: f[k] for k in f.files if k != "cells"}, meta


def fetch(root, c, key, tile=100):
    p = folder(root)/(key+".npz")
    if p.with_suffix(".json").exists():
        load(root, c, key)
        return
    image, info = ((None, {"source": OB, "thresholds": [.75, .90]}) if key == "buildings"
                   else optical(c, DW if key=="dw" else S2))
    grid = c.grid
    rr, cc = np.nonzero(c.land)
    tiles = np.unique(np.column_stack([rr//tile, cc//tile]), axis=0)
    stamp = sha256(json.dumps([info, asdict(grid), sha(Path(__file__))], sort_keys=True).encode()).hexdigest()
    data = {"cells": np.flatnonzero(c.land)}
    def read(coords):
        i, j = (int(a*tile) for a in coords)
        window = grid.window(i, j, min(tile, grid.height-i), min(tile, grid.width-j))
        part = p.with_name(f"{key}_{stamp[:12]}_{tile}_{i}_{j}.npz")
        select = (rr >= i) & (rr < i+tile) & (cc >= j) & (cc < j+tile)
        if not part.exists():
            x = read_raster(proxy(window) if key == "buildings" else image, window)[rr[select]-i, cc[select]-j]
            save_npz(part, {**{k: x[k] for k in x.dtype.names}, "cells": data["cells"][select]})
        with np.load(part, allow_pickle=False) as saved:
            if not np.array_equal(saved["cells"], data["cells"][select]):
                raise ValueError("Location mismatch")
            return select, {k: saved[k] for k in saved.files if k != "cells"}
    with ThreadPoolExecutor(5) as pool:
        for i, (select, values) in enumerate(pool.map(read, tiles)):
            for name, v in values.items():
                if name not in data:
                    data[name] = np.empty(rr.size, dtype=v.dtype)
                data[name][select] = v
            print(key, i+1, len(tiles), flush=True)
    save_npz(p, data)
    save_json(p.with_suffix(".json"), {**info, "grid": asdict(grid), "sha256": sha(p),
                                       "source_hash": sha(Path(__file__))})


if __name__ == "__main__":
    root = Path.cwd()
    folder(root).mkdir(exist_ok=True)
    initialize()
    context = validation_grid(root)
    import sys
    for key in sys.argv[1:] or ("buildings", "dw", "s2"):
        if key not in ("buildings", "dw", "s2"):
            raise ValueError(key)
        fetch(root, context, key, 50 if key == "buildings" else 100)
