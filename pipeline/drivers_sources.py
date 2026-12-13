"""12B. Daily optical composites, without access to thermal measurements."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from pathlib import Path
import hashlib
import json

import ee
import numpy as np

from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.expanded_evidence import read_json, save_npz
from pipeline.matching_optical import daily
from pipeline.reference_validation import sha
from pipeline.urban_sources import S2, DW, load
from pipeline.validation_grid import initialize, validation_grid

YEARS = (2023, 2025, 2026)
FEATURES = ("ndvi20", "ndmi", "ndbi", "bsi")


def ratios(n, r, blue, swir):
    return ((n-r)/(n+r), (n-swir)/(n+swir), (swir-n)/(swir+n),
            (swir+r-n-blue)/(swir+r+n+blue))


def spectral(i):
    # Average the four 10 m reflectances inside each native 20 m SWIR pixel.
    swir = i.select("B11").toFloat()
    bands = i.select(["B8", "B4", "B2"]).toFloat().reduceResolution(
        ee.Reducer.mean(), maxPixels=16).reproject(swir.projection())
    near, red, blue = [bands.select(b) for b in ("B8", "B4", "B2")]
    scl = i.select("SCL")
    good = scl.eq(4).Or(scl.eq(5)).And(near.add(red).gt(0)).And(near.add(swir).gt(0))
    a, b = swir.add(red), near.add(blue)
    values = [near.subtract(red).divide(near.add(red)), near.subtract(swir).divide(near.add(swir)),
              swir.subtract(near).divide(swir.add(near)), a.subtract(b).divide(a.add(b))]
    image = ee.Image.cat(values).rename(list(FEATURES)).toFloat()
    return image.updateMask(good.And(image.mask().reduce(ee.Reducer.min()))).copyProperties(
        i, ["system:time_start"])


def build(c, year, kind):
    grid = c.grid
    size = 20 if kind == "sr" else 10
    def projection(scale):
        return ee.Projection(grid.crs, [scale, 0, grid.west, 0, -scale, grid.north])
    src = S2 if kind == "sr" else DW
    scenes = ee.ImageCollection(src).filterBounds(c.rectangle()).filterDate(
        f"{year}-06-01", f"{year}-09-01")
    ids = scenes.aggregate_array("system:index").sort().getInfo()
    if not ids or not all(k.endswith(("T36JVR", "T36JVS")) for k in ids):
        raise ValueError("Check Sentinel coverage and CRS")
    def classified(i):
        return i.select("built").gte(.60).And(i.select("label").eq(6)).rename(
            "built").toFloat().copyProperties(i, ["system:time_start"])
    col = daily(scenes.map(spectral if kind == "sr" else classified))
    def fine(x):
        return x.setDefaultProjection(projection(size))
    def mean(x):
        return fine(x.toFloat()).reduceResolution(ee.Reducer.mean(), maxPixels=256).reproject(projection(100))
    valid = fine(col.select([0]).count()).gte(3)
    if kind == "sr":
        values = mean(fine(col.median()).updateMask(valid)).unmask(-9999, False)
    else:
        values = mean(fine(col.mean()).gte(.3).And(valid).unmask(0, False)).rename("built")
    return values.addBands(mean(valid.unmask(0, False)).rename(kind+"_support")), {
        "source": src, "grid": asdict(grid), "ids": ids, "year": year, "source_sha": sha(Path(__file__))}


def path(root, year, kind):
    return root/"results/stage12b_cache"/f"{year}_{kind}.npz"


def read(root, c, year, kind):
    if year == 2025 and kind == "dw":
        values, meta = load(root, c, "dw")
        return {"built": values["built"], "dw_support": values["built_support"]}, meta
    p = path(root, year, kind)
    meta = read_json(p.with_suffix(".json"))
    if (meta["sha256"] != sha(p) or meta["year"] != year or meta["grid"] != asdict(c.grid)
            or meta["source_sha"] != sha(Path(__file__)) or meta["source"] != (S2 if kind == "sr" else DW)):
        raise ValueError("Optical archive mismatch")
    with np.load(p, allow_pickle=False) as z:
        np.testing.assert_array_equal(z["cells"], np.flatnonzero(c.land))
        return {k: z[k] for k in z.files if k != "cells"}, meta


def extract(root, c, year, kind, tile=80):
    p = path(root, year, kind)
    p.parent.mkdir(exist_ok=True)
    if p.with_suffix(".json").exists() or (kind == "dw" and year == 2025):
        read(root, c, year, kind)
        return
    image, meta = build(c, year, kind)
    tag = hashlib.sha256(json.dumps(meta, sort_keys=True).encode()).hexdigest()[:16]
    r, col = np.where(c.land)
    coords = np.unique(np.column_stack([r//tile, col//tile]), axis=0)
    data = {"cells": np.flatnonzero(c.land)}
    def get(q):
        i, j = map(int, q*tile)
        ix = (r//tile == q[0]) & (col//tile == q[1])
        part = p.with_name(f"{tag}_{tile}_{i}_{j}.npz")
        if not part.exists():
            window = c.grid.window(i, j, min(tile, c.grid.height-i), min(tile, c.grid.width-j))
            s = read_raster(image, window)[r[ix]-i, col[ix]-j]
            save_npz(part, {"cells": data["cells"][ix], **{k: s[k] for k in s.dtype.names}})
        with np.load(part, allow_pickle=False) as f:
            np.testing.assert_array_equal(f["cells"], data["cells"][ix])
            return ix, {k: f[k] for k in f.files if k != "cells"}
    with ThreadPoolExecutor(5) as pool:
        for i, (select, vals) in enumerate(pool.map(get, coords)):
            for k, v in vals.items():
                data.setdefault(k, np.empty(r.size, v.dtype))[select] = v
            print(year, kind, i+1, len(coords), flush=True)
    save_npz(p, data)
    save_json(p.with_suffix(".json"), {**meta, "sha256": sha(p)})


if __name__ == "__main__":
    root = Path.cwd()
    initialize()
    context = validation_grid(root)
    for yr in (2025, 2023, 2026):
        for name in ("sr", "dw"):
            extract(root, context, yr, name)
