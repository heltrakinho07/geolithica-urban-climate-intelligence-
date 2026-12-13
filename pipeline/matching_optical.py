"""Optical history, one observation per UTC date, separate from thermal QA."""
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from hashlib import sha256
from pathlib import Path

import ee
import numpy as np

from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.expanded_evidence import windows, read_json, save_npz
from pipeline.landsat import clear_land_spectral_indices
from pipeline.matching_domain import domain
from pipeline.matching_sources import cache, grid_at, rectangle
from pipeline.reference_evidence import (_dw_source, _dw_annual, _optical_images,
                                         _sentinel_source, _sentinel_annual, OPTICAL_YEARS)
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize, ValidationGrid


def optical_folder(root, active):
    digest = sha256(active.tobytes())
    for name in ("matching_optical", "landsat", "reference_evidence", "matching_sources"):
        digest.update((root/"pipeline"/(name+".py")).read_bytes())
    return cache(root) / digest.hexdigest()[:16]


def daily(source):
    def stamp(img):
        return img.set("utc_day", img.date().format("YYYY-MM-dd"))
    dated = source.map(stamp)
    days = dated.aggregate_array("utc_day").distinct().sort()
    return ee.ImageCollection.fromImages(days.map(
        lambda d: dated.filter(ee.Filter.eq("utc_day", d)).sort("system:index").mosaic()))


def spectral(scene):
    x = clear_land_spectral_indices(scene)
    common = x.mask().reduce(ee.Reducer.min()).And(x.abs().reduce(ee.Reducer.max()).lte(1))
    return x.updateMask(common).copyProperties(scene, ["system:time_start"])


def annual(source, year, name, context):
    if name == "dw":
        return _dw_annual(daily(source.select(["built", "label"])), year, context)
    if name == "s2":
        def clear(i):
            scl = i.select("SCL")
            return i.updateMask(scl.eq(4).Or(scl.eq(5)))
        return _sentinel_annual(daily(source.map(clear).select(["SCL", "B4", "B8", "B11"])), year)
    series = daily(source.map(spectral))
    return series.median().rename([f"ndvi{year}", f"ndmi{year}"]).toFloat().addBands(
        series.select("NDVI").count().unmask(0, False).rename(f"ln{year}").uint16())


def batches():
    for name in ("dw", "ls", "s2"):
        years = (2025, 2026) if name == "s2" else OPTICAL_YEARS
        for i in range(0, len(years), 2):
            yield name, years[i:i+2]


@lru_cache(maxsize=1)
def worker(root, folder):
    initialize()
    with np.load(folder/"locations.npz") as f:
        active = f["active"]
    blank = np.zeros_like(active)
    return ValidationGrid(grid_at(root), blank, blank, active)


def extract(root, folder, name, years):
    prefix = folder/f"{name}_{years[0]}"
    path, info = prefix.with_suffix(".npz"), prefix.with_suffix(".json")
    if info.exists() and path.exists() and read_json(info)["sha256"] == sha(path):
        return path.name
    context = worker(root, folder)
    active = context.active
    source_fn = {"dw": _dw_source, "ls": _optical_images, "s2": _sentinel_source}[name]
    sources = {y: source_fn(rectangle(context.grid), y) for y in years}
    ids = ee.Dictionary({str(y): src.aggregate_array("system:index").sort()
                         for y, src in sources.items()}).getInfo()
    fields = {}
    for window, idx, rr, cc in windows(active, 140 if name == "s2" else 360):
        tile = context.grid.window(*window)
        if name == "s2":
            stacks = [annual(sources[y].filterBounds(rectangle(tile).buffer(200)),
                             y, name, context) for y in years]
        else:
            stacks = [ee.Image.cat([annual(sources[y], y, name, context) for y in years])]
        for stack in stacks:
            pixels = read_raster(stack, tile)[rr, cc]
            for k in pixels.dtype.names:
                if k not in fields:
                    fields[k] = np.empty(int(active.sum()), dtype=pixels[k].dtype)
                fields[k][idx] = pixels[k]
    save_npz(path, fields)
    save_json(info, {"sha256": sha(path), "ids": ids})
    return path.name


def fetch(root):
    *_, candidates = domain(root, for_optical=True)
    active = np.logical_or.reduce(list(candidates.values()))
    folder = optical_folder(root, active)
    folder.mkdir(exist_ok=True, parents=True)
    save_npz(folder/"locations.npz", {"active": active})
    with ProcessPoolExecutor(max_workers=5) as pool:
        jobs = [pool.submit(extract, root, folder, k, years) for k, years in batches()]
        errors = []
        for job in as_completed(jobs):
            try:
                print(job.result(), flush=True)
            except Exception as exc:
                print("Error:", exc, flush=True)
                errors.append(exc)
        if errors:
            raise RuntimeError("Incomplete optical data") from errors[0]


def load_optical(root, active):
    folder = optical_folder(root, active)
    fields, sources = {}, {}
    with np.load(folder/"locations.npz", allow_pickle=False) as loc:
        if not np.array_equal(active, loc["active"]):
            raise ValueError("Optical support changed")
    for name, years in batches():
        key = f"{name}_{years[0]}"
        meta = read_json(folder/(key+".json"))
        path = folder/(key+".npz")
        if meta["sha256"] != sha(path) or set(meta["ids"]) != set(map(str, years)):
            raise ValueError("Optical inventory mismatch")
        sources[key] = meta
        with np.load(path, allow_pickle=False) as a:
            fields.update(dict(a))
    return fields, sources


if __name__ == "__main__":
    fetch(Path.cwd())
