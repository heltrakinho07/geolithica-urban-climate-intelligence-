"""Stage 10B. Read optical evidence and passage QA only on the stage 09 union."""
import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from dataclasses import asdict
from functools import lru_cache
from hashlib import sha256
import json
from pathlib import Path

import ee
import numpy as np

from pipeline.experiment import save_json, scene_manifest
from pipeline.experiment_grid import Grid, read_raster
from pipeline.landsat import seasonal_scenes
from pipeline.reference_evidence import (
    OPTICAL_YEARS, _dw_annual, _dw_source, _landsat_annual, _optical_images,
    _sentinel_annual, _sentinel_source, _static,
)
from pipeline.thermal_passages import _pass_image, group_passages
from pipeline.validation_grid import SCENARIOS, SECTORS, ValidationGrid, initialize


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def expansion(root):
    folder = root / "results/stage09/expansion"
    meta = read_json(folder / "expanded_manifest.json")
    grid = Grid(**meta["grid"])
    expected = {f"EXP_{s}_{q}_{b}" for s in SECTORS for q in SCENARIOS for b in range(1, 5)}
    with np.load(folder / "expanded_candidate_grid.npz", allow_pickle=False) as archive:
        if set(archive.files) != expected or grid.scale != 100 or grid.crs != "EPSG:32736":
            raise ValueError("Unexpected expansion grid or strata")
        masks = dict(archive)
    for mask in masks.values():
        if mask.shape != (grid.height, grid.width) or mask.dtype != np.bool_:
            raise ValueError("Invalid expansion mask")
    active = np.logical_or.reduce(list(masks.values()))
    if not active.any() or active.sum() != meta["distinct_candidate_cells"]:
        raise ValueError("Expansion inventory differs from union")
    blank = np.zeros_like(active)
    context = ValidationGrid(grid, blank, blank, active)
    return context, {key: mask[active] for key, mask in masks.items()}


def windows(active, size):
    """Tight, non-overlapping, integer-index windows with global vector offsets."""
    r, c = np.nonzero(active)
    for y in range(0, active.shape[0], size):
        for x in range(0, active.shape[1], size):
            idx = np.flatnonzero((r >= y) & (r < y+size) & (c >= x) & (c < x+size))
            if idx.size:
                row, col = int(r[idx].min()), int(c[idx].min())
                window = row, col, int(np.ptp(r[idx]))+1, int(np.ptp(c[idx]))+1
                yield window, idx, r[idx]-row, c[idx]-col


def cache_dir(root, context):
    key = sha256(json.dumps(asdict(context.grid), sort_keys=True).encode())
    key.update(context.active.tobytes())
    for name in ("expanded_evidence", "reference_evidence", "experiment_grid", "landsat",
                 "thermal_passages", "validation_grid", "rural_reference", "environment", "common"):
        key.update((root / "pipeline" / (name + ".py")).read_bytes())
    key.update((root / "data/raw/ne_10m_coastline.zip").read_bytes())
    return root / "results/stage10b_cache" / key.hexdigest()[:16]


def batches():
    for name in ("dw", "ls", "s2"):
        years = OPTICAL_YEARS if name != "s2" else (2025, 2026)
        for i in range(0, len(years), 2):
            yield name, years[i:i+2]
    for season in ("cool", "warm"):
        yield season, (2025,)


def build_image(context, name, years):
    area = context.rectangle()
    if name in ("cool", "warm"):
        source = seasonal_scenes(area, years[0], name)
        passes = group_passages(scene_manifest(source))
        if not passes:
            raise ValueError("Missing pilot catalogue")
        # One tier per sensor, path and UTC date, regardless of the number of WRS rows.
        return ee.Image.cat([_pass_image(source, p, i).select(f"t{i}")
                             for i, p in enumerate(passes)]), passes
    source_fn = {"dw": _dw_source, "ls": _optical_images, "s2": _sentinel_source}[name]
    sources = {str(y): source_fn(area, y) for y in years}
    ids = ee.Dictionary({y: src.aggregate_array("system:index") for y, src in sources.items()}).getInfo()
    images = []
    for y in years:
        src = sources[str(y)]
        if name == "dw":
            images.append(_dw_annual(src, y, context))
        elif name == "ls":
            images.append(_landsat_annual(src, y))
        else:
            images.append(_sentinel_annual(src, y))
    return ee.Image.cat(images), ids


@lru_cache(maxsize=1)
def worker_context(root):
    initialize()
    return expansion(root)[0]


def save_npz(path, fields):
    tmp = path.with_suffix(".part")
    with tmp.open("wb") as handle:
        np.savez_compressed(handle, **fields)
    tmp.replace(path)


def extract(root, folder, name, years):
    context = worker_context(root)
    label = f"{name}_{years[0]}"
    path = folder / (label + ".npz")
    meta = path.with_suffix(".json")
    if path.exists() and meta.exists():
        return label
    if name == "static":
        data, coast = _static(root, context)
        save_npz(path, data)
        save_json(meta, coast)
        return label
    image, ids = build_image(context, name, years)
    signature = sha256(json.dumps(ids, sort_keys=True).encode()).hexdigest()[:12]
    data = {}
    size = 360 if name == "dw" else 512
    for window, idx, rr, cc in windows(context.active, size):
        tile = folder / f"{label}_{signature}_{window[0]}_{window[1]}.npz"
        if not tile.exists():
            values = read_raster(image, context.grid.window(*window))[rr, cc]
            save_npz(tile, {key: values[key] for key in values.dtype.names})
        with np.load(tile, allow_pickle=False) as arrays:
            for key, values in arrays.items():
                if key not in data:
                    data[key] = np.empty(int(context.active.sum()), dtype=values.dtype)
                data[key][idx] = values
        print(label, window, flush=True)
    save_npz(path, data)
    save_json(meta, ids)
    return label


def fetch(root, workers=4):
    context, _ = expansion(root)
    folder = cache_dir(root, context)
    folder.mkdir(exist_ok=True, parents=True)
    tasks = [("static", (0,)), *batches()]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(extract, root, folder, *task) for task in tasks]
        errors = []
        for future in as_completed(jobs):
            try:
                print("Complete:", future.result(), flush=True)
            except Exception as exc:
                errors.append(exc)
                print("Failed:", exc, flush=True)
        if errors:
            raise RuntimeError("Incomplete extraction. Resume after checking errors.") from errors[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    parser.add_argument("--workers", type=int, choices=range(1, 7), default=4)
    args = parser.parse_args()
    fetch(args.root.resolve(), args.workers)
