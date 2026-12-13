"""Native availability in the six experimental years, without downloading LST."""
import argparse
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import sha256
from pathlib import Path

import ee
import numpy as np

from pipeline.expanded_evidence import cache_dir, expansion, save_npz, windows, worker_context
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.landsat import seasonal_scenes, surface_temperature_scenes
from pipeline.validation_grid import YEARS


def native_dir(root, context):
    code = sha256(Path(__file__).read_bytes()).hexdigest()[:12]
    return cache_dir(root, context) / ("native_" + code)


def native_scene(image):
    # Both bands must be present in one L2SP scene. Annual presence is binary.
    return (image.select("QA_PIXEL").bitwiseAnd(1).eq(0)
            .And(image.select("ST_B10").mask().gt(0))
            .And(image.select("ST_EMIS").mask().gt(0))
            .rename("available").uint8())


def extract(year, root, folder):
    path = folder / f"{year}.npz"
    info = path.with_suffix(".json")
    if path.exists() and info.exists():
        return year
    context = worker_context(root)
    area = context.rectangle()
    src = {s: surface_temperature_scenes(seasonal_scenes(area, year, s)) for s in ("warm", "cool")}
    scenes = ee.Dictionary({s: c.aggregate_array("LANDSAT_PRODUCT_ID")
                            for s, c in src.items()}).getInfo()
    if not any(scenes.values()):
        raise ValueError(f"No L2SP scenes in {year}")
    present = src["warm"].merge(src["cool"]).map(native_scene).max().unmask(0, False)
    values = np.empty(int(context.active.sum()), bool)
    for window, idx, rr, cc in windows(context.active, 640):
        raster = read_raster(present, context.grid.window(*window))
        values[idx] = raster["available"][rr, cc] == 1
    save_npz(path, {"available": values})
    save_json(info, scenes)
    print(year, int(values.sum()), flush=True)
    return year


def fetch_native(root, workers=2):
    folder = native_dir(root, expansion(root)[0])
    folder.mkdir(exist_ok=True, parents=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(partial(extract, root=root, folder=folder), YEARS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, default=Path("."))
    args = parser.parse_args()
    fetch_native(args.root.resolve())
