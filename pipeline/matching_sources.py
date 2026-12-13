"""Stage 11B. New Earth Engine sources on the pre-thermal search rectangle."""
from dataclasses import asdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
from pathlib import Path
import json

import ee
import numpy as np

from pipeline.environment import SRTM, worldcover, JRC_WATER, WORLDCOVER_2020, WORLDCOVER_2021
from pipeline.experiment import save_json
from pipeline.experiment_grid import Grid, read_raster
from pipeline.expanded_evidence import read_json, save_npz
from pipeline.reference_evidence import RIVERS
from pipeline.reference_validation import sha
from pipeline.rural_reference import _static_mask
from pipeline.validation_grid import initialize

DEM = "COPERNICUS/DEM/GLO30_2024_1"
LCZ = "RUB/RUBCLIM/LCZ/global_lcz_map/latest"
SAR = "COPERNICUS/S1_GRD"
ORBITS = (6, 72, 79, 145)
SEASONS = {"warm": ("01-01", "04-01"), "cool": ("06-01", "09-01")}


def grid_at(root):
    return Grid(**read_json(root/"results/stage09/expansion/expanded_manifest.json")["grid"])


def cache(root):
    return root / "results/stage11b_cache"


def rectangle(grid):
    left, right, bottom, top = grid.extent
    return ee.Geometry.Rectangle([left, bottom, right, top], grid.crs, False)


def tiles(grid, size):
    for row in range(0, grid.height, size):
        for col in range(0, grid.width, size):
            yield row, col, grid.window(row, col, min(size, grid.height-row),
                                        min(size, grid.width-col))


def terrain(grid):
    area = rectangle(grid)
    dem = ee.ImageCollection(DEM).filterBounds(area).sort("system:index")
    zones = ee.ImageCollection(LCZ).filterBounds(area).sort("system:index")
    ids = ee.Dictionary({"dem": dem.aggregate_array("system:index"),
                         "lcz": zones.aggregate_array("system:index")}).getInfo()
    z = dem.select("DEM").mosaic()
    s = ee.Image(SRTM).select("elevation")
    rivers = ee.FeatureCollection(RIVERS).filterBounds(area.buffer(100000))
    river = rivers.distance(100000, 100).divide(1000)
    image = ee.Image.cat([
        s.rename("srtm"), z.rename("copernicus"), ee.Terrain.slope(s).rename("slope"),
        river.rename("river"), zones.select("LCZ_Filter").mosaic().rename("lcz"),
        worldcover().rename("wc"), worldcover(WORLDCOVER_2020).rename("wc20"),
    ])
    return image.unmask(-9999, False).toFloat(), ids


def static(grid):
    projection = ee.Projection(grid.crs).atScale(grid.scale)
    built = worldcover().eq(50).reduceResolution(ee.Reducer.max(), maxPixels=4096).reproject(projection)
    return ee.Image.cat([_static_mask(grid).rename("vegetated").unmask(0, False),
                         built.unmask(1, False).rename("built")]).uint8(), {}


def radar(grid, orbit):
    source = (ee.ImageCollection(SAR).filterBounds(rectangle(grid))
              .filter(ee.Filter.eq("instrumentMode", "IW"))
              .filter(ee.Filter.eq("resolution_meters", 10))
              .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VH"))
              .filter(ee.Filter.listContains("transmitterReceiverPolarisation", "VV"))
              .filter(ee.Filter.eq("relativeOrbitNumber_start", orbit)))
    images, ids = [], {}
    for season, (start, end) in SEASONS.items():
        scenes = source.filterDate("2023-"+start, "2023-"+end).sort("system:index")
        items = scenes.aggregate_array("system:index").getInfo()
        ids[season] = items
        days = sorted({item.split("_")[4][:8] for item in items})
        if not days:
            raise ValueError(f"No SAR acquisitions for {orbit} {season}")
        def prepare(i):
            angle = i.select("angle")
            bands = i.select(["VV", "VH"])
            return bands.updateMask(angle.gte(30).And(angle.lte(45))).updateMask(
                bands.mask().reduce(ee.Reducer.min()))
        daily = ee.ImageCollection.fromImages([
            scenes.filter(ee.Filter.stringContains("system:index", "_"+day+"T"))
            .map(prepare).mosaic() for day in days])
        def dark(image):
            return image.select("VV").lt(-17).And(image.select("VH").lt(-24))
        images.extend([daily.median().rename([season+"_vv", season+"_vh"]).unmask(-9999, False),
                       daily.select("VV").count().rename(season+"_n").unmask(0, False),
                       daily.map(dark).sum().rename(season+"_dark").unmask(0, False)])
    return ee.Image.cat(images).toFloat(), ids


@lru_cache(maxsize=10)
def stack(grid, name):
    initialize()
    if name == "terrain":
        return terrain(grid)
    if name == "static":
        return static(grid)
    return radar(grid, int(name.split("_")[1]))


def tile_job(root, name, window):
    folder = cache(root)
    path = folder/f"{name}_{window.west}_{window.north}.npz"
    meta = path.with_suffix(".json")
    grid = grid_at(root)
    if not path.exists() or not meta.exists():
        image, ids = stack(grid, name)
        values = read_raster(image, window)
        save_npz(path, {k: values[k] for k in values.dtype.names})
        save_json(meta, {"window": asdict(window), "ids": ids, "sha256": sha(path),
                         "source_code": sha(Path(__file__))})
    check = read_json(meta)
    if (check["window"] != asdict(window) or check["sha256"] != sha(path)
            or check["source_code"] != sha(Path(__file__))):
        raise ValueError("Stale cache: "+path.name)
    return path


def tasks(grid):
    for name in ("terrain", "static", *[f"sar_{i}" for i in ORBITS]):
        for row, col, window in tiles(grid, 400 if name == "static" else 800):
            yield name, row, col, window


def fetch(root):
    cache(root).mkdir(parents=True, exist_ok=True)
    jobs = list(tasks(grid_at(root)))
    with ProcessPoolExecutor(max_workers=5) as pool:
        futures = [pool.submit(tile_job, root, name, w) for name, _, _, w in jobs]
        for i, future in enumerate(as_completed(futures), 1):
            print(i, len(jobs), future.result().name, flush=True)


def load_maps(root):
    fields, metadata = {}, {}
    grid = grid_at(root)
    for name, row, col, window in tasks(grid):
        path = tile_job(root, name, window)
        info = read_json(path.with_suffix(".json"))
        if name in metadata and metadata[name] != info["ids"]:
            raise ValueError("Catalogue changed within extraction")
        metadata[name] = info["ids"]
        with np.load(path, allow_pickle=False) as arrays:
            for key, v in arrays.items():
                band = name+"_"+key if name.startswith("sar") else key
                if band not in fields:
                    fields[band] = np.empty((grid.height, grid.width), v.dtype)
                fields[band][row:row+window.height, col:col+window.width] = v
    return fields, metadata


if __name__ == "__main__":
    fetch(Path.cwd())
