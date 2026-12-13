"""2024 season contrast for visual inspection of the frozen 10B cores."""
from pathlib import Path
from dataclasses import asdict

import ee
import numpy as np

from pipeline.experiment_grid import Grid, read_raster
from pipeline.expanded_evidence import save_npz, read_json
from pipeline.experiment import save_json
from pipeline.reference_evidence import SENTINEL
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize

# Equal 5 km frames centred on the three groups in stage 10B.
FRAMES = {"A": (474500, 7088000), "B": (453500, 7115000), "C": (441500, 7118500)}
SEASONS = {"warm": ("2024-01-01", "2024-04-01"), "cool": ("2024-06-01", "2024-09-01")}


def frame(key):
    x, y = FRAMES[key]
    return Grid("EPSG:32736", 20, x-2500, y+2500, 250, 250)


def prepare(scene):
    scl = scene.select("SCL")
    valid = scl.eq(4).Or(scl.eq(5)).Or(scl.eq(6))
    return scene.select(["B4", "B3", "B2", "B8"]).addBands(
        scl.eq(6).rename("water")).updateMask(valid)


def fetch(root):
    folder = Path(root) / "results/stage11_cache"
    folder.mkdir(exist_ok=True, parents=True)
    metadata = {}
    connected = False
    for key in FRAMES:
        grid = frame(key)
        left, right, bottom, top = grid.extent
        for season, interval in SEASONS.items():
            name = f"{key}_{season}"
            path = folder / f"{name}_2024.npz"
            meta = path.with_suffix(".json")
            if not meta.exists():
                if not connected:
                    initialize()
                    connected = True
                region = ee.Geometry.Rectangle([left, bottom, right, top], grid.crs, False)
                src = ee.ImageCollection(SENTINEL).filterDate(*interval).filterBounds(region)
                ids = sorted(src.aggregate_array("system:index").getInfo())
                dates = sorted({i[:8] for i in ids})
                if not dates:
                    raise ValueError("No imagery for " + name)
                daily = ee.ImageCollection.fromImages([
                    src.filter(ee.Filter.stringStartsWith("system:index", day))
                    .sort("system:index").map(prepare).mosaic() for day in dates])
                rgb = daily.select(["B4", "B3", "B2", "B8"]).median().toFloat()
                obs = daily.select("water").count().unmask(0).rename("n")
                water = daily.select("water").sum().unmask(0).rename("water")
                pixels = read_raster(rgb.addBands([obs, water]), grid)
                save_npz(path, {k: pixels[k] for k in pixels.dtype.names})
                save_json(meta, {"sha256": sha(path), "grid": asdict(grid),
                                 "collection": SENTINEL, "dates": list(interval), "ids": ids})
                print(name, len(dates), flush=True)
            info = read_json(meta)
            if (info["grid"] != asdict(grid) or info["dates"] != list(interval)
                    or info["sha256"] != sha(path)):
                raise ValueError("Unexpected imagery cache")
            metadata[name] = info
    return metadata


if __name__ == "__main__":
    fetch(Path("."))
