"""Fetch deduplicated Landsat passages and keep only cells in the fixed study grid."""
from dataclasses import dataclass
from hashlib import sha256
import json
from pathlib import Path

import ee
import numpy as np

from pipeline.experiment import scene_manifest
from pipeline.experiment_grid import read_raster
from pipeline.landsat import seasonal_scenes, thermal_inputs
from pipeline.validation_grid import SCENARIOS, TIERS, YEARS, grid_identity, initialize, validation_grid

# Diagnostic presence flags. They describe availability, not imputed temperatures.
FOOTPRINT, L2SP, EMISSIVITY, NATIVE, CLEAR, STRUCTURAL = (1, 2, 4, 8, 16, 32)
CATALOGS = ("LANDSAT/LC08/C02/T1_L2", "LANDSAT/LC09/C02/T1_L2")


@dataclass
class Period:
    year: int
    season: str
    scene_rows: list
    passes: list
    tier: np.ndarray
    flags: np.ndarray
    lst: np.ndarray

    def valid(self, scenario):
        return self.tier >= TIERS[scenario]


def group_passages(scene_rows):
    """Group overlapping WRS rows along the same sensor orbit, UTC date and path."""
    grouped = {}
    for row in scene_rows:
        key = f"{row['SPACECRAFT_ID']}_{row['date_utc'][:10]}_{int(row['WRS_PATH']):03}"
        grouped.setdefault(key, []).append(row)
    result = []
    for key, items in grouped.items():
        ordered = sorted(items, key=lambda row: (row["system:time_start"], row["LANDSAT_PRODUCT_ID"]))
        result.append({
            "pass_id": key, "date": ordered[0]["date_utc"][:10], "sensor": ordered[0]["SPACECRAFT_ID"],
            "path": ordered[0]["WRS_PATH"], "scenes": [row["LANDSAT_PRODUCT_ID"] for row in ordered],
            "l2sp_scenes": sum(row["PROCESSING_LEVEL"] == "L2SP" for row in ordered),
            "rows": sorted({int(row["WRS_ROW"]) for row in ordered}),
        })
    return sorted(result, key=lambda item: (item["date"], item["pass_id"]))


def _scene(image):
    qa = image.select("QA_PIXEL")
    footprint = qa.bitwiseAnd(1).eq(0)
    is_l2sp = ee.Image.constant(ee.String(image.get("PROCESSING_LEVEL")).compareTo("L2SP").eq(0))
    available = [
        footprint,
        footprint.And(is_l2sp),
        footprint.And(is_l2sp).And(image.select("ST_EMIS").mask().gt(0)),
        footprint.And(is_l2sp).And(image.select("ST_B10").mask().gt(0)),
        footprint.And(is_l2sp).And(qa.bitwiseAnd(0b111110).eq(0)),
    ]
    inputs = ee.Image(thermal_inputs(image))
    available.append(inputs.select("LST").mask().gt(0).And(is_l2sp))
    diagnosis = ee.Image.cat([band.unmask(0, False).rename(f"f{i}").uint8()
                              for i, band in enumerate(available)])
    uncertainty, distance = inputs.select("LST_QA"), inputs.select("CDIST")
    tier = ee.Image.constant(0)
    for scenario in ("B", "A", "PRIMARY"):
        max_qa, min_distance, _ = SCENARIOS[scenario]
        tier = tier.where(uncertainty.lte(max_qa).And(distance.gte(min_distance)), TIERS[scenario])
    tier = tier.updateMask(tier.gt(0)).rename("tier").uint8()
    # Prefer the highest supported tier, then the lowest ST_QA. Resolve exact ties by
    # the stable product order of the collection. All scenarios use the same row choice.
    score = tier.multiply(1000).subtract(uncertainty).rename("score")
    return diagnosis.addBands([tier, inputs.select("LST").updateMask(tier.mask()).toFloat(), score])


def _pass_image(source, passage, index):
    prepared = source.filter(ee.Filter.inList("LANDSAT_PRODUCT_ID", passage["scenes"])).sort(
        "LANDSAT_PRODUCT_ID"
    ).map(_scene)
    max_flags = prepared.select("f.*").max()
    flags = max_flags.select("f0")
    for bit in range(1, 6):
        flags = flags.add(max_flags.select(f"f{bit}").multiply(1 << bit))
    best = prepared.qualityMosaic("score")
    return ee.Image.cat([
        flags.rename(f"f{index}").uint8(),
        best.select("tier").unmask(0, False).rename(f"t{index}").uint8(),
        best.select("LST").rename(f"l{index}").toFloat(),
    ])


def _cache_path(root, context, year, season):
    digest = sha256()
    digest.update(grid_identity(context).encode())
    digest.update(context.active.tobytes())
    for name in ("thermal_passages.py", "landsat.py", "validation_grid.py"):
        digest.update((Path(__file__).parent / name).read_bytes())
    return Path(root) / "results" / "passage_cache" / f"{year}_{season}_{digest.hexdigest()[:14]}.npz"


def load_period(root, context, year, season, refresh=False):
    cache = _cache_path(root, context, year, season)
    if cache.is_file() and not refresh:
        with np.load(cache, allow_pickle=False) as saved:
            scene_rows, passes = json.loads(saved["inventory"].item())
            return Period(year, season, scene_rows, passes, saved["tier"], saved["flags"], saved["lst"])

    area = context.rectangle()
    source = seasonal_scenes(area, year, season)
    scenes = scene_manifest(source)
    passes = group_passages(scenes)
    print(f"{year} {season}: {len(scenes)} cenas, {len(passes)} passagens no rectângulo de estudo.",
          flush=True)
    size = (len(passes), int(context.active.sum()))
    tiers = np.zeros(size, dtype=np.uint8)
    flags = np.zeros(size, dtype=np.uint8)
    temperatures = np.full(size, np.nan, dtype=np.float32)
    batch = 6
    for offset in range(0, len(passes), batch):
        group = passes[offset:offset + batch]
        image = ee.Image.cat([_pass_image(source, entry, index) for index, entry in enumerate(group)])
        pixels = context.vector(read_raster(image, context.grid))
        for index in range(len(group)):
            slot = offset + index
            tiers[slot] = pixels[f"t{index}"]
            flags[slot] = pixels[f"f{index}"]
            valid = tiers[slot] > 0
            lst = pixels[f"l{index}"]
            if not np.isfinite(lst[valid]).all():
                raise ValueError("A classified Landsat cell has no finite temperature.")
            temperatures[slot, valid] = lst[valid]

    cache.parent.mkdir(exist_ok=True)
    temporary = cache.with_suffix(".tmp")
    with temporary.open("wb") as handle:
        np.savez_compressed(handle, inventory=json.dumps([scenes, passes]), tier=tiers, flags=flags,
                            lst=temperatures)
    temporary.replace(cache)
    return Period(year, season, scenes, passes, tiers, flags, temperatures)


def prefetch(root, years=YEARS):
    initialize()
    context = validation_grid(root)
    for year in years:
        for season in ("warm", "cool"):
            period = load_period(root, context, year, season)
            print(f"Cache verificada: {year} {season}, {len(period.passes)} passagens.", flush=True)
