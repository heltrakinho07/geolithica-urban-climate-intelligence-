"""Environmental and historical coverage evidence for reference-block review."""
from hashlib import sha256
import json
from pathlib import Path

import ee
import numpy as np
from scipy.ndimage import distance_transform_edt

from pipeline.environment import JRC_WATER, SRTM, WORLDCOVER_2020, WORLDCOVER_2021, worldcover
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.landsat import clear_land_spectral_indices, seasonal_scenes
from pipeline.rural_reference import _coastline
from pipeline.validation_grid import grid_identity, initialize, validation_grid


DYNAMIC = "GOOGLE/DYNAMICWORLD/V1"
SENTINEL = "COPERNICUS/S2_SR_HARMONIZED"
RIVERS = "WWF/HydroSHEDS/v1/FreeFlowingRivers"
OPTICAL_YEARS = tuple(range(2015, 2027))
DW_CONFIDENCE = 0.60


def _static(root, context):
    area = context.rectangle()
    coast, coast_metadata = _coastline(area, root)
    rivers = ee.FeatureCollection(RIVERS).filterBounds(area.buffer(100_000))
    elevation = ee.Image(SRTM).select("elevation")
    wc20, wc21 = worldcover(WORLDCOVER_2020), worldcover(WORLDCOVER_2021)
    proj = ee.Projection(context.grid.crs).atScale(context.grid.scale)
    nearby_built = wc21.eq(50).reduceResolution(ee.Reducer.max(), maxPixels=4096).reproject(proj)
    pad = 150
    padded = context.grid.window(-pad, -pad, context.grid.height + 2 * pad,
                                 context.grid.width + 2 * pad)
    built = read_raster(nearby_built.rename("built").uint8(), padded, tile_size=384)["built"] == 1
    if not built.any():
        raise ValueError("No mapped built-up cells in the padded domain.")
    dist_built = distance_transform_edt(~built, sampling=context.grid.scale / 1000)
    dist_built = dist_built[pad:pad + context.grid.height, pad:pad + context.grid.width]
    image = ee.Image.cat([
        elevation.rename("elevation_m"),
        ee.Terrain.slope(elevation).rename("slope_deg"),
        elevation.mask().rename("elevation_ok").uint8(),
        coast.distance(100_000, 100).divide(1000).rename("coast_km").toFloat(),
        rivers.distance(100_000, 100).divide(1000).rename("river_km").toFloat(),
        wc20.rename("wc20").uint8(),
        wc21.rename("wc21").uint8(),
        ee.Image(JRC_WATER).select("max_extent").eq(1).unmask(0).rename("historical_water").uint8(),
    ])
    pixels = read_raster(image, context.grid, tile_size=384)
    values = {name: context.vector(pixels[name]) for name in pixels.dtype.names}
    values["built_km"] = context.vector(dist_built)
    return values, coast_metadata


def _optical_images(area, year):
    return seasonal_scenes(area, year, "cool", landsat8_only=True)


def _landsat_annual(source, year):
    prepared = source.map(clear_land_spectral_indices).map(
        lambda image: image.updateMask(image.mask().reduce(ee.Reducer.min()))
    )
    template = ee.Image.constant([0, 0]).rename(["NDVI", "NDMI"]).toFloat().selfMask()
    images = prepared.merge(ee.ImageCollection([template]))
    return ee.Image.cat([
        images.median().toFloat().rename([f"ndvi{year}", f"ndmi{year}"]),
        images.select("NDVI").count().unmask(0, False).rename(f"ln{year}").uint16(),
    ])


def _dw_source(area, year):
    return ee.ImageCollection(DYNAMIC).filterBounds(area).filterDate(
        f"{year}-06-01", f"{year}-09-01"
    )


def _dw_annual(source, year, context):
    def observations(image):
        return image.select("built").gte(DW_CONFIDENCE).And(
            image.select("label").eq(6)
        ).rename("built").toFloat()

    template = ee.Image.constant(0).rename("built").toFloat().selfMask()
    collection = source.map(observations).merge(ee.ImageCollection([template]))
    # Screen for credible built-up evidence at 20 m anywhere in the 100 m cell.
    # Reproject the time summary before spatial aggregation, not every source scene.
    fine = ee.Projection(context.grid.crs).atScale(20)
    coarse = ee.Projection(context.grid.crs).atScale(context.grid.scale)
    count = collection.count()
    fraction = collection.mean()
    built = (fraction.gte(0.30).And(count.gte(3))).unmask(0, False).setDefaultProjection(fine)
    built = built.reduceResolution(ee.Reducer.max(), maxPixels=128).reproject(coarse)
    return ee.Image.cat([
        built.rename(f"dw_built{year}").uint8(),
        count.unmask(0, False).rename(f"dw_n{year}").uint16(),
    ])


def _sentinel_source(area, year):
    return ee.ImageCollection(SENTINEL).filterBounds(area).filterDate(
        f"{year}-06-01", f"{year}-09-01"
    ).filter(ee.Filter.lt("CLOUDY_PIXEL_PERCENTAGE", 85))


def _sentinel_annual(source, year):
    def indices(image):
        scl = image.select("SCL")
        land_clear = scl.eq(4).Or(scl.eq(5))
        ndvi = image.normalizedDifference(["B8", "B4"]).rename("NDVI")
        ndmi = image.normalizedDifference(["B8", "B11"]).rename("NDMI")
        return ndvi.addBands(ndmi).updateMask(land_clear).toFloat()

    template = ee.Image.constant([0, 0]).rename(["NDVI", "NDMI"]).toFloat().selfMask()
    col = source.map(indices).merge(ee.ImageCollection([template]))
    return col.median().rename([f"s2_ndvi{year}", f"s2_ndmi{year}"]).toFloat().addBands(
        col.select("NDMI").count().unmask(0, False).rename(f"s2_n{year}").uint16()
    )


def _ids(inventories, sources, name, years):
    values = ee.Dictionary({
        str(year): sources[year].aggregate_array("system:index") for year in years
    }).getInfo()
    inventories[name].update(values)


def fetch_evidence(root, refresh=False):
    """Execute only optical windows required for land-use verification, not the thermal series."""
    root = Path(root)
    results = root / "results"
    initialize()
    context = validation_grid(root)
    signature = sha256((grid_identity(context) + sha256(Path(__file__).read_bytes()).hexdigest()
                       + sha256(context.active.tobytes()).hexdigest()).encode()).hexdigest()[:12]
    cache = results / "reference_evidence_cache"
    cache.mkdir(exist_ok=True)
    saved = cache / f"evidence_{signature}.npz"
    metadata = results / "rural_evidence_manifest.json"
    if saved.is_file() and metadata.is_file() and not refresh:
        return

    area = context.rectangle()
    if (cache / "static.npz").is_file() and (cache / "coast.json").is_file() and not refresh:
        with np.load(cache / "static.npz", allow_pickle=False) as previous:
            data = dict(previous)
        coast = json.loads((cache / "coast.json").read_text(encoding="utf-8"))
    else:
        data, coast = _static(root, context)
        np.savez_compressed(cache / "static.npz", **data)
        save_json(cache / "coast.json", coast)
        print("Terreno, classes WorldCover e distâncias extraídos.", flush=True)

    sources = {
        "landsat8": {year: _optical_images(area, year) for year in OPTICAL_YEARS},
        "dynamic_world": {year: _dw_source(area, year) for year in OPTICAL_YEARS},
        "sentinel_sr": {year: _sentinel_source(area, year) for year in (2025, 2026)},
    }
    inventories = {key: {} for key in sources}
    for name, years in (("landsat8", OPTICAL_YEARS), ("dynamic_world", OPTICAL_YEARS),
                        ("sentinel_sr", (2025, 2026))):
        for offset in range(0, len(years), 2):
            group = years[offset:offset + 2]
            prefix = cache / f"{name}_{group[0]}_{signature}"
            file = prefix.with_suffix(".npz")
            ids_file = prefix.with_suffix(".json")
            if file.is_file() and ids_file.is_file() and not refresh:
                with np.load(file, allow_pickle=False) as previous:
                    data.update(dict(previous))
                inventories[name].update(json.loads(ids_file.read_text(encoding="utf-8")))
                continue
            images = []
            for year in group:
                source = sources[name][year]
                if name == "landsat8":
                    images.append(_landsat_annual(source, year))
                elif name == "dynamic_world":
                    images.append(_dw_annual(source, year, context))
                else:
                    images.append(_sentinel_annual(source, year))
            tile_size = 384 if name == "dynamic_world" else None
            pixels = read_raster(ee.Image.cat(images), context.grid, tile_size=tile_size)
            fields = {band: context.vector(pixels[band]) for band in pixels.dtype.names}
            np.savez_compressed(file, **fields)
            _ids(inventories, sources[name], name, group)
            save_json(ids_file, {str(year): inventories[name][str(year)] for year in group})
            data.update(fields)
            print(f"Evidência {name}: {group}.", flush=True)

    np.savez_compressed(saved, **data)
    save_json(metadata, {
        "evidence_archive": str(saved.relative_to(results)), "optical_years": OPTICAL_YEARS,
        "months": [6, 7, 8], "dynamic_world_start": "2015-06-27",
        "sentinel_evidence_years": [2025, 2026],
        "collections": {"landsat8": "LANDSAT/LC08/C02/T1_L2", "dynamic_world": DYNAMIC,
                        "sentinel_sr": SENTINEL, "rivers": RIVERS, "dem": SRTM,
                        "water": JRC_WATER, "worldcover": [WORLDCOVER_2020, WORLDCOVER_2021]},
        "coast": coast, "source_scene_indexes_by_year": inventories,
    })
