"""Screen rural candidates around Maputo; no polygon is adopted automatically."""

from dataclasses import asdict
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile

import ee
import geopandas as gpd
import numpy as np
import pandas as pd
from rasterio.features import shapes
from rasterio.transform import from_origin
from shapely.geometry import mapping, shape

from pipeline.environment import (
    JRC_WATER, SRTM, WORLDCOVER_2020, WORLDCOVER_2021, worldcover,
)
from pipeline.experiment import provenance, save_json, scene_manifest, study
from pipeline.experiment_grid import Grid, read_raster
from pipeline.landsat import LANDSAT_8, clear_land_spectral_indices, landsat_scenes


COAST_URL = "https://naturalearth.s3.amazonaws.com/10m_physical/ne_10m_coastline.zip"
INNER_M, OUTER_M = 5_000, 30_000
EARLY_YEARS = (2018, 2020)
LATE_YEARS = (2023, 2025)
LAND_CLASSES = (10, 20, 30, 40)
MIN_CLEAR = 3
MAX_INDEX_CHANGE = 0.15
BLOCK_M, MIN_BLOCK_PIXELS = 1_000, 50
ENVIRONMENT_MARGINS = {"elevation_m": 50.0, "coast_km": 5.0, "NDMI_recent": 0.05}


def _coastline(bounds, root):
    archive = root / "data" / "raw" / "ne_10m_coastline.zip"
    if not archive.exists():
        archive.parent.mkdir(parents=True, exist_ok=True)
        with urlopen(COAST_URL, timeout=40) as response:
            data = response.read()
        archive.write_bytes(data)
    lons, lats = zip(*bounds.bounds(20).coordinates().getInfo()[0])
    bbox = (min(lons) - 0.9, min(lats) - 0.9, max(lons) + 0.9, max(lats) + 0.9)
    lines = gpd.read_file(archive, bbox=bbox, columns=[]).clip(bbox)
    if lines.empty:
        raise ValueError("The coastline source contains no features around Maputo.")
    with ZipFile(archive) as package:
        version_name = next((name for name in package.namelist() if name.endswith(".VERSION.txt")), None)
        archive_version = package.read(version_name).decode("utf-8").strip() if version_name else None
    features = ee.FeatureCollection([
        ee.Feature(ee.Geometry(mapping(geom)))
        for geom in lines.geometry if geom.geom_type in ("LineString", "MultiLineString")
    ])
    return features, {
        "source": COAST_URL, "dataset": "Natural Earth 1:10m coastline",
        "archive_version": archive_version, "sha256": sha256(archive.read_bytes()).hexdigest(),
        "scale_note": "Generalized coastline; coast distance is a comparative proxy.",
    }


def _vegetated(classification):
    return classification.remap(list(LAND_CLASSES), [1] * len(LAND_CLASSES), 0).eq(1)


def _static_mask(grid):
    cover_20, cover_21 = worldcover(WORLDCOVER_2020), worldcover(WORLDCOVER_2021)
    projection = ee.Projection(grid.crs).atScale(grid.scale)
    stable = _vegetated(cover_20).And(_vegetated(cover_21)).And(cover_20.eq(cover_21))
    # A mixed 100 m cell fails when any observed fine pixel is excluded or changed.
    stable = stable.unmask(0).reduceResolution(ee.Reducer.min(), maxPixels=4096).reproject(
        projection
    )
    water = ee.Image(JRC_WATER).select("max_extent").eq(1).unmask(0)
    water = water.reduceResolution(ee.Reducer.max(), maxPixels=256).reproject(projection)
    return stable.And(water.Not()).rename("cover_stable")


def _optical_source(region, years):
    return landsat_scenes(
        region, f"{years[0]}-06-01", f"{years[1]}-09-01", landsat8_only=True
    ).filter(ee.Filter.calendarRange(6, 8, "month"))


def _optical_composite(source, suffix):
    images = source.map(clear_land_spectral_indices)
    # Enforce simultaneous observations for both indices.
    images = images.map(lambda image: image.updateMask(image.mask().reduce(ee.Reducer.min())))
    return images.median().toFloat().rename([f"NDVI_{suffix}", f"NDMI_{suffix}"]).addBands(
        images.select("NDVI").count().uint16().rename(f"observations_{suffix}")
    )


def expanded_benchmark(values, baseline, margin, lower_bound=None):
    values = values[baseline & np.isfinite(values)]
    if len(values) < 100:
        raise ValueError("Fewer than 100 environmental benchmark pixels available.")
    low, high = np.percentile(values, [5, 95]).astype(float)
    minimum = low - margin
    if lower_bound is not None:
        minimum = max(lower_bound, minimum)
    return {"p05": low, "p95": high, "min": minimum, "max": high + margin}


def _environmental_screen(data, stable, benchmark, ring):
    ranges = {}
    matches = stable & ring
    for name, margin in ENVIRONMENT_MARGINS.items():
        values = data[name]
        bands = expanded_benchmark(values, benchmark, margin, 0 if name == "coast_km" else None)
        ranges[name] = bands
        matches &= (values >= bands["min"]) & (values <= bands["max"])
    return matches, ranges


def candidate_blocks(data, matching, grid):
    rows, cols = np.nonzero(matching)
    coords = pd.DataFrame({
        "row": rows, "col": cols,
        "east_m": ((grid.west + (cols + 0.5) * grid.scale) // BLOCK_M).astype(int) * BLOCK_M,
        "south_m": ((grid.north - (rows + 0.5) * grid.scale) // BLOCK_M).astype(int) * BLOCK_M,
    })
    for field in ("elevation_m", "coast_km", "NDVI_recent", "NDMI_recent",
                  "abs_delta_ndvi", "abs_delta_ndmi"):
        coords[field] = data[field][rows, cols]
    blocks = np.zeros(matching.shape, dtype=np.int32)
    records = []
    eligible = coords.groupby(["east_m", "south_m"], sort=True).filter(
        lambda block: len(block) >= MIN_BLOCK_PIXELS
    )
    for number, (position, block) in enumerate(
        eligible.groupby(["east_m", "south_m"], sort=True), start=1
    ):
        blocks[block["row"], block["col"]] = number
        records.append({
            "candidate_id": number, "block_east_m": int(position[0]),
            "block_south_m": int(position[1]), "qualified_pixels": len(block),
            "qualified_area_km2": len(block) * (grid.scale / 1_000) ** 2,
            "block_qualified_pct": len(block) * grid.scale ** 2 / BLOCK_M ** 2 * 100,
            **{f"median_{name}": float(block[name].median()) for name in (
                "elevation_m", "coast_km", "NDVI_recent", "NDMI_recent",
                "abs_delta_ndvi", "abs_delta_ndmi",
            )},
        })
    fields = [
        "candidate_id", "block_east_m", "block_south_m", "qualified_pixels",
        "qualified_area_km2", "block_qualified_pct", "median_elevation_m",
        "median_coast_km", "median_NDVI_recent", "median_NDMI_recent",
        "median_abs_delta_ndvi", "median_abs_delta_ndmi",
    ]
    return blocks, pd.DataFrame(records, columns=fields)


def _save_footprints(path, blocks, grid):
    if not blocks.any():
        save_json(path, {"type": "FeatureCollection", "features": []})
        return
    transform = from_origin(grid.west, grid.north, grid.scale, grid.scale)
    features = [
        {"candidate_id": int(value), "geometry": shape(geometry)}
        for geometry, value in shapes(blocks, mask=blocks > 0, transform=transform)
    ]
    frame = gpd.GeoDataFrame(features, crs=grid.crs).dissolve(by="candidate_id").reset_index()
    frame.to_crs(4326).to_file(path, driver="GeoJSON")


def run_rural_screen(root):
    root = Path(root).resolve()
    results = root / "results"
    results.mkdir(exist_ok=True)
    config, _, aoi, _ = study(root)
    projection = ee.Projection(config["crs"])
    tolerance = ee.ErrorMargin(10, "projected")
    outer = aoi.buffer(OUTER_M, tolerance, projection)
    ring = outer.difference(aoi.buffer(INNER_M, tolerance, projection), tolerance, projection)
    grid = Grid.over(outer, config["crs"], config["scale"])
    coastline, coast_metadata = _coastline(outer, root)
    print(f"Faixa rural: grelha de {grid.width} × {grid.height} células.", flush=True)

    static = ee.Image.cat([
        ee.Image.constant(1).clip(ring).rename("ring").uint8(),
        ee.Image.constant(1).clip(aoi).rename("aoi").uint8(),
        _static_mask(grid).uint8(),
        ee.Image(SRTM).select("elevation").rename("elevation_m"),
        ee.Image(SRTM).select("elevation").mask().rename("elevation_valid").uint8(),
        coastline.distance(100_000, 100).divide(1_000).toFloat().rename("coast_km"),
    ]).clip(outer)
    print("A calcular cobertura do solo, água, elevação e distância à costa.", flush=True)
    terrain = read_raster(static, grid, 384)
    earlier, recent = _optical_source(outer, EARLY_YEARS), _optical_source(outer, LATE_YEARS)
    rows = []
    raster = {}
    for suffix, source in (("early", earlier), ("recent", recent)):
        inventory = scene_manifest(source)
        rows.extend({"window": suffix, **scene} for scene in inventory)
        if not inventory:
            raise ValueError(f"No scenes for the {suffix} optical window.")
        print(f"Landsat 8, janela {suffix}: {len(inventory)} cenas.", flush=True)
        # Request bounded tiles to avoid interactive Earth Engine memory limits.
        raster[suffix] = read_raster(_optical_composite(source, suffix).clip(outer), grid, 512)

    reliable = (
        (raster["early"]["observations_early"] >= MIN_CLEAR)
        & (raster["recent"]["observations_recent"] >= MIN_CLEAR)
    )
    delta = {}
    for band in ("NDVI", "NDMI"):
        recent_values = raster["recent"][f"{band}_recent"]
        earlier_values = raster["early"][f"{band}_early"]
        if not (np.isfinite(recent_values[reliable]).all()
                and np.isfinite(earlier_values[reliable]).all()):
            raise ValueError("The optical observation count marked a non-finite index as valid.")
        difference = np.full(reliable.shape, np.nan, dtype=np.float32)
        np.subtract(recent_values, earlier_values, out=difference, where=reliable)
        delta[band] = np.abs(difference)
    delta_v, delta_m = delta["NDVI"], delta["NDMI"]
    cover = terrain["cover_stable"].astype(bool)
    zone = terrain["ring"].astype(bool)
    admin = terrain["aoi"].astype(bool)
    optical_stable = reliable & (delta_v <= MAX_INDEX_CHANGE) & (delta_m <= MAX_INDEX_CHANGE)
    stable = cover & optical_stable & terrain["elevation_valid"].astype(bool)
    values = {
        "elevation_m": terrain["elevation_m"],
        "coast_km": terrain["coast_km"],
        "NDVI_recent": raster["recent"]["NDVI_recent"],
        "NDMI_recent": raster["recent"]["NDMI_recent"],
        "abs_delta_ndvi": delta_v,
        "abs_delta_ndmi": delta_m,
    }
    matching, ranges = _environmental_screen(values, stable, stable & admin, zone)
    block_map, candidates = candidate_blocks(values, matching, grid)
    stages = {
        "ring": int(zone.sum()), "landcover_and_water": int((zone & cover).sum()),
        "optical_observations": int((zone & cover & reliable).sum()),
        "optical_stability_and_dem": int((zone & stable).sum()),
        "environmental_limits": int(matching.sum()),
        "minimum_block_area": int((block_map > 0).sum()),
    }

    candidates.to_csv(results / "rural_candidates_2025.csv", index=False)
    _save_footprints(results / "rural_candidate_footprints_2025.geojson", block_map, grid)
    pd.DataFrame(rows).to_csv(results / "rural_landsat_scenes_2025.csv", index=False)
    np.savez_compressed(
        results / "rural_aligned_2025.npz", ring=zone, aoi=admin, stable=zone & stable,
        matching=matching, blocks=block_map, elevation=terrain["elevation_m"],
    )
    save_json(results / "rural_manifest_2025.json", {
        **provenance(root, config), "grid": asdict(grid),
        "buffer_m": [INNER_M, OUTER_M], "landsat_collection": LANDSAT_8,
        "optical_early_years": EARLY_YEARS, "optical_recent_years": LATE_YEARS,
        "optical_months": [6, 7, 8],
        "worldcover": [WORLDCOVER_2020, WORLDCOVER_2021], "eligible_classes": LAND_CLASSES,
        "water": JRC_WATER, "dem": SRTM,
        "coast": coast_metadata,
        "min_clear_per_window": MIN_CLEAR, "max_abs_index_change": MAX_INDEX_CHANGE,
        "environmental_ranges": ranges, "benchmark_pixels": int((stable & admin).sum()),
        "environmental_margins": ENVIRONMENT_MARGINS,
        "block_m": BLOCK_M, "min_qualified_block_pixels": MIN_BLOCK_PIXELS,
        "pixels_by_stage": stages, "candidate_count": len(candidates),
        "rural_reference_adopted": False,
    })
    return candidates
