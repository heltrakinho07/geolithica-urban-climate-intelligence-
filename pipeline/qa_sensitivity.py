"""Run the Landsat mask factorial and compare temperatures on shared support."""

from dataclasses import asdict
from itertools import product

import ee
import numpy as np
import pandas as pd

from pipeline.environment import JRC_WATER, WORLDCOVER_2021, domain_image
from pipeline.experiment import provenance, save_json, scene_manifest, study
from pipeline.experiment_grid import read_raster, region_centres
from pipeline.landsat import (
    CDIST_SCALE_KM, KELVIN_TO_CELSIUS, LANDSAT_8, LANDSAT_9, LST_OFFSET_K, LST_SCALE,
    QA_SCALE_K, SR_OFFSET, SR_SCALE, native_uncertainty, seasonal_scenes,
    surface_temperature_scenes, thermal_inputs, threshold_thermal,
)


YEAR = 2025
SEASONS = {"warm": "Jan–Mar", "cool": "Jun–Ago"}
QA_LIMITS = (2, 3, 4, 5, 6)
DISTANCES = (0.0, 0.25, 0.5, 1.0)
MIN_OBSERVATIONS = (1, 2, 3)
MASKS = tuple(product(QA_LIMITS, DISTANCES))
BASELINE = (3, 1.0, 3)
STRICT_DISTANCE_COMPARISON = (5, 1.0, 3)
PAIRED_ANCHOR = (6, 1.0, 3)
BROAD_SUPPORT = (6, 0.0, 1)
SEASONAL_SCENARIOS = (BASELINE, STRICT_DISTANCE_COMPARISON, PAIRED_ANCHOR, BROAD_SUPPORT)
SCALE_SOURCES = (
    "https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2",
    "https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2",
)


def summarize(values):
    values = np.asarray(values, dtype=np.float64)
    values = values[np.isfinite(values)]
    fields = ("mean", "median", "std", "p05", "p95")
    if not values.size:
        return dict.fromkeys(fields)
    p05, median, p95 = np.percentile(values, [5, 50, 95])
    return dict(zip(fields, map(float, (values.mean(), median, values.std(), p05, p95))))


def paired_stats(left, right, mask):
    mask = mask & np.isfinite(left) & np.isfinite(right)
    delta = left[mask].astype(np.float64) - right[mask]
    return {
        "common_pixels": int(mask.sum()),
        "left_median_c": summarize(left[mask])["median"],
        "right_median_c": summarize(right[mask])["median"],
        **{f"delta_{key}_c": value for key, value in summarize(delta).items()},
    }


def _ratio(a, b):
    return 100.0 * a / b if b else None


def metrics(count, lst, uncertainty, administrative, terrestrial, minimum):
    administrative_valid = administrative & (count >= minimum)
    valid = administrative_valid & terrestrial
    if not np.isfinite(lst[valid]).all() or not np.isfinite(uncertainty[valid]).all():
        raise ValueError("An observation count indicates support for a missing thermal value.")
    land_count = int(terrestrial.sum())
    return {
        "admin_grid_pixels": int(administrative.sum()),
        "eligible_land_pixels": land_count,
        "admin_valid_pixels": int(administrative_valid.sum()),
        "eligible_valid_pixels": int(valid.sum()),
        "admin_coverage_pct": _ratio(int(administrative_valid.sum()), int(administrative.sum())),
        "eligible_coverage_pct": _ratio(int(valid.sum()), land_count),
        "observations_on_eligible_support": int(count[valid].sum()),
        "observations_on_all_land": int(count[terrestrial].sum()),
        "observations_per_eligible_pixel": float(count[valid].mean()) if valid.any() else None,
        "observations_per_land_grid_pixel": (
            float(count[terrestrial].mean()) if land_count else None
        ),
        **{f"lst_{key}_c": value for key, value in summarize(lst[valid]).items()},
        "median_st_qa_k": summarize(uncertainty[valid])["median"],
    }


def _composite(inputs, qa, distance):
    scenes = inputs.map(lambda image: threshold_thermal(image, qa, distance))
    return scenes.median().toFloat().addBands(scenes.select("LST").count().uint16().rename("obs"))


def _season_pixels(scenes, area, grid):
    inputs = scenes.map(thermal_inputs)
    raw = scenes.map(native_uncertainty).median().rename("native").toFloat()
    base = inputs.select("LST_QA").median().rename("structural").toFloat()
    pre = read_raster(ee.Image.cat([
        raw,
        raw.mask().rename("native_valid").uint8(),
        base,
        base.mask().rename("structural_valid").uint8(),
    ]).clip(area), grid)
    results = {}
    for offset in range(0, len(MASKS), 4):
        batch = MASKS[offset:offset + 4]
        stack = ee.Image.cat([
            _composite(inputs, qa, dist).rename([
                f"lst_{index}", f"qa_{index}", f"obs_{index}",
            ])
            for index, (qa, dist) in enumerate(batch)
        ]).clip(area)
        pixels = read_raster(stack, grid)
        for index, (qa, dist) in enumerate(batch):
            count = np.ascontiguousarray(pixels[f"obs_{index}"])
            results[qa, dist] = (
                count,
                np.where(count > 0, pixels[f"lst_{index}"], np.nan),
                np.where(count > 0, pixels[f"qa_{index}"], np.nan),
            )
        print(f"    {min(offset + len(batch), len(MASKS))}/{len(MASKS)} combinações térmicas processadas",
              flush=True)
    return results, pre


def _scenario_labels(season, scenario):
    qa, distance, minimum = scenario
    return {
        "year": YEAR, "season": season,
        "max_st_qa_k": qa, "min_st_cdist_km": distance, "min_observations": minimum,
    }


def scenario_key(qa, distance, minimum):
    return f"qa{qa}_distance{round(distance * 100):03d}_obs{minimum}"


def _support(composites, scenario):
    qa, distance, minimum = scenario
    return composites[qa, distance][0] >= minimum


def _qa_distribution(values, season, stage, **labels):
    values = values[np.isfinite(values)]
    return {
        "season": season, "stage": stage, **labels, "pixels": len(values),
        **{f"st_qa_{key}_k": value for key, value in summarize(values).items()},
    }


def _summarize_season(season, grids, pre, domains, n_images):
    admin = domains["aoi"].astype(bool)
    land = admin & domains["land"].astype(bool)
    scenarios = tuple((qa, dist, n) for qa, dist in MASKS for n in MIN_OBSERVATIONS)
    strict_support = land & np.logical_and.reduce([_support(grids, opt) for opt in scenarios])
    anchor_support = land & _support(grids, PAIRED_ANCHOR)
    anchor_lst = grids[PAIRED_ANCHOR[:2]][1]
    row_metrics, districts, comparisons = [], [], []
    distributions = [
        _qa_distribution(pre[stage][land & pre[f"{stage}_valid"].astype(bool)], season, stage)
        for stage in ("native", "structural")
    ]
    for scenario in scenarios:
        qa, distance, minimum = scenario
        count, lst, uncertainty = grids[qa, distance]
        labels = _scenario_labels(season, scenario)
        row_metrics.append({
            **labels, "l2sp_scenes": n_images,
            **metrics(count, lst, uncertainty, admin, land, minimum),
        })
        distributions.append(_qa_distribution(
            uncertainty[land & (count >= minimum)], season, "thresholds",
            max_st_qa_k=qa, min_st_cdist_km=distance, min_observations=minimum,
        ))
        comparisons.append({
            **labels, "anchor": scenario_key(*PAIRED_ANCHOR),
            "all_60_common_pixels": int(strict_support.sum()),
            "lst_median_all_60_common_c": summarize(lst[strict_support])["median"],
            **paired_stats(lst, anchor_lst, anchor_support & (count >= minimum)),
        })
        for district in np.unique(domains["district"][admin]):
            if district == 0:
                continue
            inside = admin & (domains["district"] == district)
            districts.append({
                **labels, "district_id": int(district),
                **metrics(count, lst, uncertainty, inside, inside & land, minimum),
            })
    return row_metrics, districts, comparisons, distributions


def run_qa_experiment(root):
    """Process both periods on Earth Engine, and archive derived 100 m results locally."""
    root = root.resolve()
    output = root / "results"
    output.mkdir(exist_ok=True)
    config, districts, aoi, grid = study(root)
    masks = read_raster(domain_image(districts, aoi), grid)
    administrative = region_centres(aoi, grid)
    domains = {
        "aoi": administrative,
        "land": administrative & masks["land"].astype(bool),
        "district": np.where(administrative, masks["district"], 0),
    }
    if (administrative & (domains["district"] == 0)).any():
        raise ValueError("Some administrative cells lack a district label.")
    rows, district_rows, paired_rows, distributions, manifest = [], [], [], [], []
    archive = dict(domains)
    for season, label in SEASONS.items():
        source = seasonal_scenes(aoi, YEAR, season)
        inventory = scene_manifest(source)
        manifest.extend({"season": season, **scene} for scene in inventory)
        n_images = sum(scene["PROCESSING_LEVEL"] == "L2SP" for scene in inventory)
        if n_images == 0:
            raise ValueError(f"No L2SP images available in {season} {YEAR}.")
        print(f"{label} {YEAR}: {n_images} cenas L2SP", flush=True)
        pixels, pre = _season_pixels(surface_temperature_scenes(source), aoi, grid)
        summary = _summarize_season(season, pixels, pre, domains, n_images)
        for target, calculated in zip((rows, district_rows, paired_rows, distributions), summary):
            target.extend(calculated)
        for scenario in SEASONAL_SCENARIOS:
            key = f"{season}_{scenario_key(*scenario)}"
            for name, values in zip(("obs", "lst", "qa"), pixels[scenario[:2]]):
                archive[f"{key}_{name}"] = values
        for stage in ("native", "structural"):
            mask = domains["land"].astype(bool) & pre[f"{stage}_valid"].astype(bool)
            archive[f"{season}_{stage}_qa"] = np.where(mask, pre[stage], np.nan)

    admin = pd.DataFrame(rows)
    admin.to_csv(output / "qa_sensitivity_2025.csv", index=False)
    pd.DataFrame(district_rows).to_csv(output / "qa_sensitivity_districts_2025.csv", index=False)
    pd.DataFrame(paired_rows).to_csv(output / "qa_common_pixels_2025.csv", index=False)
    pd.DataFrame(distributions).to_csv(output / "qa_uncertainty_distribution_2025.csv", index=False)
    pd.DataFrame(manifest).to_csv(output / "landsat_scenes_2025.csv", index=False)
    np.savez_compressed(output / "qa_aligned_2025.npz", **archive)
    save_json(output / "qa_manifest_2025.json", {
        **provenance(root, config),
        "year": YEAR, "grid": asdict(grid),
        "periods_utc_end_exclusive": {"warm": ["2025-01-01", "2025-04-01"],
                                      "cool": ["2025-06-01", "2025-09-01"]},
        "scales_sources": SCALE_SOURCES,
        "scales": {"ST_B10": LST_SCALE, "ST_B10_offset_K": LST_OFFSET_K,
                   "kelvin_to_celsius_subtract": KELVIN_TO_CELSIUS, "ST_QA_K": QA_SCALE_K,
                   "ST_CDIST_km": CDIST_SCALE_KM, "SR": SR_SCALE, "SR_offset": SR_OFFSET},
        "mask_settings": {"QA_K": QA_LIMITS, "CDIST_km": DISTANCES,
                          "min_observations": MIN_OBSERVATIONS},
        "collections": [LANDSAT_8, LANDSAT_9, WORLDCOVER_2021, JRC_WATER],
        "observation_unit": "scene per sampled 100 m pixel",
        "coverage_membership": "administrative boundary contains sampled pixel centre",
        "paired_anchor": PAIRED_ANCHOR,
        "baseline": BASELINE,
    })
    return admin
