"""Seasonal comparisons on full and common eligible support."""

import json

import numpy as np
import pandas as pd

from pipeline.experiment_grid import Grid
from pipeline.qa_sensitivity import SEASONAL_SCENARIOS, paired_stats, scenario_key


def load_experiment(results):
    manifest = json.loads((results / "qa_manifest_2025.json").read_text(encoding="utf-8"))
    return Grid(**manifest["grid"]), np.load(results / "qa_aligned_2025.npz", allow_pickle=False)


def scenario_rasters(archive, season, scenario):
    key = f"{season}_{scenario_key(*scenario)}"
    return tuple(archive[f"{key}_{name}"] for name in ("obs", "lst", "qa"))


def compare_seasons(root):
    results = root / "results"
    source = pd.read_csv(results / "qa_sensitivity_2025.csv")
    manifest = pd.read_csv(results / "landsat_scenes_2025.csv")
    inventory = (
        manifest.groupby(["season", "SPACECRAFT_ID", "PROCESSING_LEVEL"])
        .size().rename("scenes").reset_index()
    )
    inventory["year"] = 2025
    inventory.to_csv(results / "seasonal_scene_availability_2025.csv", index=False)

    scenario_table = pd.DataFrame(
        SEASONAL_SCENARIOS, columns=["max_st_qa_k", "min_st_cdist_km", "min_observations"]
    )
    summary = source.merge(scenario_table, validate="many_to_one")
    summary.to_csv(results / "seasonal_comparison_2025.csv", index=False)
    comparisons = []
    _, archive = load_experiment(results)
    with archive:
        land = archive["land"].astype(bool) & archive["aoi"].astype(bool)
        districts = archive["district"]
        areas = [("Maputo", land)]
        areas.extend((str(code), land & (districts == code)) for code in np.unique(districts[land]))
        for qa, distance, minimum in SEASONAL_SCENARIOS:
            option = (qa, distance, minimum)
            warm_obs, warm_lst, warm_qa = scenario_rasters(archive, "warm", option)
            cool_obs, cool_lst, cool_qa = scenario_rasters(archive, "cool", option)
            shared = (warm_obs >= minimum) & (cool_obs >= minimum)
            for region, domain in areas:
                common = domain & shared
                comparisons.append({
                    "year": 2025, "domain": region, "max_st_qa_k": qa,
                    "min_st_cdist_km": distance, "min_observations": minimum,
                    "eligible_land_pixels": int(domain.sum()),
                    "cold_minus_warm": True,
                    **paired_stats(cool_lst, warm_lst, common),
                    "cool_median_qa_k": float(np.median(cool_qa[common])) if common.any() else None,
                    "warm_median_qa_k": float(np.median(warm_qa[common])) if common.any() else None,
                })
    paired = pd.DataFrame(comparisons)
    paired.to_csv(results / "seasonal_common_pixels_2025.csv", index=False)
    return inventory, summary, paired
