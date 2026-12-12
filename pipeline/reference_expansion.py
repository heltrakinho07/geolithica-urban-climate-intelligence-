"""Optional expanded prospecting; preliminary inventory, not a validated reference."""
import argparse
from dataclasses import asdict
import json
from pathlib import Path

import ee
import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt

from pipeline.environment import WORLDCOVER_2021, worldcover
from pipeline.experiment import save_json, scene_manifest
from pipeline.experiment_grid import Grid, read_raster
from pipeline.landsat import seasonal_scenes
from pipeline.reference_redesign import MIN_PAIRED, urban_dates, write_geo
from pipeline.rural_reference import _static_mask
from pipeline.study import MAPUTO_DISTRICTS
from pipeline.thermal_passages import EMISSIVITY, L2SP, NATIVE, _pass_image, group_passages, load_period
from pipeline.validation_grid import (
    SCENARIOS, TIERS, ValidationGrid, _map_on_grid, initialize, validation_grid,
)


DISTANCE_LABELS = ("2–5 km", "5–15 km", "15–30 km", "30–50 km")


def _pilot_selection(previous, urban, period, expanded_passages):
    """Select by the urban support and retain all WRS rows in the expanded domain."""
    expanded = {item["pass_id"]: item for item in expanded_passages}
    selection = {}
    for sector, domain in previous.sectors().items():
        target = previous.vector(domain) & urban
        for scenario in SCENARIOS:
            dates = urban_dates(period.valid(scenario), target)
            selection[sector, scenario] = [
                expanded[item["pass_id"]] for item, keep in zip(period.passes, dates) if keep
            ]
    return selection


def _candidate_support(source, selection, grid, candidates):
    """Read one QA stack per populated tile and retain only supported candidate cells."""
    eligible = {key: np.zeros_like(candidates) for key in selection}
    used_passages = {
        passage["pass_id"]: passage
        for selected in selection.values() if len(selected) >= MIN_PAIRED
        for passage in selected
    }
    images = {
        name: _pass_image(source, passage, 0) for name, passage in used_passages.items()
    }
    required = L2SP | EMISSIVITY | NATIVE
    qa_bands = {}
    for (sector, scenario), selected in selection.items():
        if len(selected) < MIN_PAIRED:
            continue
        conditions = []
        for passage in selected:
            image = images[passage["pass_id"]]
            native = image.select("f0").bitwiseAnd(required).eq(required).rename("native")
            valid = image.select("t0").gte(TIERS[scenario]).rename("valid")
            conditions.append(native.addBands(valid).unmask(0, False).uint8())
        counts = ee.ImageCollection(conditions).sum()
        name = f"{sector}_{scenario}"
        qa_bands[sector, scenario] = counts.select("native").gte(MIN_PAIRED).And(
            counts.select("valid").gte(MIN_PAIRED)
        ).rename(name).uint8()

    if not qa_bands:
        return eligible

    stack = ee.Image.cat(list(qa_bands.values()))
    tile_size = 256
    processed = 0
    for row in range(0, grid.height, tile_size):
        for col in range(0, grid.width, tile_size):
            height = min(tile_size, grid.height - row)
            width = min(tile_size, grid.width - col)
            window = np.s_[row:row + height, col:col + width]
            candidate_tile = candidates[window]
            if not candidate_tile.any():
                continue
            pixels = read_raster(stack, grid.window(row, col, height, width))
            for sector, scenario in qa_bands:
                key = sector, scenario
                eligible[key][window] = candidate_tile & (pixels[f"{sector}_{scenario}"] == 1)
            processed += 1
            if processed % 5 == 0:
                print(f"{processed} mosaicos de prospecção processados.", flush=True)
    print(f"{processed} mosaicos de prospecção com candidatos.", flush=True)
    return eligible


def run_expansion(root):
    root = Path(root)
    results = root / "results"
    output = results / "stage09" / "expansion"
    output.mkdir(parents=True, exist_ok=True)
    initialize()
    previous = validation_grid(root)
    evidence = json.loads((results / "rural_evidence_manifest.json").read_text(encoding="utf-8"))
    with np.load(results / evidence["evidence_archive"], allow_pickle=False) as data:
        urban = previous.vector(previous.land) & (data["wc21"] == 50) & (data["dw_built2025"] == 1)
    if not urban.any():
        raise ValueError("No municipal built benchmark.")

    period = load_period(root, previous, 2025, "cool")
    roi = ee.FeatureCollection(MAPUTO_DISTRICTS).geometry()
    projection = ee.Projection(previous.grid.crs)
    region = roi.buffer(50_000, ee.ErrorMargin(10, "projected"), projection)
    grid = Grid.over(region, previous.grid.crs, previous.grid.scale)
    urban_raster = _map_on_grid(previous.grid, grid, previous.raster(urban))
    municipal = _map_on_grid(previous.grid, grid, previous.district) > 0
    distance = distance_transform_edt(~urban_raster, sampling=grid.scale)
    bands = np.select(
        [(distance >= 2_000) & (distance < 5_000),
         (distance >= 5_000) & (distance < 15_000),
         (distance >= 15_000) & (distance < 30_000),
         (distance >= 30_000) & (distance <= 50_000)],
        [1, 2, 3, 4], default=0,
    )

    cover = worldcover(WORLDCOVER_2021)
    built = cover.eq(50).reduceResolution(ee.Reducer.max(), maxPixels=4096).reproject(
        projection.atScale(grid.scale)
    )
    static = ee.Image.cat([
        _static_mask(grid).unmask(0, False).rename("stable").uint8(),
        built.unmask(0, False).rename("built").uint8(),
    ])
    print(f"Grelha de expansão de {grid.width} × {grid.height} células.", flush=True)
    values = read_raster(static, grid, tile_size=384)
    if not values["built"].any():
        raise ValueError("No surrounding built-up cells mapped.")
    far_built = distance_transform_edt(values["built"] == 0, sampling=grid.scale) >= 300
    candidates = (~municipal) & (bands > 0) & (values["stable"] == 1) & far_built

    source = seasonal_scenes(region, 2025, "cool")
    passages = group_passages(scene_manifest(source))
    selection = _pilot_selection(previous, urban, period, passages)
    eligible = _candidate_support(source, selection, grid, candidates)
    masks, rows = {}, []
    for (sector, scenario), cells in eligible.items():
        for code, label in enumerate(DISTANCE_LABELS, 1):
            mask = cells & (bands == code)
            key = f"EXP_{sector}_{scenario}_{code}"
            masks[key] = mask
            rows.append({
                "reference_id": key, "sector": sector, "scenario": scenario, "distance_band": label,
                "cells": int(mask.sum()), "area_km2": float(mask.sum() * grid.scale ** 2 / 1e6),
                "urban_passages": len(selection[sector, scenario]),
                "status": "requires_historical_and_environmental_review",
            })
    active = np.logical_or.reduce(list(masks.values()))
    context = ValidationGrid(grid, np.zeros_like(bands), np.zeros_like(active), active.astype("int32"))
    write_geo(output / "expanded_external_candidates.geojson", context,
              {key: context.vector(mask) for key, mask in masks.items()})
    inventory = pd.DataFrame(rows)
    inventory.to_csv(output / "expanded_candidate_inventory.csv", index=False)
    np.savez_compressed(output / "expanded_candidate_grid.npz", **masks)
    save_json(output / "expanded_manifest.json", {
        "grid": asdict(grid), "year": 2025, "season": "cool",
        "distance_origin": "mapped 2025 built-up benchmark within municipality",
        "distance_bands_km": [2, 5, 15, 30, 50], "approved": False,
        "selected_expanded_passages": {
            f"{sector}_{scenario}": selected for (sector, scenario), selected in selection.items()
        },
        "distinct_candidate_cells": int(active.sum()),
        "limitations": (
            "WorldCover 2020/2021 agreement only, not full historical stability; "
            "no final environmental matching; no SUHI."
        ),
    })
    return inventory


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=".")
    args = parser.parse_args()
    print(run_expansion(args.root).to_string(index=False))
