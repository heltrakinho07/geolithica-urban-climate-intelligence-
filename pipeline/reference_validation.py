"""Reproducible rural screening. All suggested masks require scientific approval."""
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path

import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from rasterio.features import shapes
from rasterio.transform import from_origin
from scipy.ndimage import distance_transform_edt
from shapely.geometry import shape
from shapely.ops import unary_union

from pipeline.experiment import provenance, save_json
from pipeline.experiment_grid import Grid
from pipeline.reference_evidence import OPTICAL_YEARS, fetch_evidence
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.thermal_passages import EMISSIVITY, L2SP, NATIVE, load_period
from pipeline.validation_grid import (
    REFERENCES, SCENARIOS, SECTORS, SECTOR_NAMES, initialize, validation_grid,
)

CLASSES = (10, 20, 30, 40, 50, 60, 70, 80, 90, 95, 100)
NATURAL = (10, 20, 30)
MARGINS = {"elevation_m": 30, "slope_deg": 4, "coast_km": 3, "river_km": 4, "ndmi_s2": 0.10}
CORE_PIXELS, CORE_FRACTION = 25, 0.50
RURAL_FRACTION, URBAN_FRACTION = 0.30, 0.05


def masked_median(values, mask, axis=0):
    return np.ma.median(np.ma.array(values, mask=~mask), axis=axis).filled(np.nan)


def sha(path):
    return sha256(Path(path).read_bytes()).hexdigest()


def historical_screen(data):
    quality = np.stack([data[f"ln{y}"] >= 2 for y in OPTICAL_YEARS])
    dw_quality = np.stack([data[f"dw_n{y}"] >= 3 for y in OPTICAL_YEARS])
    built_history = np.logical_or.reduce([data[f"dw_built{y}"] == 1 for y in OPTICAL_YEARS])
    adequate = ((quality.sum(0) >= 8) & (quality[:3].sum(0) >= 2)
                & (quality[-3:].sum(0) >= 2))
    dw_adequate = ((dw_quality.sum(0) >= 8) & (dw_quality[:3].sum(0) >= 1)
                   & (dw_quality[-3:].sum(0) >= 2))
    shifts = {}
    persistent = np.zeros(adequate.shape, dtype=bool)
    for index in ("ndvi", "ndmi"):
        values = np.stack([data[f"{index}{y}"] for y in OPTICAL_YEARS])
        valid = quality & np.isfinite(values)
        early = masked_median(values[:3], valid[:3])
        late = masked_median(values[-3:], valid[-3:])
        shifts[index] = np.abs(late - early)
        large = ((np.abs(values[3:] - early) > 0.25) & valid[3:]).sum(0)
        persistent |= large >= 2
    sentinel_ok = (data["s2_n2025"] >= 3) & (data["s2_n2026"] >= 3)
    ndmi25 = np.where(sentinel_ok, data["s2_ndmi2025"], np.nan)
    ndmi26 = np.where(sentinel_ok, data["s2_ndmi2026"], np.nan)
    ndvi25 = np.where(sentinel_ok, data["s2_ndvi2025"], np.nan)
    ndvi26 = np.where(sentinel_ok, data["s2_ndvi2026"], np.nan)
    sentinel_stable = sentinel_ok & (np.abs(ndmi26 - ndmi25) <= 0.20) & (
        np.abs(ndvi26 - ndvi25) <= 0.20
    )
    cover = (data["wc20"] == data["wc21"]) & np.isin(data["wc21"], (*NATURAL, 40)) & (
        data["historical_water"] == 0
    )
    stable = (cover & (data["elevation_ok"] == 1) & adequate & dw_adequate & ~built_history
              & ~persistent & (shifts["ndvi"] <= 0.15) & (shifts["ndmi"] <= 0.15)
              & sentinel_stable)
    return {
        "cover": cover, "optical_ok": adequate, "dw_ok": dw_adequate,
        "dw_built": built_history, "stable": stable, "landsat_years": quality.sum(0),
        "dw_years": dw_quality.sum(0), "delta_ndvi": shifts["ndvi"],
        "delta_ndmi": shifts["ndmi"], "s2_ok": sentinel_ok,
        "ndmi_s2": (ndmi25 + ndmi26) / 2,
    }


def _mean_on(values, domain):
    use = values[domain & np.isfinite(values)]
    return float(use.mean()) if len(use) else None


def _median_on(values, domain):
    use = values[domain & np.isfinite(values)]
    return float(np.median(use)) if len(use) else None


def _vegetation_composition(classes, cells):
    return np.array([np.mean(classes[cells] == value) for value in (*NATURAL, 40)])


def environmental_metrics(fields, classification, sector, candidate, nearby, core_ok):
    if sector.sum() < 100 or not candidate.any():
        invalid = "insufficient_sector_benchmark" if sector.sum() < 100 else "empty_fixed_core"
        failures = [invalid]
        if not core_ok:
            failures.insert(0, "small_fixed_core")
        if not nearby:
            failures.insert(0, "outside_nearest_sector")
        return False, None, failures, None, {}, {}
    reasons = []
    if not nearby:
        reasons.append("outside_nearest_sector")
    if not core_ok:
        reasons.append("small_fixed_core")
    bounds, contributions, candidate_metrics = {}, [], {}
    for name, margin in MARGINS.items():
        values = fields[name][sector & np.isfinite(fields[name])]
        median = _median_on(fields[name], candidate)
        if len(values) < 100 or median is None:
            reasons.append(f"insufficient_{name}")
            continue
        lo, centre, hi = np.percentile(values, [5, 50, 95])
        bounds[name] = [float(lo - margin), float(hi + margin)]
        candidate_metrics[name] = median
        if not lo - margin <= median <= hi + margin:
            reasons.append(f"outside_{name}")
        contributions.append(abs(median - centre) / (hi - lo + 2 * margin))
    composition = float(np.abs(_vegetation_composition(classification, sector)
                               - _vegetation_composition(classification, candidate)).sum() / 2)
    if composition > 0.65:
        reasons.append("landcover_composition")
    score = float(np.mean([*contributions, composition]))
    return not reasons, score, reasons, composition, bounds, candidate_metrics


def _availability(context, inventory, core, periods):
    rows = []
    blocks = context.vector(context.block)
    sectors = {name: context.vector(mask) for name, mask in context.sectors().items()}
    for period in periods:
        for scenario in SCENARIOS:
            valid = period.valid(scenario)
            share = {key: valid[:, mask].mean(axis=1) for key, mask in sectors.items()}
            for candidate in inventory:
                original = blocks == candidate
                selected = original & core
                for representation, block in (("step05", original), ("fixed_core", selected)):
                    block_pixels = int(block.sum())
                    block_pct = valid[:, block].mean(axis=1) if block_pixels else None
                    counts = valid[:, block].sum(axis=0)
                    for sector in SECTORS:
                        same = (block_pct >= RURAL_FRACTION) & (share[sector] >= URBAN_FRACTION) if (
                            block_pixels
                        ) else np.zeros(len(period.passes), dtype=bool)
                        rows.append({
                            "candidate_id": candidate, "sector": sector,
                            "year": period.year, "season": period.season, "scenario": scenario,
                            "representation": representation,
                            "pixels": block_pixels,
                            "passages_rural_30pct": int((block_pct >= RURAL_FRACTION).sum()) if (
                                block_pixels
                            ) else 0,
                            "simultaneous_passages": int(same.sum()),
                            "simultaneous_dates": "|".join(
                                item["date"] for item, use in zip(period.passes, same) if use
                            ),
                            "coverage_3pass_pct": float(100 * (counts >= 3).mean()) if block_pixels else None,
                            "simultaneous_3pass_coverage_pct": (
                                float(100 * (valid[same][:, block].sum(axis=0) >= 3).mean())
                                if block_pixels else None
                            ),
                        })
    return pd.DataFrame(rows)


def _reference_support(context, membership, periods):
    sectors = {"MAPUTO": context.vector(context.land),
               **{name: context.vector(mask) for name, mask in context.sectors().items()}}
    rows = []
    for period in periods:
        for scenario in SCENARIOS:
            valid = period.valid(scenario)
            urban_cover = {key: valid[:, mask].mean(axis=1) for key, mask in sectors.items()}
            for name, mask in membership.items():
                pixels = int(mask.sum())
                areas = valid[:, mask].sum(axis=1)
                admitted = areas >= max(100, np.ceil(0.5 * pixels))
                flags = period.flags[:, mask]
                base = {
                    "reference_id": name, "year": period.year, "season": period.season,
                    "scenario": scenario, "fixed_pixels": pixels,
                    "passages_with_l2sp": int(np.any(flags & L2SP, axis=1).sum()),
                    "passages_with_emissivity": int(np.any(flags & EMISSIVITY, axis=1).sum()),
                    "passages_with_native_lst": int(np.any(flags & NATIVE, axis=1).sum()),
                    "passages_with_eligible_rural_mean": int(admitted.sum()),
                }
                for sector, cover in urban_cover.items():
                    simultaneous = admitted & (cover >= URBAN_FRACTION)
                    rows.append({
                        **base, "urban_domain": sector,
                        "simultaneous_passages": int(simultaneous.sum()),
                        "simultaneous_dates": "|".join(
                            passage["date"] for passage, keep in zip(period.passes, simultaneous) if keep
                        ),
                    })
    return pd.DataFrame(rows)


def _spatial_summary(root, context):
    results = Path(root) / "results"
    metadata = json.loads((results / "rural_manifest_2025.json").read_text(encoding="utf-8"))
    grid = Grid(**metadata["grid"])
    north_rows = np.nonzero(np.isin(context.district, SECTORS["NORTH"]))[0]
    cut = context.grid.north - (int(north_rows.max()) + 1) * context.grid.scale
    southern = grid.north - (np.arange(grid.height) + 0.5) * grid.scale < cut
    with np.load(results / "rural_aligned_2025.npz", allow_pickle=False) as history:
        stages = {key: history[key] for key in ("ring", "stable", "matching")}
        stages["blocks"] = history["blocks"] > 0
        rows = [
            {"stage05_class": name, "cells_south": int(mask[southern, :].sum()),
             "cells_north": int(mask[~southern, :].sum()),
             "south_pct": float(100 * mask[southern, :].sum() / mask.sum())}
            for name, mask in stages.items()
        ]
    return cut, pd.DataFrame(rows)


def _fixed_geometries(results, context, masks):
    transform = from_origin(context.grid.west, context.grid.north,
                            context.grid.scale, context.grid.scale)
    features = []
    for name, vector in masks.items():
        if not vector.any():
            continue
        raster = context.raster(vector.astype(np.uint8))
        polygons = [shape(item) for item, _ in shapes(raster, mask=raster > 0, transform=transform)]
        features.append({
            "reference_id": name, "status": "provisional", "fixed_pixels": int(vector.sum()),
            "geometry": unary_union(polygons),
        })
    path = results / "rural_reference_fixed_masks.geojson"
    if features:
        gpd.GeoDataFrame(features, crs=context.grid.crs).to_crs(4326).to_file(path, driver="GeoJSON")
    else:
        save_json(path, {"type": "FeatureCollection", "features": []})


def _review_map(results, context, near, comparable, cut):
    key_colors = {"NORTH": "#28537c", "SOUTH": "#248171", "ISLAND": "#985e26"}
    x0, x1, y0, y1 = np.array(context.grid.extent) / 1000
    fig, axes = plt.subplots(1, 2, figsize=(11, 7), layout="constrained", sharex=True, sharey=True)
    for ax in axes:
        for key, districts in SECTORS.items():
            r, c = np.where(np.isin(context.district, districts))
            ax.scatter(x0 + (c + .5) / 10, y1 - (r + .5) / 10, color=key_colors[key], s=0.3,
                       rasterized=True, label=SECTOR_NAMES[key])
        ax.axhline(cut / 1000, linestyle=":", color="#60646a", linewidth=1)
        ax.set(xlabel="Este UTM (km)", aspect="equal", xlim=(x0, x1), ylim=(y0, y1))
    for ax, data, title in zip(axes, (near, comparable), ("Sector mais próximo", "Correspondência provisória")):
        for name, color in {**key_colors, "NONE": "#cfcfcd"}.items():
            r, c = np.nonzero(context.raster(data == name))
            if r.size:
                ax.scatter(x0 + (c + .5) / 10, y1 - (r + .5) / 10, color=color, s=3, alpha=.72,
                           marker="s", label="Sem correspondência" if name == "NONE" else None)
        ax.set_title(title)
    axes[0].set_ylabel("Norte UTM (km)")
    axes[1].legend(loc="lower right", frameon=True, fontsize=8, markerscale=2)
    fig.suptitle("Revisão das referências rurais · Maputo · EPSG:32736")
    fig.savefig(results / "rural_reference_validation_map.png", dpi=180)
    plt.close(fig)


def run_reference_validation(root, refresh=False):
    root = Path(root)
    results = root / "results"
    fetch_evidence(root, refresh)
    initialize()
    context = validation_grid(root)
    sources = json.loads((results / "rural_evidence_manifest.json").read_text(encoding="utf-8"))
    with np.load(results / sources["evidence_archive"], allow_pickle=False) as stored:
        data = dict(stored)
    analysis = historical_screen(data)
    block = context.vector(context.block)
    cover = data["wc21"]
    fixed = analysis["stable"] & (block > 0)
    sectors = context.sectors()
    sector_names = list(SECTORS)
    distances = np.stack([
        context.vector(distance_transform_edt(~sectors[name], sampling=context.grid.scale))
        for name in sector_names
    ])
    fields = {**data, "ndmi_s2": analysis["ndmi_s2"]}
    benchmark = {name: context.vector(mask) & analysis["cover"] & analysis["s2_ok"]
                 for name, mask in sectors.items()}
    ids = [int(key) for key in np.unique(block[block > 0])]
    areas, records = [], []
    closest_points = np.full(block.shape, "", dtype="<U6")
    matched_points = np.full(block.shape, "", dtype="<U6")
    membership = {key: np.zeros(block.shape, dtype=bool) for key in REFERENCES}
    for candidate in ids:
        original = block == candidate
        core = original & fixed
        nearest_at_block = np.argmin([np.median(distance[original]) for distance in distances])
        nearest = sector_names[nearest_at_block]
        closest_points[original] = nearest
        matched_points[original] = "NONE"
        count, available = int(original.sum()), int(core.sum())
        core_ok = available >= CORE_PIXELS and available / count >= CORE_FRACTION
        info = {
            "candidate_id": candidate, "nearest_sector": nearest,
            "eligible_pixels": count, "eligible_area_km2": count / 100,
            "stable_pixels": available, "stable_area_km2": available / 100,
            "stable_pct": 100 * available / count,
            "landsat_adequate_pct": 100 * analysis["optical_ok"][original].mean(),
            "dw_adequate_pct": 100 * analysis["dw_ok"][original].mean(),
            "dw_built_evidence_pct": 100 * analysis["dw_built"][original].mean(),
            "sentinel_paired_support_pct": 100 * analysis["s2_ok"][original].mean(),
            "median_landsat_years_observed": _median_on(analysis["landsat_years"], original),
            "median_dw_years_observed": _median_on(analysis["dw_years"], original),
            "landsat_abs_delta_ndvi": _median_on(analysis["delta_ndvi"], original),
            "landsat_abs_delta_ndmi": _median_on(analysis["delta_ndmi"], original),
            **{f"wc2020_{key}_pct": 100 * (data["wc20"][original] == key).mean() for key in CLASSES},
            **{f"wc2021_{key}_pct": 100 * (cover[original] == key).mean() for key in CLASSES},
        }
        for name in ("elevation_m", "slope_deg", "coast_km", "river_km", "built_km", "ndmi_s2"):
            info[f"median_{name}"] = _median_on(fields[name], original)
            info[f"core_median_{name}"] = _median_on(fields[name], core)

        assigned = []
        for index, name in enumerate(SECTORS):
            comparable, score, reasons, composition, bounds, metrics = environmental_metrics(
                fields, cover, benchmark[name], core, name == nearest, core_ok
            )
            if comparable:
                assigned.append(name)
                membership[f"REF_{name}"] |= core
                membership["REF_GLOBAL"] |= core
                matched_points[original] = name
            records.append({
                "candidate_id": candidate, "sector": name, "sector_name": SECTOR_NAMES[name],
                "benchmark_pixels": int(benchmark[name].sum()), "stable_pixels": available,
                "median_distance_to_sector_km": float(np.median(distances[index, original]) / 1000),
                "environmental_distance": score, "landcover_total_variation": composition,
                "decision": "provisional_match" if comparable else "excluded_from_set",
                "reasons": "|".join(reasons) if reasons else "passed_stability_location_and_environment",
                "calipers_json": json.dumps(bounds), "core_medians_json": json.dumps(metrics),
            })
        info["matched_sector"] = "|".join(assigned)
        areas.append(info)

    membership["REF_NATURAL"] = membership["REF_GLOBAL"] & np.isin(cover, NATURAL)
    membership["REF_AGRICULTURAL"] = membership["REF_GLOBAL"] & (cover == 40)
    periods = [load_period(root, context, 2025, season) for season in ("warm", "cool")]
    thermal = _availability(context, ids, fixed, periods)
    thermal.to_csv(results / "rural_reference_thermal_coverage.csv", index=False)
    reference_support = _reference_support(context, membership, periods)
    reference_support.to_csv(results / "rural_reference_set_support_2025.csv", index=False)
    scoring = pd.DataFrame(records)
    for season in ("warm", "cool"):
        for scenario in SCENARIOS:
            rows = thermal[(thermal.season == season) & (thermal.scenario == scenario)
                           & (thermal.representation == "fixed_core")]
            counts = rows.set_index(["candidate_id", "sector"])["simultaneous_passages"]
            scoring[f"simultaneous_{season}_{scenario}"] = [
                counts.loc[entry.candidate_id, entry.sector] for entry in scoring.itertuples()
            ]
    warm = scoring[[f"simultaneous_warm_{scenario}" for scenario in SCENARIOS]].max(axis=1)
    cool = scoring[[f"simultaneous_cool_{scenario}" for scenario in SCENARIOS]].max(axis=1)
    scoring["thermal_review_2025"] = np.select(
        [scoring["decision"] != "provisional_match", (warm == 0) & (cool == 0), (warm < 3) | (cool < 3)],
        ["environmentally_excluded", "no_simultaneous_passes", "insufficient_simultaneous_passes"],
        default="review_simultaneous_passes",
    )
    scoring = scoring.sort_values(["sector", "decision", "environmental_distance", "candidate_id"])
    scoring.to_csv(results / "rural_reference_validation.csv", index=False)
    inventory = pd.DataFrame(areas).sort_values("candidate_id")
    inventory.to_csv(results / "rural_reference_inventory.csv", index=False)
    geo = gpd.read_file(results / "rural_candidate_footprints_2025.geojson")
    public_fields = ["candidate_id", "nearest_sector", "eligible_area_km2", "stable_area_km2",
                     "matched_sector", "median_elevation_m", "median_slope_deg", "median_coast_km"]
    geo.merge(inventory[public_fields], on="candidate_id", validate="one_to_one").to_file(
        results / "rural_reference_candidates.geojson", driver="GeoJSON"
    )
    _fixed_geometries(results, context, membership)
    np.savez_compressed(results / "rural_reference_fixed_grid.npz", fixed_core=fixed,
                        built_urban=(cover == 50) & (data["dw_built2025"] == 1)
                        & context.vector(context.land), **membership)
    cut, spatial = _spatial_summary(root, context)
    spatial.to_csv(results / "rural_candidate_spatial_distribution.csv", index=False)
    _review_map(results, context, closest_points, matched_points, cut)
    sets = {}
    for name, mask in membership.items():
        n = int(mask.sum())
        observations = reference_support[reference_support.reference_id == name]
        simultaneous = observations["simultaneous_passages"]
        if n == 0:
            thermal_review = "unavailable"
        elif n < 100:
            thermal_review = "below_protocol_minimum_rural_cells"
        elif not observations["passages_with_native_lst"].max():
            thermal_review = "no_native_lst_2025"
        elif simultaneous.max() < 3:
            thermal_review = "insufficient_simultaneous_passages"
        else:
            thermal_review = "review_simultaneous_passages"
        sets[name] = {"status": "provisional" if n else "unavailable",
                      "pixels": n, "area_km2": n / 100, "thermal_review_2025": thermal_review,
                      "max_simultaneous_passages_2025": int(simultaneous.max()),
                      "blocks": len(np.unique(block[mask])),
                      "reason": "" if n else "No comparable fixed cells under the current criteria."}
    scoring_summary = {
        "candidate_counts": {key: int((inventory.nearest_sector == key).sum()) for key in SECTORS},
        "matched_counts": {key: int((inventory.matched_sector == key).sum()) for key in SECTORS},
    }
    trace = provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS})
    trace["versions"].update({name: version(name) for name in ("rasterio", "scipy")})
    save_json(results / "rural_reference_validation_manifest.json", {
        **trace,
        "grid": asdict(context.grid), "min_fixed_pixels": CORE_PIXELS,
        "min_fixed_fraction": CORE_FRACTION, "caliper_margins": MARGINS,
        "minimum_rural_pass_fraction": RURAL_FRACTION,
        "minimum_urban_pass_fraction": URBAN_FRACTION,
        "sector_district_ids": SECTORS, "south_partition_northing_m": cut,
        "fixed_mask_sha256": sha(results / "rural_reference_fixed_masks.geojson"),
        "fixed_grid_sha256": sha(results / "rural_reference_fixed_grid.npz"),
        "evidence_manifest_sha256": sha(results / "rural_evidence_manifest.json"),
        "candidate_input_sha256": sha(results / "rural_candidate_footprints_2025.geojson"),
        "sets": sets, **scoring_summary, "approved": False,
    })
    print(f"Resultados rurais: {len(inventory)} blocos, {int(fixed.sum())} células estáveis.", flush=True)
    return inventory, scoring
