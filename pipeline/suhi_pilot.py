"""Approval-gated SUHI pilot. The scientific approver supplies the reference mask identity."""
from datetime import date
import json
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

from pipeline.experiment import save_json
from pipeline.qa_sensitivity import summarize
from pipeline.reference_validation import masked_median, sha
from pipeline.temporal_validation import _archive
from pipeline.thermal_passages import load_period
from pipeline.validation_grid import REFERENCES, SCENARIOS, initialize, validation_grid


MIN_RURAL_CELLS = 100
MIN_RURAL_COVERAGE = 0.50
MIN_URBAN_COVERAGE = 0.05
BOOTSTRAP_DRAWS = 200
BOOTSTRAP_SEED = 20250130


def load_approval(results, approval_path=None):
    default = results / "rural_reference_approval.json"
    path = Path(approval_path) if approval_path is not None else default
    if not path.is_file():
        raise PermissionError("O piloto SUHI aguarda aprovação científica explícita das referências.")
    document = json.loads(path.read_text(encoding="utf-8"))
    reviewer = document.get("approved_by")
    if document.get("approved") is not True or not isinstance(reviewer, str) or not reviewer.strip():
        raise PermissionError("O documento precisa registar a aprovação e o responsável científico.")
    date.fromisoformat(document["approved_on"])
    references = document.get("reference_ids", [])
    if not isinstance(references, list) or not references or any(ref not in REFERENCES for ref in references):
        raise ValueError("Indique conjuntos de referência válidos e revistos.")
    if len(references) != len(set(references)) or document.get("primary_reference") not in references:
        raise ValueError("Os conjuntos devem ser únicos e incluir a referência principal.")
    for file, key in (
        ("rural_reference_fixed_masks.geojson", "fixed_mask_sha256"),
        ("rural_reference_fixed_grid.npz", "fixed_grid_sha256"),
    ):
        if document.get(key) != sha(results / file):
            raise PermissionError(f"A aprovação não corresponde a {file}.")
    manifest, masks = _archive(results)
    if any(manifest["sets"][ref]["status"] != "provisional" or not masks[ref].any()
           for ref in references):
        raise ValueError("A aprovação abrange um conjunto indisponível.")
    return document, masks


def admitted_rural_means(lst, valid, rural, min_cells=MIN_RURAL_CELLS, min_fraction=MIN_RURAL_COVERAGE):
    count = valid[:, rural].sum(axis=1)
    total = int(rural.sum())
    minimum = max(min_cells, int(np.ceil(total * min_fraction)))
    admitted = count >= minimum
    values = np.where(valid[:, rural], lst[:, rural], 0)
    mean = np.full(len(count), np.nan)
    mean[admitted] = values.sum(axis=1)[admitted] / count[admitted]
    return mean, count, admitted


def _clusters(lst, valid, mask, group):
    clusters = np.unique(group[mask])
    sums, counts = [], []
    for cluster in clusters:
        part = mask & (group == cluster)
        counts.append(valid[:, part].sum(axis=1))
        sums.append(np.where(valid[:, part], lst[:, part], 0).sum(axis=1))
    return np.stack(sums, axis=1), np.stack(counts, axis=1)


def _draw_cluster_means(totals, counts, rng):
    n = totals.shape[1]
    draw = rng.integers(n, size=n)
    num, den = totals[:, draw].sum(axis=1), counts[:, draw].sum(axis=1)
    return np.divide(num, den, out=np.full(len(num), np.nan), where=den > 0)


def paired_cluster_bootstrap(lst, valid, urban, rural, date_mask, group,
                             draws=BOOTSTRAP_DRAWS, seed=BOOTSTRAP_SEED, dates=None):
    use = np.flatnonzero(date_mask)
    if not urban.any() or not rural.any() or len(use) < 3:
        return {"bootstrap_draws_used": 0, "ci_p025_c": None, "ci_p975_c": None}
    rng = np.random.default_rng(seed)
    u = _clusters(lst[use], valid[use], urban, group)
    r = _clusters(lst[use], valid[use], rural, group)
    day_labels = np.asarray(dates)[use] if dates is not None else use
    day_groups = [np.flatnonzero(day_labels == day) for day in np.unique(day_labels)]
    if len(day_groups) < 3 or min(u[0].shape[1], r[0].shape[1]) < 2:
        return {"bootstrap_draws_used": 0, "ci_p025_c": None, "ci_p975_c": None}
    samples = []
    for _ in range(draws):
        delta = _draw_cluster_means(*u, rng) - _draw_cluster_means(*r, rng)
        drawn_dates = rng.integers(len(day_groups), size=len(day_groups))
        chosen = delta[np.concatenate([day_groups[i] for i in drawn_dates])]
        chosen = chosen[np.isfinite(chosen)]
        if len(chosen) >= 3:
            samples.append(float(np.median(chosen)))
    limits = np.percentile(samples, [2.5, 97.5]) if samples else (None, None)
    return {"bootstrap_draws_used": len(samples), "ci_p025_c": limits[0], "ci_p975_c": limits[1]}


def _block_ids(context):
    rows, cols = np.nonzero(context.active)
    gx = np.floor_divide(context.grid.west + cols * context.grid.scale, 1000)
    gy = np.floor_divide(context.grid.north - rows * context.grid.scale - 1, 1000)
    return gx + 10_000 * gy


def _geotiff(path, context, anomaly, count, built, reference):
    grid = context.grid
    land = context.vector(context.land)
    nodata = -9999.0
    layers = (
        np.where(land & (count >= 3), anomaly, nodata),
        np.where(built & (count >= 3), anomaly, nodata),
        np.where(land, count, nodata),
    )
    with rasterio.open(
        path, "w", driver="GTiff", width=grid.width, height=grid.height, count=3,
        dtype="float32", nodata=nodata, crs=grid.crs, compress="deflate",
        transform=from_origin(grid.west, grid.north, grid.scale, grid.scale),
    ) as raster:
        for i, (values, label) in enumerate(zip(layers, (
            "municipal_land_anomaly_c", "built_suhii_c", "valid_pass_count",
        )), start=1):
            raster.write(context.raster(values.astype(np.float32), fill=nodata), i)
            raster.set_band_description(i, label)
        raster.update_tags(year=2025, reference=reference, scenario="PRIMARY",
                           band_1_2_units="degC", band_3_units="count")


def run_suhi_pilot(root, approval_path=None):
    root = Path(root)
    results = root / "results"
    approval, masks = load_approval(results, approval_path)
    initialize()
    context = validation_grid(root)
    domains = {name: context.vector(mask) for name, mask in context.domains().items()}
    unit_masks = {(name, label): domain & selected for name, domain in domains.items()
                  for label, selected in (("municipal_land", np.ones_like(domain)),
                                          ("built_surface", masks["built_urban"]))}
    clusters = _block_ids(context)
    acquisitions, districts, comparisons = [], [], []
    for season in ("warm", "cool"):
        period = load_period(root, context, 2025, season)
        dates = [item["date"] for item in period.passes]
        for scenario in SCENARIOS:
            valid = period.valid(scenario)
            seasonal_references = {}
            for reference in approval["reference_ids"]:
                rural = masks[reference]
                rmean, rcount, admitted = admitted_rural_means(period.lst, valid, rural)
                seasonal_references[reference] = (rmean, admitted)
                for (name, surface), urban in unit_masks.items():
                    urban_total = int(urban.sum())
                    counts = valid[:, urban].sum(axis=1)
                    u_sums = np.where(valid[:, urban], period.lst[:, urban], 0).sum(axis=1)
                    active = admitted & (counts >= max(1, np.ceil(MIN_URBAN_COVERAGE * urban_total)))
                    umean = np.divide(u_sums, counts, out=np.full(len(counts), np.nan), where=counts > 0)
                    for j, item in enumerate(period.passes):
                        acquisitions.append({
                            "season": season, "scenario": scenario, "reference": reference,
                            "date": item["date"], "pass_id": item["pass_id"], "domain": name,
                            "surface": surface, "urban_pixels": int(counts[j]),
                            "rural_pixels": int(rcount[j]), "admitted": bool(active[j]),
                            "urban_lst_mean_c": float(umean[j]) if active[j] else None,
                            "rural_lst_mean_c": float(rmean[j]) if active[j] else None,
                            "urban_minus_rural_c": float(umean[j] - rmean[j]) if active[j] else None,
                        })
                    local = valid & active[:, None]
                    anomaly = masked_median(period.lst - rmean[:, None], local)
                    count = local.sum(axis=0)
                    supported = urban & (count >= 3)
                    districts.append({
                        "season": season, "scenario": scenario, "reference": reference,
                        "domain": name, "surface": surface, "eligible_pixels": urban_total,
                        "supported_pixels": int(supported.sum()),
                        "admitted_passages": int(active.sum()),
                        **{f"anomaly_{key}_c": value for key, value in summarize(anomaly[supported]).items()},
                        **paired_cluster_bootstrap(
                            period.lst, valid, urban, rural, active, clusters, dates=dates
                        ),
                    })
                    if (scenario == "PRIMARY" and reference == approval["primary_reference"]
                            and name == "MAPUTO" and surface == "municipal_land"):
                        _geotiff(results / f"suhi_{season}_2025.tif", context, anomaly, count,
                                  masks["built_urban"], reference)
            principal = approval["primary_reference"]
            baseline, available = seasonal_references[principal]
            for name, (rmean, admitted) in seasonal_references.items():
                if name == principal:
                    continue
                for (domain, surface), urban in unit_masks.items():
                    urban_count = valid[:, urban].sum(axis=1)
                    shared = available & admitted & (
                        urban_count >= max(1, np.ceil(MIN_URBAN_COVERAGE * urban.sum()))
                    )
                    comparisons.append({
                        "season": season, "scenario": scenario, "domain": domain, "surface": surface,
                        "reference": name, "comparison_reference": principal,
                        "common_passages": int(shared.sum()),
                        **{f"paired_delta_{key}_c": value
                           for key, value in summarize(baseline[shared] - rmean[shared]).items()},
                    })
    pd.DataFrame(acquisitions).to_csv(results / "suhi_scene_statistics_2025.csv", index=False)
    pd.DataFrame(districts).to_csv(results / "suhi_district_statistics_2025.csv", index=False)
    sensitivity_columns = ["season", "scenario", "domain", "surface", "reference",
                           "comparison_reference", "common_passages", "paired_delta_mean_c",
                           "paired_delta_median_c", "paired_delta_std_c", "paired_delta_p05_c",
                           "paired_delta_p95_c"]
    pd.DataFrame(comparisons, columns=sensitivity_columns).to_csv(
        results / "suhi_reference_sensitivity_2025.csv", index=False
    )
    save_json(results / "suhi_pilot_manifest_2025.json", {
        "approval": approval, "minimum_rural_cells": MIN_RURAL_CELLS,
        "minimum_rural_coverage": MIN_RURAL_COVERAGE, "minimum_urban_coverage": MIN_URBAN_COVERAGE,
        "uncertainty": {"spatial_cluster_m": 1000, "date_clusters": "UTC acquisition date",
                        "bootstrap_draws": BOOTSTRAP_DRAWS, "seed": BOOTSTRAP_SEED,
                        "estimand": "median of acquisition-wise urban minus rural area means"},
        "raster_scenario": "PRIMARY", "scenario_settings": SCENARIOS,
    })
