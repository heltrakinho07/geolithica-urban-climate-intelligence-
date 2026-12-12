"""Coverage and thermal comparisons on fixed spatial and temporal support."""
from datetime import date
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

from pipeline.experiment import provenance, save_json
from pipeline.qa_sensitivity import summarize
from pipeline.reference_validation import masked_median, sha
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.thermal_passages import (
    CATALOGS, CLEAR, EMISSIVITY, FOOTPRINT, L2SP, NATIVE, STRUCTURAL, load_period,
)
from pipeline.validation_grid import REFERENCES, SCENARIOS, YEARS, initialize, validation_grid


GAPS = (
    "supported", "no_scene_footprint", "insufficient_l2sp", "possible_emissivity",
    "other_native_lst_gap", "cloud_cirrus_shadow_or_snow", "structural_or_predictor_mask",
    "threshold_loss",
)
GAP_COLORS = ("#247761", "#d8dce1", "#9eb0bf", "#953f7a", "#6c739d",
              "#557eb2", "#d99a55", "#b84d39")


def gap_reasons(flags, valid, minimum=3):
    def count(flag):
        return np.count_nonzero(flags & flag, axis=0)

    footprint, l2sp = count(FOOTPRINT), count(L2SP)
    native, emissivity, clear, structure = (count(flag) for flag in (NATIVE, EMISSIVITY, CLEAR, STRUCTURAL))
    return np.select(
        [valid.sum(axis=0) >= minimum, footprint == 0, l2sp < minimum,
         (native < minimum) & (emissivity < minimum), native < minimum,
         clear < minimum, structure < minimum],
        np.arange(7, dtype=np.uint8),
        default=7,
    ).astype(np.uint8)


def _archive(results):
    manifest = json.loads((results / "rural_reference_validation_manifest.json").read_text(encoding="utf-8"))
    archive = results / "rural_reference_fixed_grid.npz"
    if sha(archive) != manifest["fixed_grid_sha256"]:
        raise ValueError("The fixed reference grid differs from the stage 06 manifest.")
    with np.load(archive, allow_pickle=False) as values:
        masks = dict(values)
    return manifest, masks


def duration_bins(period, days=16):
    anchor = date(period.year, 1 if period.season == "warm" else 6, 1)
    return np.array([(date.fromisoformat(item["date"]) - anchor).days // days
                     for item in period.passes], dtype=int)


def compare_bins(left, right, left_valid, right_valid, minimum=3):
    left_bins, right_bins = duration_bins(left), duration_bins(right)
    common = sorted(set(left_bins) & set(right_bins))
    size = left.lst.shape[1]
    if not common:
        empty = np.full(size, np.nan)
        return empty, np.zeros(size, dtype=int)
    deltas, matches = [], []
    for block in common:
        in_left, in_right = left_bins == block, right_bins == block
        lm, rm = left_valid[in_left], right_valid[in_right]
        common_support = lm.any(axis=0) & rm.any(axis=0)
        matches.append(common_support)
        lmed = masked_median(left.lst[in_left], lm)
        rmed = masked_median(right.lst[in_right], rm)
        deltas.append(lmed - rmed)
    masks = np.stack(matches)
    counts = masks.sum(axis=0)
    median = masked_median(np.stack(deltas), masks)
    support = ((counts >= minimum) & (left_valid.sum(axis=0) >= minimum)
               & (right_valid.sum(axis=0) >= minimum))
    return np.where(support, median, np.nan), counts


def _results_row(period, scenario, name, cells, valid, median, reason):
    qa, distance, minimum = SCENARIOS[scenario]
    count = valid[:, cells].sum(axis=0)
    size = int(cells.sum())
    supported = count >= minimum
    usable = (valid[:, cells].any(axis=1) if size else np.zeros(len(period.passes), dtype=bool))
    dates = sorted({item["date"] for item, selected in zip(period.passes, usable) if selected})
    return {
        "year": period.year, "season": period.season, "scenario": scenario, "domain": name,
        "qa_max_k": qa, "cloud_distance_min_km": distance, "min_passes": minimum,
        "cells": size, "supported_cells": int(supported.sum()),
        "coverage_pct": float(100 * supported.mean()) if size else None,
        "mean_passes_per_cell": float(count.mean()) if size else None,
        "valid_passages_with_any_pixel": int(usable.sum()), "distinct_valid_dates": len(dates),
        "first_valid_date": dates[0] if dates else None, "last_valid_date": dates[-1] if dates else None,
        "valid_dates": "|".join(dates),
        **{f"{label}_cell_pass_pairs": int(np.count_nonzero(period.flags[:, cells] & flag))
           for label, flag in (("footprint", FOOTPRINT), ("l2sp", L2SP), ("emissivity", EMISSIVITY),
                               ("native_lst", NATIVE), ("clear", CLEAR))},
        **{f"lst_{stat}_c": value for stat, value in summarize(median[cells & (reason == 0)]).items()},
        **{f"gap_{label}_cells": int((reason[cells] == index).sum())
           for index, label in enumerate(GAPS) if index > 0},
    }


def _comparisons(period, domains, validities, composites):
    rows = []
    for left, right in (("A", "PRIMARY"), ("B", "PRIMARY"), ("B", "A")):
        lvalid, rvalid = validities[left], validities[right]
        joint_valid = lvalid & rvalid
        joint_count = joint_valid.sum(axis=0)
        pel = (lvalid.sum(axis=0) >= 3) & (rvalid.sum(axis=0) >= 3)
        delta = composites[left] - composites[right]
        paired_left = masked_median(period.lst, lvalid & joint_valid)
        paired_right = masked_median(period.lst, rvalid & joint_valid)
        paired_delta = paired_left - paired_right
        for name, spatial in domains.items():
            both = pel & spatial
            same_pass = (joint_count >= 3) & spatial
            rows.append({
                "year": period.year, "season": period.season, "domain": name,
                "left_scenario": left, "right_scenario": right,
                "spatial_common_cells": int(both.sum()),
                "same_pixel_and_pass_cells": int(same_pass.sum()),
                "same_pixel_and_pass_records": int(joint_count[same_pass].sum()),
                "median_delta_same_support_c": summarize(paired_delta[same_pass])["median"],
                **{f"delta_spatial_{key}_c": value for key, value in summarize(delta[both]).items()},
            })
    return rows


def _draw_gaps(results, context, history, domains):
    reasons = np.stack(history)
    freq = np.stack([(reasons == code).sum(0) for code in range(len(GAPS))])
    persistent = (freq[1:].sum(0) >= len(reasons) / 2) & (context.vector(context.land))
    dominant = freq[1:].argmax(0) + 1
    rows = []
    for name, array in domains.items():
        selected = array & (freq[1:].sum(0) >= len(reasons) / 2)
        rows.append({
            "domain": name, "cells": int(array.sum()), "persistent_gap_cells": int(selected.sum()),
            **{f"dominant_{label}": int((selected & (dominant == i)).sum())
               for i, label in enumerate(GAPS) if i > 0},
        })
    pd.DataFrame(rows).to_csv(results / "temporal_qa_persistent_gaps.csv", index=False)
    view = np.where(persistent, dominant, np.where(context.vector(context.land), 0, -1))
    grid = context.grid
    fig, ax = plt.subplots(figsize=(8.6, 6), layout="constrained")
    ax.imshow(np.ma.masked_less(context.raster(view, fill=-1), 0),
              extent=np.array(grid.extent) / 1000, interpolation="nearest",
              cmap=ListedColormap(GAP_COLORS), norm=BoundaryNorm(np.arange(-.5, 8.5), 8))
    names = ("Suporte em mais de metade dos períodos", "Sem cena no pixel", "Poucas cenas L2SP",
             "Possível lacuna de emissividade", "Outra lacuna de LST", "Nuvem, cirrus, sombra ou neve",
             "Máscara estrutural ou de índices", "Limiares de incerteza ou distância")
    ax.legend(handles=[Patch(color=color, label=label) for color, label in zip(GAP_COLORS, names)],
              loc="upper left", fontsize=8, bbox_to_anchor=(1.02, 1))
    ax.set(xlabel="Este UTM (km)", ylabel="Norte UTM (km)",
           title="Lacunas recorrentes · cenário principal")
    fig.savefig(results / "temporal_qa_gap_map.png", dpi=170)
    plt.close(fig)


def run_temporal_validation(root, refresh=False):
    root = Path(root)
    results = root / "results"
    initialize()
    context = validation_grid(root)
    refs, masks = _archive(results)
    domains = {name: context.vector(mask) for name, mask in context.domains().items()}
    domains["FIXED_CANDIDATES"] = masks["fixed_core"]
    domains.update({name: masks[name] for name in REFERENCES})
    comparison, historical, coverage, passages, scenes, gaps = [], [], [], [], [], []
    anchors = {season: load_period(root, context, 2025, season, refresh)
               for season in ("warm", "cool")}
    for year in YEARS:
        for season in ("warm", "cool"):
            period = anchors[season] if year == 2025 else load_period(root, context, year, season, refresh)
            passes_lookup = {key: entry["pass_id"] for entry in period.passes for key in entry["scenes"]}
            for item in period.scene_rows:
                scenes.append({"year": year, "season": season,
                               "pass_id": passes_lookup[item["LANDSAT_PRODUCT_ID"]], **item})
            passages.extend({"year": year, "season": season, **record,
                             "scenes": "|".join(record["scenes"]),
                             "rows": "|".join(map(str, record["rows"]))}
                            for record in period.passes)
            validities, composites = {}, {}
            for scenario in SCENARIOS:
                valid = period.valid(scenario)
                validities[scenario] = valid
                med = masked_median(period.lst, valid)
                composites[scenario] = med
                reason = gap_reasons(period.flags, valid)
                if scenario == "PRIMARY":
                    gaps.append(reason)
                coverage.extend(_results_row(period, scenario, name, mask, valid, med, reason)
                                for name, mask in domains.items())
                if year != 2025:
                    delta, count = compare_bins(period, anchors[season], valid, anchors[season].valid(scenario))
                    for name, mask in domains.items():
                        common = mask & np.isfinite(delta)
                        historical.append({
                            "year_minus_2025": year, "season": season, "scenario": scenario,
                            "domain": name, "common_spatial_cells": int(common.sum()),
                            "median_shared_time_windows": float(np.median(count[common])) if common.any() else None,
                            **{f"delta_{key}_c": value for key, value in summarize(delta[common]).items()},
                        })
            comparison.extend(_comparisons(period, domains, validities, composites))

    frame = pd.DataFrame(coverage)
    frame.to_csv(results / "temporal_qa_validation.csv", index=False)
    pd.DataFrame(comparison).to_csv(results / "temporal_qa_common_support.csv", index=False)
    pd.DataFrame(historical).to_csv(results / "temporal_qa_2025_matched_windows.csv", index=False)
    pd.DataFrame(passages).to_csv(results / "temporal_landsat_acquisitions.csv", index=False)
    pd.DataFrame(scenes).to_csv(results / "temporal_landsat_scene_inventory.csv", index=False)
    _draw_gaps(results, context, gaps, domains)
    save_json(results / "temporal_qa_manifest.json", {
        **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
        "years": YEARS, "scenarios": SCENARIOS, "collections": CATALOGS,
        "dates": {"warm": ["01-01", "04-01"], "cool": ["06-01", "09-01"]},
        "passage_key": ["SPACECRAFT_ID", "UTC date", "WRS_PATH"],
        "row_choice": "most restrictive eligible tier then minimum ST_QA",
        "fixed_grid_sha256": refs["fixed_grid_sha256"], "references_status": "provisional",
        "matched_calendar_windows_days": 16, "minimum_matched_windows": 3,
        "scene_groups": len(passages), "original_scenes": len(scenes),
        "deduplicated_scenes": len(scenes) - len(passages),
    })
    return frame
