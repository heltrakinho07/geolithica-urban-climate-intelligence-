"""Stage 10B. Provisional fixed external cores and paired support, never SUHI."""
import argparse
from dataclasses import asdict
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy.ndimage import distance_transform_edt

from pipeline.expanded_evidence import batches, cache_dir, expansion, read_json, save_npz
from pipeline.expanded_native import native_dir
from pipeline.experiment import provenance, save_json
from pipeline.reference_evidence import OPTICAL_YEARS
from pipeline.reference_redesign import (
    MIN_NATIVE_YEARS, MIN_RURAL_CELLS, MIN_RURAL_FRACTION, group_ids, urban_dates, write_geo,
)
from pipeline.reference_validation import (
    CORE_FRACTION, CORE_PIXELS, MARGINS, environmental_metrics, historical_screen, sha,
)
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.thermal_passages import _cache_path, load_period
from pipeline.urban_benchmark_audit import MIN_REPORT_CELLS, MIN_REPORT_COVERAGE, MIN_REPORT_DATES
from pipeline.validation_grid import (
    SCENARIOS, SECTORS, TIERS, YEARS, _map_on_grid, validation_grid,
)


def arrays(path, size):
    with np.load(path, allow_pickle=False) as stored:
        fields = dict(stored)
    if not fields or any(v.shape != (size,) for v in fields.values()):
        raise ValueError(f"Non-aligned or empty archive {path.name}")
    return fields


def evidence(root, context):
    folder = cache_dir(root, context)
    native = native_dir(root, context)
    data, thermal, sources, files = {}, {}, {}, []
    size = int(context.active.sum())
    extras = [(s, (y,)) for y in YEARS if y != 2025 for s in ("warm", "cool")]
    for name, years in [("static", (0,)), *batches(), *extras]:
        label = f"{name}_{years[0]}"
        path = folder / (label + ".npz")
        files.extend([path, path.with_suffix(".json")])
        fields = arrays(path, size)
        info = read_json(files[-1])
        if name in ("dw", "ls", "s2") and set(info) != {str(y) for y in years}:
            raise ValueError(f"Incomplete optical inventory for {label}")
        sources[label] = info
        if name in ("warm", "cool"):
            thermal[years[0], name] = (info, np.stack([fields[f"t{i}"] for i in range(len(info))]))
        else:
            data.update(fields)
    count = np.zeros(size, dtype=np.uint8)
    for year in YEARS:
        path = native / f"{year}.npz"
        files.extend([path, path.with_suffix(".json")])
        sources[f"native_{year}"] = read_json(files[-1])
        count += arrays(path, size)["available"]
    return data, count, thermal, sources, files


def inputs(root, context, strata):
    results = root / "results"
    prev = validation_grid(root)
    audit = results / "stage10a"
    stage = results / "stage09"
    exp = stage / "expansion"
    files = [results / "rural_evidence_manifest.json", stage / "redesign_manifest.json",
             audit / "urban_benchmark_manifest.json", audit / "urban_benchmark_masks.npz",
             audit / "urban_benchmark_inventory.csv", exp / "expanded_manifest.json",
             exp / "expanded_candidate_grid.npz", exp / "expanded_candidate_inventory.csv",
             results / "qa_aligned_2025.npz", results / "rural_aligned_2025.npz"]
    meta = read_json(files[0])
    redesign, urban = read_json(files[1]), read_json(files[2])
    archive = results / meta["evidence_archive"]
    files.append(archive)
    if (redesign["grid"] != asdict(prev.grid) or urban["grid"] != asdict(prev.grid)
            or urban["stage09_mask_sha256"] != redesign["mask_sha256"]
            or sha(archive) != redesign["evidence_sha256"]):
        raise ValueError("Inconsistent stage 06, 09 or 10A provenance")
    expected = pd.read_csv(files[7]).set_index("reference_id").cells.to_dict()
    if expected != {k: int(v.sum()) for k, v in strata.items()}:
        raise ValueError("Strata differ from expanded inventory")
    size = int(prev.active.sum())
    old = arrays(archive, size)
    targets = arrays(files[3], size)
    inv = pd.read_csv(files[4])
    for sector, domain in prev.domains().items():
        expected = inv[inv.domain == sector].set_index("variant").target_cells.to_dict()
        if expected != {k: int((v & prev.vector(domain)).sum()) for k, v in targets.items()}:
            raise ValueError(f"Urban inventory mismatch in {sector}")
    if context.vector(_map_on_grid(prev.grid, context.grid, prev.district)).any():
        raise ValueError("Expansion overlaps the administrative territory")
    return prev, old, targets, files, meta


def distances(context, previous):
    result = {}
    for sector, domain in previous.sectors().items():
        raster = _map_on_grid(previous.grid, context.grid, domain)
        if raster.sum() != domain.sum() or not raster.any():
            raise ValueError("Sector truncated on expanded grid")
        result[sector] = context.vector(distance_transform_edt(~raster, sampling=.1))
    return result


def optical_screen(data):
    """Retain stage 06 rules and veto non-physical supported annual composites."""
    bad = np.zeros_like(data["wc21"], dtype=bool)
    for prefix, years, count_key, minimum in (
        ("", OPTICAL_YEARS, "ln", 2), ("s2_", (2025, 2026), "s2_n", 3)
    ):
        for year in years:
            supported = data[f"{count_key}{year}"] >= minimum
            for index in ("ndvi", "ndmi"):
                values = data[f"{prefix}{index}{year}"]
                bad |= supported & (~np.isfinite(values) | (np.abs(values) > 1))
    history = historical_screen(data)
    history["invalid_composite"] = bad
    history["stable"] &= ~bad
    return history


def profiles(previous, old):
    history = historical_screen(old)
    fields = {**old, "ndmi_s2": history["ndmi_s2"]}
    result = {}
    for sector, domain in previous.sectors().items():
        sample = previous.vector(domain) & history["cover"] & history["s2_ok"]
        result[sector] = {k: fields[k][sample] for k in (*MARGINS, "wc21")}
    return result


def compare(profile, fields, idx, enough):
    values = {k: np.concatenate((profile[k], fields[k][idx])) for k in profile}
    benchmark = np.arange(len(values["wc21"])) < len(profile["wc21"])
    return environmental_metrics(values, values["wc21"], benchmark, ~benchmark, True, enough)


def group_indices(groups):
    order = np.argsort(groups, kind="stable")
    return np.split(order, np.flatnonzero(np.diff(groups[order])) + 1)


def meets_core(retained, initial):
    return retained >= CORE_PIXELS and retained >= CORE_FRACTION * initial


def classify(groups, distance, profiles_by_sector, data, history, native_count, minimum):
    fields = {**data, "ndmi_s2": history["ndmi_s2"]}
    stable = history["stable"]
    eligible = stable & (native_count >= minimum)
    membership = {s: np.zeros_like(stable) for s in SECTORS}
    records = []
    for idx in group_indices(groups):
        medians = {s: float(np.median(d[idx])) for s, d in distance.items()}
        nearest = min(medians, key=medians.get)
        tie = sum(np.isclose(d, medians[nearest], rtol=0, atol=1e-10) for d in medians.values()) > 1
        core = idx[eligible[idx]]
        enough = meets_core(len(core), len(idx))
        profile = profiles_by_sector[nearest]
        ok, score, reasons, tv, bounds, metrics = compare(profile, fields, core, enough)
        if tie:
            reasons.append("equidistant_sectors")
        if ok and not tie:
            membership[nearest][core] = True
        entry = {
            "block_id": int(groups[idx[0]]), "nearest_sector": nearest,
            "sector_distance_km": medians[nearest], "initial_cells": len(idx),
            "optically_stable": int(stable[idx].sum()), "fixed_cells": len(core),
            "invalid_composite_cells": int(history["invalid_composite"][idx].sum()),
            "dw_built_cells": int(history["dw_built"][idx].sum()),
            "insufficient_landsat": int((~history["optical_ok"][idx]).sum()),
            "insufficient_dw": int((~history["dw_ok"][idx]).sum()),
            "insufficient_s2": int((~history["s2_ok"][idx]).sum()),
            "min_native_years": minimum, "benchmark_cells": len(profile["wc21"]),
            "score": score, "landcover_tv": tv,
            "decision": "excluded" if reasons else "provisional_match",
            "reasons": "|".join(reasons) or "passed_screen_pending_review",
            **{f"distance_{s}_km": d for s, d in medians.items()},
            **{f"median_{k}": v for k, v in metrics.items()},
            **{f"bound_{k}_{side}": v[i] for k, v in bounds.items()
               for i, side in enumerate(("low", "high"))},
        }
        if len(core):
            entry["median_built_km"] = float(np.median(fields["built_km"][core]))
            for label in (10, 20, 30, 40):
                entry[f"wc21_{label}_pct"] = 100 * np.mean(fields["wc21"][core] == label)
        records.append(entry)
    return pd.DataFrame(records), membership


def align_passes(urban_passes, rural_passes, tiers):
    """Only pair identical acquisitions, retaining extra WRS rows in the rural mosaic."""
    lookup = {p["pass_id"]: i for i, p in enumerate(rural_passes)}
    if len(lookup) != len(rural_passes) or len(tiers) != len(rural_passes):
        raise ValueError("Invalid rural passage inventory")
    indices = []
    for urban in urban_passes:
        i = lookup.get(urban["pass_id"])
        if i is None or urban["date"] != rural_passes[i]["date"] or not set(
            urban["scenes"]
        ).issubset(rural_passes[i]["scenes"]):
            raise ValueError(f"Unmatched acquisition {urban['pass_id']}")
        indices.append(i)
    if len(set(indices)) != len(indices):
        raise ValueError("Duplicate urban passage")
    return tiers[indices]


def paired_support(urban, dates, rural_ok, blocks):
    """Count simultaneous UTC dates, never pair separate paths just by calendar date."""
    pairs = rural_ok & urban_dates(urban, np.ones(urban.shape[1], bool))
    selected = np.unique(dates[pairs])
    counts = np.zeros(urban.shape[1], dtype=int)
    for date in selected:
        counts += urban[pairs & (dates == date)].any(axis=0)
    supported = int((counts >= MIN_REPORT_DATES).sum())
    total = urban.shape[1]
    coverage = supported / total if total else None
    return {
        "target_cells": total, "supported_cells": supported,
        "coverage_pct": 100 * coverage if total else None,
        "paired_passages": int(pairs.sum()), "paired_dates": len(selected),
        "dates_utc": "|".join(selected),
        "reporting_gate": bool(supported >= MIN_REPORT_CELLS and coverage >= MIN_REPORT_COVERAGE
                               and len(selected) >= MIN_REPORT_DATES and blocks >= 2),
    }


def paired_table(root, previous, targets, thermal, sets, groups, files):
    rows = []
    sectors = {k: previous.vector(v) for k, v in previous.sectors().items()}
    for (year, season), (passes, tiers) in sorted(thermal.items()):
        cache = _cache_path(root, previous, year, season)
        if not cache.is_file():
            raise FileNotFoundError(f"Rebuild stage 07 passage cache for {year} {season}")
        files.append(cache)
        period = load_period(root, previous, year, season)
        rural = align_passes(period.passes, passes, tiers)
        dates = np.array([p["date"] for p in period.passes])
        for sector, mask in sets.items():
            blocks = len(np.unique(groups[mask]))
            n = int(mask.sum())
            minimum = max(MIN_RURAL_CELLS, int(np.ceil(n * MIN_RURAL_FRACTION)))
            for scenario, tier in TIERS.items():
                rural_ok = (rural[:, mask] >= tier).sum(axis=1) >= minimum
                for variant, target in targets.items():
                    urban = period.tier[:, target & sectors[sector]] >= tier
                    rows.append({
                        "sector": sector, "year": year, "season": season,
                        "scenario": scenario, "variant": variant, "rural_cells": n,
                        "rural_blocks": blocks, "rural_passages": int(rural_ok.sum()),
                        **paired_support(urban, dates, rural_ok, blocks),
                    })
    return pd.DataFrame(rows)


def validate_counts(table, sets, stable, support):
    if np.stack(list(sets.values())).sum(axis=0).max() > 1:
        raise ValueError("Duplicated sector assignment")
    matched = np.logical_or.reduce(list(sets.values()))
    if (matched & ~stable).any() or matched.sum() != table.loc[
            table.decision == "provisional_match", "fixed_cells"].sum():
        raise ValueError("Inconsistent provisional membership")
    keys = ["year", "season", "sector", "variant"]
    if len(support) != len(YEARS) * 2 * len(SECTORS) * 10 * len(SCENARIOS):
        raise ValueError("Incomplete support table")
    for metric in ("supported_cells", "paired_dates", "rural_passages"):
        wide = support.pivot(index=keys, columns="scenario", values=metric)
        if not ((wide.PRIMARY <= wide.A) & (wide.A <= wide.B)).all():
            raise ValueError(f"Non-nested scenarios for {metric}")


def overlap_audit(context, previous, old, data, thermal, root):
    """Cross-check independent requests on the same centres, without using any LST."""
    positions = previous.raster(np.arange(1, int(previous.active.sum()) + 1))
    mapping = context.vector(_map_on_grid(previous.grid, context.grid, positions))
    use = mapping > 0
    if not use.any():
        raise ValueError("No common centres for the cross-grid audit")
    old_idx = mapping[use] - 1
    rows = []
    for key, values in data.items():
        a, b = values[use], old[key][old_idx]
        consistent = np.isclose(a, b, atol=1e-6, rtol=1e-5, equal_nan=True)
        rows.append({"field": key, "comparisons": len(a),
                     "differences": int((~consistent).sum())})
    for (year, season), (passes, tiers) in sorted(thermal.items()):
        if not _cache_path(root, previous, year, season).exists():
            raise FileNotFoundError(f"Missing stage 07 period {year} {season}")
        period = load_period(root, previous, year, season)
        a = align_passes(period.passes, passes, tiers[:, use])
        b = period.tier[:, old_idx]
        rows.append({"field": f"qa_{year}_{season}", "comparisons": a.size,
                     "differences": int((a != b).sum())})
    return pd.DataFrame(rows)


def within_30km(strata, groups, sets):
    """Drop entire matched cores touching the outer band. No partial re-selection."""
    outer = np.logical_or.reduce([m for k, m in strata.items() if k.endswith("_4")])
    inner = np.logical_or.reduce([m for k, m in strata.items() if not k.endswith("_4")])
    if (outer & inner).any() or not (outer | inner).all():
        raise ValueError("Inconsistent distances across stage 09 strata")
    return {key: mask & ~np.isin(groups, np.unique(groups[mask & outer]))
            for key, mask in sets.items()}


def check_pilot(previous, root, strata, targets, thermal):
    """Verify the original selection is supported by the independently fetched QA tiers."""
    period = load_period(root, previous, 2025, "cool")
    passes, tiers = thermal[2025, "cool"]
    aligned = align_passes(period.passes, passes, tiers)
    for sector, domain in previous.sectors().items():
        target = previous.vector(domain) & targets["LEGACY"]
        for scenario, tier in TIERS.items():
            selected = urban_dates(period.valid(scenario), target)
            supported = (aligned[selected] >= tier).sum(axis=0) >= 3
            original = np.logical_or.reduce([strata[f"EXP_{sector}_{scenario}_{b}"]
                                             for b in range(1, 5)])
            if (original & ~supported).any():
                raise ValueError(f"Pilot QA mismatch for {sector} {scenario}")


def contiguous_blocks(ids):
    """Connected sets of 1 km squares, including shared corners."""
    pending = set(map(int, ids))
    while pending:
        seed = min(pending)
        pending.remove(seed)
        cluster, stack = {seed}, [seed]
        while stack:
            block = stack.pop()
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    key = block + dx + 10000 * dy
                    if key in pending:
                        pending.remove(key)
                        stack.append(key)
                        cluster.add(key)
        yield sorted(cluster)


def cluster_audit(root, previous, targets, thermal, sets, groups, near):
    records = []
    passes, tiers = thermal[2025, "cool"]
    period = load_period(root, previous, 2025, "cool")
    valid = align_passes(period.passes, passes, tiers) >= TIERS["PRIMARY"]
    for sector, domain in previous.sectors().items():
        mask = sets[sector]
        urban = targets["DW2025_10"] & previous.vector(domain)
        active = urban_dates(period.valid("PRIMARY"), urban)
        total = valid[:, mask].sum(axis=1)
        admitted = active & (total >= max(MIN_RURAL_CELLS, np.ceil(mask.sum()*MIN_RURAL_FRACTION)))
        for cluster in contiguous_blocks(groups[mask]):
            selected = mask & np.isin(groups, cluster)
            n = int(selected.sum())
            remaining = int(mask.sum()) - n
            count = valid[:, selected].sum(axis=1)
            minimum = max(MIN_RURAL_CELLS, int(np.ceil(remaining * MIN_RURAL_FRACTION)))
            for i, p in enumerate(period.passes):
                records.append({
                    "sector": sector, "block_ids": "|".join(map(str, cluster)),
                    "cluster_cells": n, "under_30km_cells": int(near[sector][selected].sum()),
                    "pass_id": p["pass_id"], "date": p["date"],
                    "paired_full": bool(admitted[i]), "valid_cluster": int(count[i]),
                    "valid_total": int(total[i]),
                    "share_pct": 100 * count[i] / total[i] if total[i] else None,
                    "paired_without_cluster": bool(active[i] and total[i]-count[i] >= minimum),
                })
    return pd.DataFrame(records)


def analyse(root, out):
    context, strata = expansion(root)
    previous, old, targets, files, meta = inputs(root, context, strata)
    data, count, thermal, sources, caches = evidence(root, context)
    if sources["static_0"]["sha256"] != meta["coast"]["sha256"]:
        raise ValueError("Different coastline versions")
    overlap = overlap_audit(context, previous, old, data, thermal, root)
    overlap.to_csv(out / "cross_grid_audit.csv", index=False)
    check_pilot(previous, root, strata, targets, thermal)
    history = optical_screen(data)
    groups = group_ids(context)
    dist, profiles_by_sector = distances(context, previous), profiles(previous, old)
    sensitivity = []
    last = None
    for minimum in range(MIN_NATIVE_YEARS, len(YEARS) + 1):
        current = count >= minimum
        if last is None or not np.array_equal(last, current):
            table, sets = classify(groups, dist, profiles_by_sector, data, history, count, minimum)
        last = current
        if minimum == MIN_NATIVE_YEARS:
            inventory, fixed = table, sets
        for sector, mask in sets.items():
            sensitivity.append({"min_native_years": minimum, "sector": sector,
                                "matched_cells": int(mask.sum()),
                                "blocks": len(np.unique(groups[mask]))})
    support = paired_table(root, previous, targets, thermal, fixed, groups, files)
    validate_counts(inventory, fixed, history["stable"], support)
    near = within_30km(strata, groups, fixed)
    clusters = cluster_audit(root, previous, targets, thermal, fixed, groups, near)
    clusters.to_csv(out / "cluster_support_2025.csv", index=False)
    limited = paired_table(root, previous, targets, thermal, near, groups, [])
    limited.to_csv(out / "paired_support_under_30km.csv", index=False)
    inventory["core_under_30km"] = inventory.block_id.isin(
        np.unique(groups[np.logical_or.reduce(list(near.values()))]))
    inventory.to_csv(out / "expanded_block_review.csv", index=False)
    support.to_csv(out / "expanded_paired_support.csv", index=False)
    pd.DataFrame(sensitivity).to_csv(out / "native_year_sensitivity.csv", index=False)
    rows = []
    for label, mask in strata.items():
        _, sector, scenario, band = label.split("_")
        rows.append({"stratum": label, "sector": sector, "scenario": scenario, "band": band,
                     "initial_cells": int(mask.sum()),
                     "stable_cells": int((mask & history["stable"]).sum()),
                     "matched_same_sector": int((mask & fixed[sector]).sum())})
    pd.DataFrame(rows).to_csv(out / "expanded_strata.csv", index=False)
    rasters = {f"EXP_{key}": context.raster(v) for key, v in fixed.items()}
    save_npz(out / "expanded_fixed_cores.npz", rasters)
    write_geo(out / "expanded_review.geojson", context, {f"EXP_{k}": v for k, v in fixed.items()})
    from pipeline.expanded_report import review_map, report
    review_map(out, context, previous, history["stable"], fixed)
    report(out, inventory, support, limited, history, count, fixed, groups, overlap, sources, clusters)
    save_json(out / "expanded_validation_manifest.json", {
        **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
        "cross_grid_differences": int(overlap.differences.sum()),
        "approved": False, "suhi_computed": False, "grid": asdict(context.grid),
        "distinct_cells": len(groups), "unique_blocks": len(inventory),
        "stable_cells": int(history["stable"].sum()),
        "native_years_histogram": np.bincount(count, minlength=len(YEARS)+1).tolist(),
        "matched_cells": {k: int(v.sum()) for k, v in fixed.items()},
        "historical_screen": "stage06 plus veto of supported non-finite or out-of-range indices", "optical_months": [6, 7, 8],
        "thermal_years": YEARS, "qa": SCENARIOS, "min_native_years": MIN_NATIVE_YEARS,
        "core_minimum": [CORE_PIXELS, CORE_FRACTION], "block_m": 1000,
        "margins": MARGINS, "max_landcover_tv": .65,
        "rural_minimum": [MIN_RURAL_CELLS, MIN_RURAL_FRACTION],
        "urban_gate": [MIN_REPORT_CELLS, MIN_REPORT_COVERAGE, MIN_REPORT_DATES, 2],
        "collections": meta["collections"], "source_inventory": sources,
        "inputs_sha256": {p.relative_to(root).as_posix(): sha(p) for p in files + caches},
        "outputs_sha256": {p.name: sha(p) for p in out.iterdir() if p.is_file()},
    })


def run(root, folder="stage10b"):
    root = Path(root).resolve()
    if not folder.isidentifier() or not folder.startswith("stage10b"):
        raise ValueError("Choose a new folder starting with stage10b")
    out = root / "results" / folder
    if out.exists():
        raise FileExistsError(f"Preserving existing results in {out}. Use a new --folder.")
    with tempfile.TemporaryDirectory(dir=out.parent) as temp:
        staging = Path(temp) / folder
        staging.mkdir()
        analyse(root, staging)
        staging.rename(out)
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", default=".")
    parser.add_argument("--folder", default="stage10b")
    args = parser.parse_args()
    print(run(args.root, args.folder))
