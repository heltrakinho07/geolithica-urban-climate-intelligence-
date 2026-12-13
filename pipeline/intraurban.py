"""Reproducible stage 12A feasibility study, without rural contrasts."""
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

from pipeline.experiment import provenance, save_json
from pipeline.matching_domain import hydro
from pipeline.matching_freeze import checked_masks
from pipeline.matching_sources import load_maps, grid_at
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT
from pipeline.thermal_passages import load_period, _cache_path
from pipeline.urban_contrasts import ARMS, classify, compare, day_support
from pipeline.urban_sources import load
from pipeline.validation_grid import SECTORS, YEARS, SCENARIOS, validation_grid, _map_on_grid

COAST = ["0_1", "1_3", "3_6", "6_plus"]
GROUPS = [["sector"], ["sector", "district"], ["sector", "lcz"], ["sector", "coast"],
          ["sector", "built"], ["sector", "ndvi"], ["sector", "built", "coast"],
          ["sector", "ndvi", "coast"], ["sector", "lcz", "coast"]]


def population(root, c):
    masks = checked_masks(root)
    fields, _ = load_maps(root)
    grid = grid_at(root)
    broad = hydro(fields["wc"], grid)["broad"]

    def local(v):
        return _map_on_grid(grid, c.grid, v)[c.land]

    if not local(np.ones_like(broad, bool)).all() or c.grid.scale != 100:
        raise ValueError("Incomplete land grid")
    r, col = np.nonzero(c.land)
    height = local(fields["srtm"])
    if not (np.isfinite(height) & (height > -9000)).all():
        raise ValueError("Missing elevation")
    lcz = local(fields["lcz"]).astype(int)
    data = pd.DataFrame({"district": c.district[c.land].astype(int),
                         "x": c.grid.west + col*100 + 50, "y": c.grid.north - r*100 - 50,
                         "height": height, "lcz": np.where((lcz >= 1) & (lcz <= 17), lcz, 0),
                         "coast": np.take(COAST, np.digitize(local(broad), [1, 3, 6]))})
    data["sector"] = data.district.map({v: k for k, ids in SECTORS.items() for v in ids})
    if data.sector.isna().any():
        raise ValueError("Unassigned district")
    values, info = {}, {}
    for key in ("buildings", "dw", "s2"):
        part, info[key] = load(root, c, key)
        values.update(part)
    for key, bins, labels in (("built", [.10, .50], ["sparse", "mixed", "dense"]),
                              ("ndvi", [.30, .50], ["low", "middle", "high"])):
        support, value = values[key+"_support"], values[key]
        if np.any((support >= .90) & ((value < (0 if key == "built" else -1)) | (value > 1))):
            raise ValueError("Invalid optical inputs")
        data[key] = classify(value, support, bins, labels)
    for key in ("n75", "n90"):
        data[key] = values[key]
    if not ((data.n75 >= data.n90) & (data.n90 >= 0)).all():
        raise ValueError("Inconsistent detection counts")
    data["original"] = np.logical_or.reduce([local(masks[s+"_urban"]) for s in SECTORS])
    data["daily"] = data.built.isin(["mixed", "dense"])
    return data, info


def external(data):
    out = []
    for (sector, label), group in data.groupby(["sector", "built"]):
        row = {"sector": sector, "built": label, "cells": len(group),
               "original10": group.original.sum(), "daily10": group.daily.sum(),
               "changed10": (group.original != group.daily).sum()}
        for k in ("n75", "n90"):
            row[k+"_total"] = group[k].sum()
            row[k+"_detected"] = (group[k] > 0).sum()
            row[k+"_median"] = group[k].median()
        out.append(row)
    return pd.DataFrame(out)


def distributions(data, flags):
    flag = pd.DataFrame(flags, index=data.index)
    frames = []
    for keys in GROUPS:
        groups = flag.groupby([data[k] for k in keys], sort=True)
        counts = groups.sum()
        targets = groups.size()
        table = counts.stack().rename("supported").reset_index()
        table = table.rename(columns={table.columns[-2]: "period"})
        table = table.join(targets.rename("target"), on=keys)
        table[["year", "season", "qa"]] = table.pop("period").str.split("-", expand=True)
        table["domain"] = "_".join(keys)
        table["pct"] = 100*table.supported/table.target
        frames.append(table)
    result = pd.concat(frames, ignore_index=True)
    for name in ("district", "lcz"):
        result[name] = result[name].astype("Int64")
    return result


def run(root, name="stage12a"):
    if not name.startswith("stage12a") or not name.isidentifier() or name=="stage12a_cache":
        raise ValueError("Use a new 12A directory")
    out = root/"results"/name
    if out.exists():
        raise FileExistsError(out)
    context = validation_grid(root)
    data, optical = population(root, context)
    land = context.vector(context.land)
    flags, archive, summaries, evidence = {}, {}, [], []
    for year in YEARS:
        for season in ("warm", "cool"):
            cache = _cache_path(root, context, year, season)
            if not cache.exists():
                raise FileNotFoundError(f"Restore the stage 07 passage archive for {year} {season}")
            period = load_period(root, context, year, season)
            dates = [p["date"] for p in period.passes]
            ids = [p["pass_id"] for p in period.passes]
            if len(set(ids)) != len(ids) or not all(str(d).startswith(str(year)) for d in dates):
                raise ValueError("Invalid period archive")
            archive[f"{year}-{season}"] = {"sha256": sha(cache), "passes": period.passes}
            temp = period.lst[:, land]
            if not np.array_equal(period.tier[:, land] > 0, np.isfinite(temp)):
                raise ValueError("Unaligned temperature")
            for qa in SCENARIOS:
                valid = period.valid(qa)[:, land]
                support = day_support(valid, dates) >= 3
                flags[f"{year}-{season}-{qa}"] = support
                if year not in (2023, 2025, 2026):
                    continue
                for shift in ([0, 1000] if qa == "PRIMARY" else [0]):
                    for sector in SECTORS:
                        for feature in ARMS:
                            pars = {"year": year, "season": season, "qa": qa,
                                    "shift": shift, "sector": sector, "feature": feature}
                            row, detail = compare(data, valid, temp, period.passes, support,
                                                  shift, sector, feature)
                            summaries.append({**pars, **row})
                            if not detail.empty:
                                evidence.append(detail.assign(**pars))
            print(year, season, flush=True)
    for season in ("warm", "cool"):
        for qa in SCENARIOS:
            flags[f"common-{season}-{qa}"] = np.logical_and.reduce(
                [flags[f"{y}-{season}-{qa}"] for y in YEARS])
    coverage = distributions(data, flags)
    frame = pd.DataFrame(summaries)
    details = pd.concat(evidence, ignore_index=True)
    from pipeline.urban_checks import verify
    checks = verify(root, context, data, frame)
    with TemporaryDirectory(dir=out.parent) as tmp:
        dest = Path(tmp)/"run"
        dest.mkdir()
        checks.to_csv(dest/"robustness.csv", index=False)
        external(data).to_csv(dest/"building_evidence.csv", index=False)
        coverage.to_csv(dest/"coverage.csv", index=False, float_format="%.6f")
        frame.to_csv(dest/"contrasts.csv", index=False)
        details.to_csv(dest/"strata.csv", index=False)
        data.groupby(["sector", "district", "lcz", "coast", "built", "ndvi"]).size().rename(
            "cells").reset_index().to_csv(dest/"composition.csv", index=False)
        files = ["results/qa_manifest_2025.json", "docs/intraurban-protocol.md", "results/stage11b_design/design.json",
                 "results/qa_aligned_2025.npz", "results/rural_aligned_2025.npz"]
        save_json(dest/"manifest.json", {
            **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
            "grid": asdict(context.grid), "land_cells": len(data), "qa": SCENARIOS,
            "optical": optical, "archive": archive, "suhi": False, "model_trained": False,
            "inputs": {f: sha(root/f) for f in files},
            "outputs": {p.name: sha(p) for p in dest.iterdir()}})
        dest.rename(out)
    return frame


if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser()
    parser.add_argument("--folder", default="stage12a")
    print(run(Path.cwd(), parser.parse_args().folder).query(
        "year == 2025 and season == 'cool' and qa == 'PRIMARY'").to_string(index=False))
