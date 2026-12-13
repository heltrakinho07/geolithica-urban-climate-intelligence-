"""Freeze selection with no thermal information before evaluating reserved dates."""
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd
from scipy.ndimage import convolve

from pipeline.experiment import save_json, provenance
from pipeline.expanded_evidence import read_json, save_npz
from pipeline.expanded_validation import optical_screen
from pipeline.matching_domain import domain, LIMITS, TARGET
from pipeline.matching_optical import load_optical
from pipeline.matching_sources import grid_at, LCZ, DEM, SAR, cache, tasks
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_PROJECT, MAPUTO_DISTRICTS
from pipeline.validation_grid import SECTORS


def local_core(source, stable, radius=5):
    """One centred moving window, independent of the kilometre block origin."""
    if (stable & ~source).any():
        raise ValueError("Stable cells outside candidate pool")
    y, x = np.ogrid[-radius:radius+1, -radius:radius+1]
    kernel = (x*x+y*y <= radius**2).astype(np.int32)
    def total(a):
        return convolve(a.astype(np.int32), kernel, mode="constant", cval=0)
    n = total(stable)
    return stable & (n >= 25) & (2*n >= total(source))


def freeze(root):
    root = Path(root).resolve()
    dest = root/"results/stage11b_design"
    if dest.exists():
        raise FileExistsError(dest)
    grid = grid_at(root)
    _, _, _, _, optical_pool = domain(root, for_optical=True)
    active = np.logical_or.reduce(list(optical_pool.values()))
    data, ids = load_optical(root, active)
    fields, catalog, steps, targets, candidates = domain(root)
    # Active cells have passed fine-scale WorldCover stability, JRC and terrain.
    data.update({k: fields[k][active] for k in ("wc20", "wc")})
    data["wc21"] = data.pop("wc")
    data["historical_water"] = (fields["vegetated"][active] != 1).astype(int)
    data["elevation_ok"] = (fields["srtm"][active] > -9000).astype(int)
    screen = optical_screen(data)
    stable = np.zeros_like(active)
    stable[active] = screen["stable"]
    masks, summary, zones = {}, [], []
    for s in SECTORS:
        if (candidates[s] & ~optical_pool[s]).any():
            raise ValueError("Radar enlarged candidate universe")
        eligible = stable & candidates[s]
        fixed = local_core(candidates[s], eligible)
        if (fixed & targets[s]).any():
            raise ValueError("Urban and rural cells overlap")
        for name, mask in [("urban", targets[s]), ("stable", eligible), ("fixed", fixed)]:
            masks[f"{s}_{name}"] = mask
            codes, counts = np.unique(fields["lcz"][mask], return_counts=True)
            zones.extend({"sector": s, "domain": name, "lcz": int(code), "cells": int(n)}
                         for code,n in zip(codes, counts))
        observed = fields["observed"] & optical_pool[s]
        summary.append({"sector": s, "target_cells": int(targets[s].sum()),
                        "environmental": int(optical_pool[s].sum()),
                        "no_sar": int((optical_pool[s] & ~observed).sum()),
                        "sar_flag": int((observed & fields["alert"]).sum()),
                        "radar_screened": int(candidates[s].sum()),
                        "stable": int(eligible.sum()), "fixed": int(fixed.sum()),
                        "fixed_area_km2": round(fixed.sum()/100, 2),
                        "median_warm_minus_cool_vv_db":
                            float(np.median(fields["vv_delta"][fixed])) if fixed.any() else None})
    with TemporaryDirectory(dir=dest.parent) as tmp:
        out = Path(tmp)/"design"
        out.mkdir()
        save_npz(out/"fixed_masks.npz", masks)
        pd.DataFrame(summary).to_csv(out/"selection.csv", index=False)
        pd.DataFrame(zones).to_csv(out/"lcz_inventory.csv", index=False)
        sources = [root/"results/stage09/expansion/expanded_manifest.json",
                   root/"results/stage10a/urban_benchmark_masks.npz",
                   root/"results/qa_aligned_2025.npz", root/"results/rural_aligned_2025.npz",
                   root/"results/rural_manifest_2025.json", root/"results/qa_manifest_2025.json",
                   root/"docs/matching-protocol.md"]
        from pipeline.matching_optical import optical_folder
        sources.append(optical_folder(root, active)/"locations.npz")
        for name, _, _, w in tasks(grid):
            sources.append(cache(root)/f"{name}_{w.west}_{w.north}.npz")
        save_json(out/"design.json", {
            **provenance(root, {"project": MAPUTO_PROJECT, "aoi_asset": MAPUTO_DISTRICTS}),
            "approved": False, "holdout_thermal_year": 2024, "target": TARGET,
            "grid": asdict(grid), "limits": LIMITS, "catalog": catalog,
            "products": {"LCZ": LCZ, "DEM": DEM, "SAR": SAR},
            "optical": ids, "counts": {k: int(v.sum()) for k, v in steps.items()},
            "inputs": {p.relative_to(root).as_posix(): sha(p) for p in sources},
            "outputs": {p.name: sha(p) for p in out.iterdir()},
        })
        out.rename(dest)
    return pd.DataFrame(summary)


def checked_masks(root):
    folder = root/"results/stage11b_design"
    meta = read_json(folder/"design.json")
    if meta["approved"] is not False or meta["holdout_thermal_year"] != 2024:
        raise ValueError("Unexpected design")
    for name, digest in meta["outputs"].items():
        if sha(folder/name) != digest:
            raise ValueError(f"Changed selection: {name}")
    for paths in (meta["inputs"], meta["source_sha256"]):
        for name, digest in paths.items():
            if sha(root/name) != digest:
                raise ValueError(f"Changed dependency: {name}")
    with np.load(folder/"fixed_masks.npz", allow_pickle=False) as f:
        return dict(f)


if __name__ == "__main__":
    print(freeze(Path.cwd()).to_string(index=False))
