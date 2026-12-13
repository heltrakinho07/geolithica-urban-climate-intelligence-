"""QA tiers only, on the frozen masks and held-out 2024 passages."""
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

from pipeline.expanded_evidence import build_image, read_json, windows, save_npz
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.matching_freeze import checked_masks
from pipeline.matching_sources import grid_at, cache
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize, ValidationGrid


def holdout_path(root, season):
    design_hash = sha(root/"results/stage11b_design/design.json")
    return cache(root)/f"qa_2024_{season}_{design_hash[:16]}.npz"


def read_holdout(root, season, active):
    path = holdout_path(root, season)
    info = read_json(path.with_suffix(".json"))
    if sha(path) != info["sha256"] or info["design"] != sha(root/"results/stage11b_design/design.json"):
        raise ValueError("Holdout and design mismatch")
    with np.load(path, allow_pickle=False) as archive:
        if not np.array_equal(archive["active"], active):
            raise ValueError("Holdout locations changed")
        tiers = archive["tier"]
    passes = info["passes"]
    if (tiers.shape != (len(passes), active.sum()) or (tiers > 3).any()
            or len(set(p["pass_id"] for p in passes)) != len(passes)
            or any(not p["date"].startswith("2024-") for p in passes)):
        raise ValueError("Invalid holdout passage data")
    return info, tiers


def acquire(root, season):
    masks = checked_masks(root)
    active = np.logical_or.reduce(list(masks.values()))
    path = holdout_path(root, season)
    if not path.with_suffix(".json").exists():
        grid = grid_at(root)
        initialize()
        blank = np.zeros_like(active)
        context = ValidationGrid(grid, blank, blank, active)
        image, passes = build_image(context, season, (2024,))
        if not passes:
            raise ValueError("Missing scenes")
        tiers = np.empty((len(passes), int(active.sum())), np.uint8)
        for window, idx, rr, cc in windows(active, 500):
            pixels = read_raster(image, grid.window(*window))[rr, cc]
            for i in range(len(passes)):
                tiers[i,idx] = pixels[f"t{i}"]
            print(season, window, flush=True)
        save_npz(path, {"active": active, "tier": tiers})
        save_json(path.with_suffix(".json"), {
            "design": sha(root/"results/stage11b_design/design.json"),
            "passes": passes, "sha256": sha(path)})
    return len(read_holdout(root, season, active)[0]["passes"])


if __name__ == "__main__":
    with ProcessPoolExecutor(2) as pool:
        tasks = [pool.submit(acquire, Path.cwd(), season) for season in ("warm", "cool")]
        print([t.result() for t in tasks])
