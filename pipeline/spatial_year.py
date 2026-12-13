"""Isolated 2024 acquisition for the 12D retrospective check."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np

from pipeline.drivers_sources import FEATURES, extract, read
from pipeline.expanded_evidence import read_json
from pipeline.experiment import save_json
from pipeline.reference_validation import sha
from pipeline.thermal_passages import load_period, _cache_path
from pipeline.validation_grid import initialize, validation_grid


def workspace(root):
    return root/"results/stage12d_cache"


def load_year(root, c, population):
    work = workspace(root)
    m = read_json(work/"inventory.json")
    if sha(_cache_path(work, c, 2024, "cool")) != m["thermal"]["sha256"]:
        raise ValueError("Changed thermal evidence")
    p = load_period(work, c, 2024, "cool")
    sr, a = read(work, c, 2024, "sr")
    dw, b = read(work, c, 2024, "dw")
    if a != m["s2"] or b != m["dw"] or m["thermal"]["passes"] != p.passes:
        raise ValueError("2024 inventory mismatch")
    d = population.copy()
    for name in FEATURES:
        d[name] = np.where(sr["sr_support"] >= .90, sr[name].astype(float), np.nan)
        if not d[name].dropna().between(-1,1).all():
            raise ValueError(name)
    np.testing.assert_allclose(d.ndmi, -d.ndbi, atol=1e-6, rtol=0)
    d["fraction"] = np.where(dw["dw_support"] >= .90, dw["built"], np.nan)
    d["complete"] = d[list(FEATURES)+["fraction"]].notna().all(axis=1)
    d["year"] = 2024
    return d, p


def fetch(root):
    c = validation_grid(root)
    work = workspace(root)
    (work/"results").mkdir(exist_ok=True, parents=True)
    if (work/"inventory.json").exists():
        raise FileExistsError("Inventory already exists")
    initialize()
    with ThreadPoolExecutor(2) as pool:
        thermal = pool.submit(load_period, work, c, 2024, "cool")
        for name in ("sr","dw"):
            extract(work, c, 2024, name)
        p = thermal.result()
    save_json(work/"inventory.json", {
        "s2": read(work,c,2024,"sr")[1], "dw": read(work,c,2024,"dw")[1],
        "thermal": {"sha256": sha(_cache_path(work,c,2024,"cool")), "passes": p.passes}})


if __name__ == "__main__":
    fetch(Path.cwd())
