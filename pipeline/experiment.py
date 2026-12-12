"""Provenance and configuration for the authenticated 2025 experiments."""

from datetime import datetime, timezone
from hashlib import sha256
from importlib.metadata import version
import json
from pathlib import Path
import platform

import ee

from pipeline.experiment_grid import Grid
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT, load_config


def study(root):
    config = load_config(root / "config" / "study.example.json")
    if config["project"] != MAPUTO_PROJECT or config["aoi_asset"] != MAPUTO_DISTRICTS:
        raise ValueError("These experiments are defined for the Maputo project and districts asset.")
    ee.Initialize(project=config["project"])
    districts = ee.FeatureCollection(config["aoi_asset"])
    aoi = districts.geometry()
    grid = Grid.over(aoi, config["crs"], config["scale"])
    return config, districts, aoi, grid


def scene_manifest(collection):
    names = [
        "LANDSAT_PRODUCT_ID", "SPACECRAFT_ID", "system:time_start",
        "PROCESSING_LEVEL", "WRS_PATH", "WRS_ROW",
    ]
    values = collection.reduceColumns(ee.Reducer.toList(len(names)), names).get("list")
    rows = [dict(zip(names, row)) for row in values.getInfo()]
    for row in rows:
        row["date_utc"] = datetime.fromtimestamp(
            row["system:time_start"] / 1000, timezone.utc
        ).isoformat()
    return sorted(rows, key=lambda row: (row["system:time_start"], row["LANDSAT_PRODUCT_ID"]))


def provenance(root, config):
    versions = {
        name: version(name)
        for name in ("earthengine-api", "numpy", "pandas", "matplotlib", "geopandas", "shapely")
    }
    sources = sorted((root / "pipeline").glob("*.py"))
    return {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(),
        "versions": versions,
        "project": config["project"],
        "districts_asset": config["aoi_asset"],
        "source_sha256": {
            path.relative_to(root).as_posix(): sha256(path.read_bytes()).hexdigest()
            for path in sources
        },
    }


def save_json(path, content):
    Path(path).write_text(json.dumps(content, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
