"""Maputo study boundaries and Earth Engine project configuration."""

import json
from pathlib import Path

import ee


MAPUTO_PROJECT = "geoprocessamento-426809"
MAPUTO_DISTRICTS = f"projects/{MAPUTO_PROJECT}/assets/maputo_districts"


def load_config(path="config/study.json"):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def geometry(path):
    source = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    if source["type"] == "FeatureCollection":
        return ee.FeatureCollection([ee.Feature(f) for f in source["features"]]).geometry()
    return ee.Geometry(source["geometry"] if source["type"] == "Feature" else source)


def study_geometry(config):
    """Use the configured table asset, or a local GeoJSON for existing configs."""
    if config.get("aoi_asset"):
        return ee.FeatureCollection(config["aoi_asset"]).geometry()
    return geometry(config["aoi"])
