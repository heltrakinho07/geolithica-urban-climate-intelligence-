"""Fixed 100 m analysis grid and reviewed inputs for stages 06–08."""
from dataclasses import asdict, dataclass
import json
from pathlib import Path

import ee
import numpy as np

from pipeline.experiment_grid import Grid
from pipeline.study import MAPUTO_DISTRICTS, MAPUTO_PROJECT

SECTORS = {
    "NORTH": (1101, 1102, 1103, 1104, 1105),
    "SOUTH": (1106,),
    "ISLAND": (1107,),
}
SECTOR_NAMES = {"NORTH": "Maputo continental norte", "SOUTH": "KaTembe", "ISLAND": "KaNyaka"}
REFERENCES = ("REF_GLOBAL", "REF_NORTH", "REF_SOUTH", "REF_ISLAND",
              "REF_NATURAL", "REF_AGRICULTURAL")
YEARS = (2015, 2018, 2021, 2023, 2025, 2026)
SCENARIOS = {"PRIMARY": (3, 1.0, 3), "A": (5, 1.0, 3), "B": (5, 0.5, 3)}
TIERS = {"PRIMARY": 3, "A": 2, "B": 1}


@dataclass(frozen=True)
class ValidationGrid:
    grid: Grid
    district: np.ndarray
    land: np.ndarray
    block: np.ndarray

    @property
    def active(self):
        return (self.district > 0) | (self.block > 0)

    def rectangle(self):
        left, right, bottom, top = self.grid.extent
        return ee.Geometry.Rectangle([left, bottom, right, top], self.grid.crs, False)

    def sectors(self):
        return {name: np.isin(self.district, ids) & self.land for name, ids in SECTORS.items()}

    def domains(self):
        result = {"MAPUTO": self.land, **self.sectors()}
        result.update({f"D{code}": (self.district == code) & self.land for ids in SECTORS.values()
                       for code in ids})
        return result

    def vector(self, raster):
        return raster[self.active]

    def raster(self, vector, fill=0):
        image = np.full(self.land.shape, fill, dtype=vector.dtype)
        image[self.active] = vector
        return image


def _map_on_grid(source, target, values):
    if source.crs != target.crs or source.scale != target.scale:
        raise ValueError("Inputs use incompatible projections.")
    dx, dy = source.west - target.west, target.north - source.north
    if dx % source.scale or dy % source.scale:
        raise ValueError("Input grids do not share the same pixel centres.")
    col, row = dx // source.scale, dy // source.scale
    output = np.zeros((target.height, target.width), dtype=values.dtype)
    x0, y0 = max(0, col), max(0, row)
    x1, y1 = min(target.width, col + source.width), min(target.height, row + source.height)
    if x0 < x1 and y0 < y1:
        output[y0:y1, x0:x1] = values[y0 - row:y1 - row, x0 - col:x1 - col]
    return output


def validation_grid(root):
    results = Path(root) / "results"
    qmeta = json.loads((results / "qa_manifest_2025.json").read_text(encoding="utf-8"))
    rmeta = json.loads((results / "rural_manifest_2025.json").read_text(encoding="utf-8"))
    for metadata in (qmeta, rmeta):
        if metadata["project"] != MAPUTO_PROJECT or metadata["districts_asset"] != MAPUTO_DISTRICTS:
            raise ValueError("Input manifest does not describe the registered Maputo study.")
    grid_q, grid_r = Grid(**qmeta["grid"]), Grid(**rmeta["grid"])
    with np.load(results / "rural_aligned_2025.npz", allow_pickle=False) as rural:
        blocks = rural["blocks"]
        rows, cols = np.nonzero(blocks)
    left, right, bottom, top = grid_q.extent
    native = grid_r.window(int(rows.min()), int(cols.min()), int(np.ptp(rows)) + 1,
                           int(np.ptp(cols)) + 1)
    w, e, s, n = native.extent
    grid = Grid.from_bounds(grid_q.crs, grid_q.scale, min(left, w), min(bottom, s),
                            max(right, e), max(top, n))
    with np.load(results / "qa_aligned_2025.npz", allow_pickle=False) as qa:
        districts = _map_on_grid(grid_q, grid, qa["district"])
        land = _map_on_grid(grid_q, grid, qa["land"]).astype(bool)
    blocks = _map_on_grid(grid_r, grid, blocks)
    ids = np.unique(blocks[blocks > 0])
    if len(ids) != 125 or np.count_nonzero(blocks) != 8452 or np.any((districts > 0) & (blocks > 0)):
        raise ValueError("The preserved rural allocation differs from the 125 blocks in notebook 05.")
    return ValidationGrid(grid, districts, land, blocks)


def grid_identity(context):
    return json.dumps(asdict(context.grid), sort_keys=True)


def initialize():
    ee.Initialize(project=MAPUTO_PROJECT)
