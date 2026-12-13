"""Alternative water-distance proxies for the fixed KaTembe review (no LST)."""
from dataclasses import asdict
from pathlib import Path

import ee
import numpy as np
from scipy.ndimage import binary_erosion, label
from scipy.spatial import cKDTree

from pipeline.environment import WORLDCOVER_2020, WORLDCOVER_2021, worldcover
from pipeline.experiment import save_json
from pipeline.experiment_grid import Grid, read_raster
from pipeline.expanded_evidence import read_json, save_npz
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize

# 100 m cell centres are also 20 m sample centres on this grid.
GRID = Grid("EPSG:32736", 20, 420000, 7150000, 4800, 4500)
PRODUCTS = {"wc20": WORLDCOVER_2020, "wc21": WORLDCOVER_2021}


def fetch(root):
    folder = Path(root) / "results/stage11_cache"
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / "water_20m.npz"
    meta = path.with_suffix(".json")
    if not path.exists() and not meta.exists():
        initialize()
        images = {k: worldcover(product) for k, product in PRODUCTS.items()}
        ids = ee.Dictionary({k: img.get("system:index") for k, img in images.items()}).getInfo()
        stack = ee.Image.cat([img.rename(k).uint8() for k, img in images.items()])
        values = read_raster(stack, GRID, tile_size=2400)
        save_npz(path, {k: values[k] for k in images})
        save_json(meta, {"grid": asdict(GRID), "collections": PRODUCTS, "indexes": ids,
                         "sha256": sha(path)})
    source = read_json(meta)
    if (source["grid"] != asdict(GRID) or source["collections"] != PRODUCTS
            or source["sha256"] != sha(path)):
        raise ValueError("Water proxy cache differs from request")
    return path, source


def coastal_component(classes, mangrove=False):
    """Largest 8-connected component touching the east edge, including tidal arms."""
    water = classes == 80
    if mangrove:
        water |= classes == 95
    components, n = label(water, structure=np.ones((3, 3), dtype=bool))
    east = np.unique(components[:, -1])
    east = east[east > 0]
    if not len(east):
        raise ValueError("No marine connection on the eastern edge")
    counts = np.bincount(components.ravel(), minlength=n+1)
    return components == east[counts[east].argmax()]


def centres(context, mask):
    row, col = np.nonzero(context.raster(mask))
    g = context.grid
    return np.column_stack([g.west + (col+.5)*g.scale, g.north - (row+.5)*g.scale])


def distance_km(component, xy, grid=GRID):
    rc = (xy - [grid.west, grid.north]) / [grid.scale, -grid.scale] - .5
    if not np.allclose(rc, np.round(rc), rtol=0, atol=1e-7):
        raise ValueError("Unaligned sample centres")
    col, row = np.rint(rc).astype(int).T
    if (rc < 0).any() or (rc >= [grid.width, grid.height]).any():
        raise ValueError("Proxy grid does not cover sample")
    boundary = component & ~binary_erosion(component)
    tree = cKDTree(np.column_stack(np.nonzero(boundary)))
    distances = tree.query(np.column_stack((row, col)))[0]
    distances[component[row, col]] = 0
    edge = np.minimum.reduce([col+1, grid.width-col, row+1, grid.height-row])
    if np.any(distances >= edge):
        raise ValueError("A closer water cell outside the window cannot be excluded")
    return distances * (grid.scale / 1000)


if __name__ == "__main__":
    print(fetch(Path("."))[1])
