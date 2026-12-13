"""Stage 11B environmental eligibility. This module cannot access thermal QA."""
from pathlib import Path

import numpy as np
from scipy.ndimage import distance_transform_edt, label
from scipy.spatial import cKDTree

from pipeline.matching_sources import grid_at, load_maps, ORBITS, tasks, tile_job
from pipeline.validation_grid import _map_on_grid, validation_grid, SECTORS

LIMITS = {"broad": 2., "channel": 2., "srtm": 10., "copernicus": 10.,
          "slope": 4., "river": 4., "ocean_side": .5}
TARGET = "DW2025_10"


def hydro(wc, grid):
    """Approximate bay mouth between Macaneta and NE Inhaca, UTM 36S metres."""
    x = (grid.west + (np.arange(grid.width)+.5)*grid.scale)[None, :]
    y = (grid.north - (np.arange(grid.height)+.5)*grid.scale)[:, None]
    components, _ = label(wc == 80, np.ones((3, 3)))
    seed = components[(grid.north-7130000)//100, (506000-grid.west)//100]
    if not seed:
        raise ValueError("Open ocean seed is not mapped as water")
    connected = components == seed
    # Opening removes narrow arms. The remaining branches include estuarine channels.
    deep = distance_transform_edt(connected) >= 10
    broad = connected & (distance_transform_edt(~deep) < 10)
    # Split open water with a polyline through the two peninsulas.
    divider = np.interp(y, [7090000, 7115000, 7127500, 7138500, 7160000],
                          [492000, 494000, 499000, 475000, 471000])
    sea = broad & (x >= divider)
    bay = broad & ~sea
    narrow = connected & ~broad
    def distance(mask):
        return (distance_transform_edt(~mask)*grid.scale/1000).astype("float32")
    ocean, gulf = distance(sea), distance(bay)
    return {"ocean": ocean, "bay": gulf, "channel": distance(narrow),
            "broad": np.minimum(ocean, gulf), "ocean_side": (ocean < gulf).astype(float)}


def radar_screen(fields):
    """Compare within orbit only. Require repeat low signal in one season to flag."""
    valid, alerts, contrasts = [], [], []
    for orbit in ORBITS:
        prefix = f"sar_{orbit}_"
        a, b = (fields[prefix+s+"_n"] for s in ("warm", "cool"))
        observed = (a >= 3) & (b >= 3)
        valid.append(observed)
        alarm = np.zeros_like(observed)
        for s, n in (("warm", a), ("cool", b)):
            low = fields[prefix+s+"_dark"]
            if (low > n).any():
                raise ValueError("Radar dates counted twice")
            alarm |= (low >= 2) & (low >= .3*n)
        alerts.append(observed & alarm)
        contrasts.append(np.ma.array(fields[prefix+"warm_vv"] - fields[prefix+"cool_vv"],
                                     mask=~observed))
    return {"observed": np.any(valid, axis=0), "alert": np.any(alerts, axis=0),
            "vv_delta": np.ma.median(np.ma.stack(contrasts), axis=0).filled(np.nan)}


def matrix(fields, mask, limits=LIMITS):
    return np.column_stack([fields[k][mask].astype(float) / limit for k, limit in limits.items()])


def eligible_neighbours(fields, target, source, limits=LIMITS):
    out = np.zeros_like(source)
    if target.any() and source.any():
        tree = cKDTree(matrix(fields, target, limits))
        out[source] = tree.query(matrix(fields, source, limits), p=np.inf,
                                 distance_upper_bound=1+1e-9)[0] <= 1+1e-10
    return out


def before_radar(root):
    grid = grid_at(root)
    data = {}
    for name, row, col, window in tasks(grid):
        if name.startswith("sar"):
            continue
        with np.load(tile_job(root, name, window), allow_pickle=False) as f:
            for key, v in f.items():
                if key not in data:
                    data[key] = np.empty((grid.height, grid.width), v.dtype)
                data[key][row:row+window.height, col:col+window.width] = v
    return data


def domain(root, for_optical=False):
    root = Path(root)
    grid = grid_at(root)
    prev = validation_grid(root)
    fields, metadata = (before_radar(root), {}) if for_optical else load_maps(root)
    fields.update(hydro(fields["wc"], grid))
    if not for_optical:
        fields.update(radar_screen(fields))
    def expand(raster):
        return _map_on_grid(prev.grid, grid, raster)
    with np.load(root/"results/stage10a/urban_benchmark_masks.npz") as archive:
        built = expand(prev.raster(archive["LEGACY"]))
        urban = expand(prev.raster(archive[TARGET]))
    if not built.any():
        raise ValueError("Missing legacy built target")
    dist = distance_transform_edt(~built, sampling=100)
    belt = (dist >= 2000) & (dist <= 50000) & (expand(prev.district) == 0)
    vegetation = (fields["vegetated"] == 1) & (fields["wc"] == fields["wc20"]) & np.isin(
        fields["wc"], [10, 20, 30, 40])
    terrain = np.logical_and.reduce([fields[k] > -9000 for k in LIMITS])
    far = distance_transform_edt(fields["built"] == 0, sampling=100) >= 300
    natural = (fields["lcz"] >= 11) & (fields["lcz"] <= 14)
    steps = {"belt": belt, "land": belt & vegetation}
    steps["setback"] = steps["land"] & far & terrain
    steps["lcz"] = steps["setback"] & natural
    pool = steps["lcz"]
    if not for_optical:
        pool = steps["radar"] = pool & fields["observed"] & ~fields["alert"]
    sectors = {s: expand(m) for s, m in prev.sectors().items()}
    distance = np.stack([distance_transform_edt(~m) for m in sectors.values()])
    targets, candidates = {}, {}
    for i, s in enumerate(SECTORS):
        targets[s] = urban & sectors[s]
        if (targets[s] & ~terrain).any() or not targets[s].any():
            raise ValueError("Missing terrain on urban target")
        # Keep only the uniquely closest sector and compare individual cells.
        near = np.all(distance[i] < np.delete(distance, i, axis=0), axis=0)
        candidates[s] = eligible_neighbours(fields, targets[s], pool & near)
    return fields, metadata, steps, targets, candidates


if __name__ == "__main__":
    f, meta, steps, t, c = domain(Path.cwd())
    print({k: int(m.sum()) for k, m in steps.items()})
    print({k: (int(t[k].sum()), int(m.sum())) for k, m in c.items()})
