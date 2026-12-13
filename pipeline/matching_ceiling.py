"""Post-hoc native-band upper bound. Never used to change the frozen design."""
from pathlib import Path

import ee
import numpy as np
import pandas as pd

from pipeline.expanded_evidence import save_npz, read_json, windows
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.landsat import seasonal_scenes, surface_temperature_scenes
from pipeline.matching_freeze import checked_masks
from pipeline.matching_holdout import read_holdout
from pipeline.matching_sources import cache, grid_at, rectangle
from pipeline.matching_pairs import links, pair_masks
from pipeline.reference_redesign import aster_image
from pipeline.reference_validation import sha
from pipeline.validation_grid import initialize


def presence(image):
    footprint = image.select("QA_PIXEL").bitwiseAnd(1).eq(0)
    emis = image.select("ST_EMIS").mask().gt(0)
    temp = image.select("ST_B10").mask().gt(0)
    return ee.Image.cat([footprint.rename("sp"), footprint.And(emis).rename("emis"),
                         footprint.And(temp).rename("temp"),
                         footprint.And(emis).And(temp).rename("both")]).uint8()


def native(root, active):
    grid = grid_at(root)
    design = sha(root/"results/stage11b_design/design.json")
    path = cache(root)/f"ceiling_{design[:16]}.npz"
    meta = path.with_suffix(".json")
    if not meta.exists():
        initialize()
        images, ids = [], {}
        for season in ("warm", "cool"):
            passes = read_holdout(root, season, active)[0]["passes"]
            expected = sorted(i for p in passes for i in p["scenes"] if "_L2SP_" in i)
            source = surface_temperature_scenes(seasonal_scenes(rectangle(grid), 2024, season))
            ids[season] = source.aggregate_array("LANDSAT_PRODUCT_ID").sort().getInfo()
            if ids[season] != expected:
                raise ValueError("Mismatch in 2024 catalogue")
            images.append(source.map(presence).max().unmask(0, False).rename(
                [season+"_"+k for k in ("sp","emis","temp","both")]))
        images.append(aster_image().select("aster_present"))
        image = ee.Image.cat(images)
        data = {"active": active}
        for window, idx, rr, cc in windows(active, 500):
            px = read_raster(image, grid.window(*window))[rr, cc]
            for k in px.dtype.names:
                if k not in data:
                    data[k] = np.empty(active.sum(), bool)
                data[k][idx] = px[k] == 1
        save_npz(path, data)
        save_json(meta, {"ids": ids, "design": design, "sha256": sha(path)})
    info = read_json(meta)
    if info["sha256"] != sha(path) or info["design"] != design:
        raise ValueError("Native archive mismatch")
    with np.load(path, allow_pickle=False) as data:
        if not np.array_equal(active, data["active"]):
            raise ValueError("Misaligned native layers")
        return dict(data), info


def diagnostic(root, masks, fields, supported, out):
    active = np.logical_or.reduce(list(masks.values()))
    data, info = native(root, active)
    records, audit = [], []
    for season in ("warm", "cool"):
        for key, mask in masks.items():
            sel = mask[active]
            records.append({"season":season, "domain":key, "cells":int(sel.sum()),
                            **{k:int(data[season+"_"+k][sel].sum()) for k in ("sp","emis","temp","both")},
                            "no_aster":int((~data["aster_present"][sel]).sum()),
                            "no_aster_and_no_emis":int((~data["aster_present"][sel] &
                                                       ~data[season+"_emis"][sel]).sum())})
        urban, rural = masks["SOUTH_urban"], masks["SOUTH_fixed"]
        edges = links(fields, urban, rural)
        xy = np.column_stack(np.nonzero(rural))*100
        native_r = data[season+"_temp"][rural[active]]
        one, two = pair_masks(edges, xy, native_r)
        native_u = data[season+"_temp"][urban[active]]
        eligible = np.isin(np.flatnonzero(urban), supported["SOUTH_"+season])
        if (eligible & ~(two & native_u)).any():
            raise ValueError("Observed cells exceed the theoretical ceiling")
        print(season, int(native_r.sum()), int((one & native_u).sum()), int((two & native_u).sum()))
        for name, sel in [("target",np.ones_like(native_u)), ("one_native",one & native_u),
                          ("two_native",two & native_u), ("two_observed",eligible)]:
            row = {"season":season, "domain":name, "cells":int(sel.sum()),
                   "pct":100*sel.mean()}
            for k in ("srtm","copernicus","channel","river","broad"):
                row[k] = np.median(fields[k][urban][sel]) if sel.any() else None
            row["lcz_built"] = int(np.isin(fields["lcz"][urban][sel], np.arange(1,11)).sum())
            audit.append(row)
    pd.DataFrame(records).to_csv(out/"native_availability.csv", index=False)
    pd.DataFrame(audit).to_csv(out/"support_ceiling.csv", index=False)
    return info


if __name__ == "__main__":
    root = Path.cwd()
    masks = checked_masks(root)
    native(root, np.logical_or.reduce(list(masks.values())))
