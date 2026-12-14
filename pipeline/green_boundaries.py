"""Compare the live EE asset with 07 and GeoMoz on the same pixel centres."""
from pathlib import Path

import ee
import numpy as np
import pandas as pd

from pipeline.environment import domain_image
from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.expanded_evidence import read_json
from pipeline.green_sources import workspace
from pipeline.reference_validation import sha
from pipeline.study import MAPUTO_DISTRICTS
from pipeline.validation_grid import initialize, validation_grid


def compare(c, geo, names):
    assets = c.district[c.land]
    source = geo[c.land]
    cross = pd.DataFrame({"asset":assets,"geomoz":source})
    flow = cross.value_counts().rename("n").reset_index()
    info = []
    for k, name in names.items():
        a,b = c.district==int(k),geo==int(k)
        info.append(dict(code=int(k),name=name,asset_cells=a.sum(),geomoz_cells=b.sum(),
                         iou=(a&b).sum()/(a|b).sum(),land=(a&c.land).sum(),
                         agreed=(a&b&c.land).sum(),excluded=(a&~b&c.land).sum()))
    return pd.DataFrame(info),flow


def verify(root):
    p = workspace(root)/"asset_aligned.json"
    if p.exists():
        return read_json(p)
    initialize()
    c = validation_grid(root)
    districts = ee.FeatureCollection(MAPUTO_DISTRICTS)
    img = domain_image(districts,districts.geometry())
    a = read_raster(img,c.grid)
    out = {"asset":MAPUTO_DISTRICTS,"district_disagreements":int((a["district"]!=c.district).sum()),
           "land_district_disagreements":int(((a["district"]!=c.district)&c.land).sum()),
           "land_mask_changes":int(((a["land"].astype(bool)&(c.district>0))!=c.land).sum()),
           "added":int(((a["land"]>0)&(c.district>0)&~c.land).sum()),
           "lost":int(((a["land"]==0)&c.land).sum()),
           "legacy_hash":sha(root/"results/qa_aligned_2025.npz")}
    save_json(p,out)
    return out


if __name__=="__main__":
    print(verify(Path.cwd()))
