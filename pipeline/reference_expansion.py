"""Optional expanded prospecting; preliminary inventory, not a validated reference."""
import argparse
from pathlib import Path
import json
import ee
import numpy as np
import pandas as pd
import geopandas as gpd
from scipy.ndimage import distance_transform_edt
from rasterio.features import shapes
from rasterio.transform import from_origin
from shapely.geometry import shape
from shapely.ops import unary_union
from pipeline.experiment_grid import Grid, read_raster
from pipeline.environment import WORLDCOVER_2021, worldcover
from pipeline.rural_reference import _static_mask
from pipeline.reference_redesign import aster_image, urban_dates, write_geo
from pipeline.thermal_passages import load_period, _pass_image
from pipeline.landsat import seasonal_scenes
from pipeline.validation_grid import initialize, validation_grid, SECTORS, SCENARIOS, TIERS, ValidationGrid
from pipeline.study import MAPUTO_DISTRICTS
from pipeline.experiment import save_json

def run_expansion(root):
    root=Path(root); out=root/"results"/"stage09"/"expansion";out.mkdir(parents=True,exist_ok=True)
    initialize()
    previous=validation_grid(root)
    evidence_meta=json.loads((root/"results"/"rural_evidence_manifest.json").read_text(encoding="utf-8"))
    with np.load(root/"results"/evidence_meta["evidence_archive"],allow_pickle=False) as data:
        urban=previous.vector(previous.land)&(data["wc21"]==50)&(data["dw_built2025"]==1)
    period=load_period(root,previous,2025,"cool")
    # Search around actual mapped built cells inside the municipality, not just its polygon.
    roi=ee.FeatureCollection(MAPUTO_DISTRICTS).geometry()
    projection=ee.Projection(previous.grid.crs)
    region=roi.buffer(50000,10,projection)
    grid=Grid.over(region,previous.grid.crs,previous.grid.scale)
    from pipeline.validation_grid import _map_on_grid
    urban_raster=_map_on_grid(previous.grid,grid,previous.raster(urban))
    municipal=_map_on_grid(previous.grid,grid,previous.district)>0
    if not urban_raster.any():raise ValueError("No municipal built benchmark.")
    distance=distance_transform_edt(~urban_raster,sampling=grid.scale)
    wc=worldcover(WORLDCOVER_2021)
    built=wc.eq(50).reduceResolution(ee.Reducer.max(),maxPixels=4096).reproject(projection.atScale(grid.scale))
    static=ee.Image.cat([_static_mask(grid).unmask(0,False).rename("stable").uint8(),
                        built.unmask(0,False).rename("built").uint8(),
                        aster_image().select("aster_present")])
    values=read_raster(static,grid,tile_size=384)
    if not values["built"].any():raise ValueError("No surrounding built-up cells mapped.")
    far_built=distance_transform_edt(values["built"]==0,sampling=grid.scale)>=300
    bands=np.select([(distance>=2000)&(distance<5000),(distance>=5000)&(distance<15000),
                     (distance>=15000)&(distance<30000),(distance>=30000)&(distance<=50000)],
                    [1,2,3,4],default=0)
    candidates=(~municipal)&(bands>0)&(values["stable"]==1)&far_built
    # Native and paired pilot support are evaluated before any full historical/environmental matching.
    source=seasonal_scenes(region,2025,"cool")
    masks={}; rows=[]
    for sector,domain in previous.sectors().items():
        target=previous.vector(domain)&urban
        for scenario in SCENARIOS:
            selected=[p for p,keep in zip(period.passes,urban_dates(period.valid(scenario),target)) if keep]
            if selected:
                images=[]
                for p in selected:
                    image=_pass_image(source,p,0)
                    native=image.select("f0").bitwiseAnd(14).eq(14)
                    valid=image.select("t0").gte(TIERS[scenario])
                    images.append(ee.Image.cat([native.rename("native"),valid.rename("valid")]).unmask(0,False).uint8())
                count=ee.ImageCollection(images).sum().uint16()
                counts=read_raster(count,grid,tile_size=256)
                eligible=candidates&(counts["native"]>=3)&(counts["valid"]>=3)
            else:
                eligible=np.zeros_like(candidates)
            for code,label in enumerate(("2–5 km","5–15 km","15–30 km","30–50 km"),1):
                mask=eligible&(bands==code)
                key=f"EXP_{sector}_{scenario}_{code}"
                masks[key]=mask
                rows.append({"reference_id":key,"sector":sector,"scenario":scenario,"distance_band":label,
                             "cells":int(mask.sum()),"area_km2":float(mask.sum()*grid.scale**2/1e6),
                             "urban_passages":len(selected),"status":"requires_historical_and_environmental_review"})
    active=np.logical_or.reduce(list(masks.values()))
    context=ValidationGrid(grid,np.zeros_like(bands),np.zeros_like(active),active.astype("int32"))
    write_geo(out/"expanded_external_candidates.geojson",context,{k:context.vector(v) for k,v in masks.items()})
    pd.DataFrame(rows).to_csv(out/"expanded_candidate_inventory.csv",index=False)
    np.savez_compressed(out/"expanded_candidate_grid.npz",**masks)
    from dataclasses import asdict
    save_json(out/"expanded_manifest.json",{"grid":asdict(grid),"year":2025,"season":"cool",
              "distance_origin":"mapped 2025 built-up benchmark within municipality",
              "distance_bands_km":[2,5,15,30,50],"approved":False,
              "limitations":"WorldCover 2020/2021 agreement only, not full historical stability; no final environmental matching; no SUHI."})
    return pd.DataFrame(rows)

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",default=".");a=p.parse_args()
    print(run_expansion(a.root).to_string(index=False))
