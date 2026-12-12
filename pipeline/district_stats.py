"""Per-district raster summaries with pixel-centre membership and explicit valid coverage."""
from pathlib import Path
import geopandas as gpd
import numpy as np,pandas as pd,rasterio
from rasterio.features import geometry_mask
from pipeline.common import BANDS
def main():
    districts=gpd.read_file("data/validation/maputo.geojson")
    rows=[]
    for f in sorted(Path("data/raw").glob("climate_*.tif")):
        p=f.stem.split("_")
        if len(p)!=3:continue
        with rasterio.open(f) as ds:
            if ds.count!=len(BANDS):raise ValueError(f"Unexpected bands: {f}")
            for _,d in districts.to_crs(ds.crs).iterrows():
                inside=geometry_mask([d.geometry],out_shape=(ds.height,ds.width),transform=ds.transform,invert=True)
                total=int(inside.sum())
                row={"district_id":d.district_id,"district_name":d.district_name,"year":int(p[1]),"season":p[2],"grid_pixels":total}
                for band,name in enumerate(BANDS,1):
                    a=ds.read(band,masked=True)
                    v=a.data[inside & ~np.ma.getmaskarray(a) & np.isfinite(a.data)]
                    row[name+"_valid_pixels"]=len(v)
                    row[name+"_coverage"]=len(v)/total if total else None
                    if len(v):row.update({name+"_mean":float(v.mean()),name+"_median":float(np.median(v)),name+"_p95":float(np.percentile(v,95))})
                rows.append(row)
    if not rows:raise SystemExit("No raster exports available.")
    Path("results").mkdir(exist_ok=True);pd.DataFrame(rows).to_csv("results/district_summary.csv",index=False)
if __name__=="__main__":main()
