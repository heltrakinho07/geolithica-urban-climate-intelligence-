import numpy as np,pandas as pd,rasterio
from pathlib import Path
from pipeline.common import BANDS
def main():
    rows=[]
    for f in sorted(Path("data/raw").glob("climate_*.tif")):
        p=f.stem.split("_")
        if len(p)!=3:continue
        with rasterio.open(f) as ds:
            if ds.count!=len(BANDS):raise ValueError(f"Unexpected bands: {f}")
            row={"year":int(p[1]),"season":p[2],"valid_pixels":int(ds.read(1,masked=True).count())}
            for i,name in enumerate(BANDS,1):
                v=ds.read(i,masked=True).compressed()
                if len(v):row.update({name+"_mean":float(v.mean()),name+"_median":float(np.median(v)),name+"_p05":float(np.percentile(v,5)),name+"_p95":float(np.percentile(v,95))})
            rows.append(row)
    if not rows:raise SystemExit("No seasonal rasters found.")
    Path("results").mkdir(exist_ok=True);pd.DataFrame(rows).to_csv("results/seasonal_summary.csv",index=False)
if __name__=="__main__":main()
