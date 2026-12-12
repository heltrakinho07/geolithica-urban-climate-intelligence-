"""Create transparent georeferenced PNG previews in Web Mercator."""
import json
from pathlib import Path
import numpy as np,rasterio
from rasterio.warp import calculate_default_transform,reproject,Resampling
from rasterio.transform import array_bounds
from pyproj import Transformer
from matplotlib import colormaps,image
LAYERS={"LST":(1,20,45,"RdYlBu_r","°C"),"SUHI":(2,-8,8,"RdBu_r","°C"),"NDVI":(3,-.2,.8,"BrBG","index"),"OBS_COUNT":(7,3,15,"viridis","scenes")}
def main():
    out=Path("web/data");out.mkdir(parents=True,exist_ok=True);catalog=[]
    for f in sorted(Path("data/raw").glob("climate_*.tif")):
        if len(f.stem.split("_"))!=3:continue
        with rasterio.open(f) as ds:
            transform,w,h=calculate_default_transform(ds.crs,"EPSG:3857",ds.width,ds.height,*ds.bounds)
            west,south,east,north=array_bounds(h,w,transform)
            t=Transformer.from_crs(3857,4326,always_xy=True);lo,la=t.transform(west,south);hi,ha=t.transform(east,north)
            for name,(band,vmin,vmax,cmap,unit) in LAYERS.items():
                arr=np.full((h,w),np.nan,dtype="float32")
                reproject(rasterio.band(ds,band),arr,src_transform=ds.transform,src_crs=ds.crs,src_nodata=ds.nodata,dst_transform=transform,dst_crs="EPSG:3857",dst_nodata=np.nan,resampling=Resampling.nearest)
                rgba=colormaps[cmap](np.clip((arr-vmin)/(vmax-vmin),0,1));rgba[:,:,3]=np.isfinite(arr)
                png=f.stem+"_"+name+".png";image.imsave(out/png,rgba)
                catalog.append({"label":f.stem+" | "+name,"url":"/data/"+png,"bounds":[[la,lo],[ha,hi]],"min":vmin,"max":vmax,"unit":unit,"layer":name})
    (out/"catalog.json").write_text(json.dumps(catalog,indent=2))
    print("Published overlays:",len(catalog))
if __name__=="__main__":main()
