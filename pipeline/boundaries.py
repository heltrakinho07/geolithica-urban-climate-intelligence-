"""Convert selected polygons to validated WGS84 GeoJSON; no silent CRS assumption."""
import argparse
from pathlib import Path
import geopandas as gpd
def convert(source,target):
    g=gpd.read_file(source)
    if g.empty or g.crs is None: raise ValueError("Empty data or missing CRS")
    if not g.geom_type.isin(["Polygon","MultiPolygon"]).all(): raise ValueError("Polygon features required")
    if not g.is_valid.all() or g.is_empty.any(): raise ValueError("Repair invalid/empty geometries before processing")
    g=g.to_crs(4326)
    print("Features:",len(g),"Bounds:",g.total_bounds,"Fields:",list(g.columns))
    Path(target).parent.mkdir(parents=True,exist_ok=True)
    g.to_file(target,driver="GeoJSON")
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("target");a=p.parse_args();convert(a.source,a.target)
