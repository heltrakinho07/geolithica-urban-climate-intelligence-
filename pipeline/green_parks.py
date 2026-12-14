"""Screen historical OSM polygons without extrapolating across missing observations."""
import numpy as np
import pandas as pd
from pyproj import Transformer
import shapely as sh
from shapely.geometry import Point, Polygon

RINGS = ((0,100),(100,200),(200,300),(300,500),(500,1000))


def geometry(item,transform):
    if item["type"]=="node":
        return Point(transform(item["lon"],item["lat"]))
    if item["type"]!="way" or item["nodes"][0]!=item["nodes"][-1]:
        raise ValueError("Inspect incomplete way or relation before using this snapshot")
    return Polygon([transform(k["lon"],k["lat"]) for k in item["geometry"]])


def daily_pci(core,ring,t,valid,dates):
    pairs = []
    for k,date in enumerate(dates):
        a,b = core & valid[k],ring & valid[k]
        if a.sum()>=max(3,.5*core.sum()) and b.sum()>=max(5,.5*ring.sum()):
            pairs.append((date,float(np.median(t[k,b]))-float(np.median(t[k,a]))))
    return pd.DataFrame(pairs,columns=["date","pci"]).groupby("date").pci.median()


def inventory(c,d,items,t,valid,dates):
    transform = Transformer.from_crs(4326,c.grid.crs,always_xy=True).transform
    pts = sh.points(d.x.to_numpy(),d.y.to_numpy())
    candidates,footprints = [],[]
    for item in items:
        poly = geometry(item,transform)
        x,y = poly.representative_point().coords[0]
        i,j = int((c.grid.north-y)//100),int((x-c.grid.west)//100)
        if not (0<=i<c.grid.height and 0<=j<c.grid.width and c.district[i,j]>0):
            continue
        tag = item["tags"]
        entry = dict(osm_id=item["type"]+"/"+str(item["id"]),name=tag.get("name",""),
                     category=tag["leisure"],district=c.district[i,j],x=round(x),y=round(y))
        if item["type"]=="node":
            entry["status"] = "point_only"
        elif not poly.is_valid or tag.get("area")=="no":
            entry["status"] = "invalid_or_linear"
        else:
            footprints.append(poly)
            entry["area_ha"] = poly.area/10000
        candidates.append((entry,poly))
    rings,observations = [],[]
    all_parks = sh.intersects(sh.union_all(footprints),pts)
    for info,poly in candidates:
        if "status" in info:
            continue
        inside = sh.contains(poly,pts)
        distance = sh.distance(poly.boundary,pts)
        core = inside & (distance>=75) & d.eligible.to_numpy()
        info.update(land_centres=inside.sum(),core_cells=core.sum(),core_ndvi=d.ndvi20[core].median(),
                    core_built=d.fraction[core].median(),core_trees=d.tree[core].median())
        if any(p is not poly and poly.intersection(p).area>1 for p in footprints):
            info["status"] = "overlap"
        elif core.sum()<3:
            info["status"] = "insufficient_core"
        elif info["core_ndvi"]<.50:
            info["status"] = "low_core_ndvi"
        else:
            info["status"] = "insufficient_dates"
        for lo,hi in RINGS:
            ring = (~all_parks & (distance>=lo) & (distance<hi) & d.eligible.to_numpy())
            key = dict(osm_id=info["osm_id"],inner_m=lo,outer_m=hi)
            values = pd.Series(dtype=float)
            if info["status"] in ("insufficient_dates","screened"):
                values = daily_pci(core,ring,t,valid,dates)
            if len(values)>=3:
                info["status"] = "screened"
                observations.extend({**key,"date":day,"pci":v} for day,v in values.items())
            rings.append({**key,"ring_cells":ring.sum(),"ndvi":d.ndvi20[ring].median(),
                          "built":d.fraction[ring].median(),"days":len(values),
                          "pci":values.median() if len(values)>=3 else np.nan})
    return {"parks":pd.DataFrame([x for x,_ in candidates]),"rings":pd.DataFrame(rings),
            "park_dates":pd.DataFrame(observations,columns=["osm_id","inner_m","outer_m","date","pci"])}
