"""12E isolated GEE, OSM and GeoMoz acquisition. Never exports source geometries."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from importlib.metadata import version
import json
from pathlib import Path

import ee
import numpy as np
from rasterio.features import rasterize
from rasterio.transform import from_origin
import requests

from pipeline.experiment import save_json
from pipeline.experiment_grid import read_raster
from pipeline.expanded_evidence import save_npz, read_json
from pipeline.matching_optical import daily
from pipeline.reference_validation import sha
from pipeline.urban_sources import DW, S2
from pipeline.validation_grid import initialize, validation_grid
from pipeline.study import MAPUTO_DISTRICTS

QUERY = '[out:json][timeout:90][date:"2025-08-31T23:59:59Z"];nwr["leisure"~"^(park|garden)$"](-26.13,32.43,-25.80,33.05);out geom;'
ENDPOINT = "https://overpass-api.de/api/interpreter"


def workspace(root):
    return root/"results/stage12e_cache"


def optical(c, kind):
    g = c.grid
    def proj(scale):
        return ee.Projection(g.crs, [scale,0,g.west,0,-scale,g.north])
    source = S2 if kind=="evi" else DW
    col = ee.ImageCollection(source).filterBounds(c.rectangle()).filterDate("2025-06-01","2025-09-01")
    ids = col.aggregate_array("system:index").sort().getInfo()
    def select(i):
        if kind=="evi":
            n,r,b = [i.select(k).multiply(.0001) for k in ("B8","B4","B2")]
            scl = i.select("SCL")
            denom = n.add(r.multiply(6)).subtract(b.multiply(7.5)).add(1)
            evi = n.subtract(r).multiply(2.5).divide(denom)
            image = evi.updateMask(scl.eq(4).Or(scl.eq(5)).And(denom.gt(0)).And(evi.abs().lte(1))).rename("evi")
        else:
            label = i.select("label")
            tree = label.eq(1).And(i.select("trees").gte(.6))
            green = tree.Or(label.eq(2).And(i.select("grass").gte(.6))).Or(
                label.eq(5).And(i.select("shrub_and_scrub").gte(.6)))
            image = ee.Image.cat([tree,green]).rename(["tree","green"])
        return image.toFloat().copyProperties(i,["system:time_start"])
    days = daily(col.map(select))
    def fine(v):
        return v.setDefaultProjection(proj(10))
    def mean(v):
        return fine(v.toFloat()).reduceResolution(ee.Reducer.mean(),maxPixels=256).reproject(proj(100))
    valid = fine(days.select(0).count()).gte(3)
    if kind=="evi":
        image = fine(days.median())
    else:
        image = fine(days.mean()).gte(.3)
    values = mean(image.updateMask(valid)).unmask(-9999,False)
    return values.addBands(mean(valid.unmask(0,False)).rename(kind+"_support")), ids


def fetch_image(root,c,kind):
    p = workspace(root)/(kind+".npz")
    if p.with_suffix(".json").exists():
        return
    image, ids = optical(c,kind)
    meta = read_json(root/"results/stage12a/manifest.json")["optical"]["s2" if kind=="evi" else "dw"]
    if meta["ids"]!=ids:
        raise ValueError("2025 GEE archive changed")
    rr,cc = np.where(c.land)
    tile = 90
    tiles = np.unique(np.c_[rr//tile,cc//tile],axis=0)
    data = {"cells":np.flatnonzero(c.land)}
    stamp = sha(Path(__file__))[:12]
    def get(q):
        i,j = map(int,q*tile)
        part = p.with_name(f"{kind}_{stamp}_{i}_{j}.npz")
        use = (rr//tile==q[0]) & (cc//tile==q[1])
        if not part.exists():
            g = c.grid
            win = g.window(i,j,min(tile,g.height-i),min(tile,g.width-j))
            pix = read_raster(image,win)[rr[use]-i,cc[use]-j]
            save_npz(part,{"cells":data["cells"][use],**{k:pix[k] for k in pix.dtype.names}})
        with np.load(part,allow_pickle=False) as z:
            np.testing.assert_array_equal(z["cells"],data["cells"][use])
            return use,{k:z[k] for k in z.files if k!="cells"}
    with ThreadPoolExecutor(5) as pool:
        for i,(use,values) in enumerate(pool.map(get,tiles)):
            for name,v in values.items():
                data.setdefault(name,np.empty(rr.size,v.dtype))[use] = v
            print(kind,i+1,len(tiles),flush=True)
    save_npz(p,data)
    save_json(p.with_suffix(".json"),dict(ids=ids,grid=asdict(c.grid),sha256=sha(p),code=sha(Path(__file__))))


def district_ids(d):
    return d.CodProv.astype(int)*100+d.CodDist.astype(int)


def fetch_districts(root,c):
    import geomoz
    from geomoz.utils.data import get_data_path
    p = workspace(root)/"districts.npz"
    if p.with_suffix(".json").exists():
        return
    if version("geomoz")!="0.1.4":
        raise ValueError("Expected GeoMoz 0.1.4")
    d = geomoz.read_district(year=2017,simplified=False)
    d = d.loc[d.CodProv.astype(int)==11].copy().to_crs(c.grid.crs)
    d["code"] = district_ids(d)
    ids = sorted(d.code.tolist())
    asset = ee.FeatureCollection(MAPUTO_DISTRICTS)
    if ids!=list(range(1101,1108)) or sorted(map(int,asset.aggregate_array("dist_id").getInfo()))!=ids:
        raise ValueError("Check district identifiers")
    invalid = d.loc[~d.is_valid,"code"].tolist()
    d["geometry"] = d.geometry.make_valid()
    g = c.grid
    transform = from_origin(g.west,g.north,g.scale,g.scale)
    masks = [rasterize([geom],out_shape=c.land.shape,transform=transform).astype(bool) for geom in d.geometry]
    grid = np.where(np.sum(masks,axis=0)==1,np.sum([v*k for v,k in zip(masks,d.code)],axis=0),0)
    save_npz(p,{"district":grid})
    save_json(p.with_suffix(".json"),dict(grid=asdict(g),sha256=sha(p),code=sha(Path(__file__)),
        source="geolithicamz/geomoz-data/district_2017.gpkg",version=version("geomoz"),
        source_hash=sha(Path(get_data_path("district_2017.gpkg"))),repaired=invalid,
        ambiguous=int((np.sum(masks,axis=0)>1).sum()),names={str(r.code):r.Distrito for r in d.itertuples()}))


def fetch_osm(root):
    p = workspace(root)/"parks.json"
    if not p.exists():
        r = requests.get(ENDPOINT,params={"data":QUERY},timeout=180,
                         headers={"User-Agent":"GeolithicaMaputoResearch/12E (github.com/heltrakinho07/geolithica-urban-climate-intelligence-)"})
        r.raise_for_status()
        if r.json().get("remark") or not r.json().get("elements"):
            raise ValueError("Incomplete Overpass response")
        p.write_bytes(r.content)
        save_json(p.with_name("query.json"),dict(endpoint=ENDPOINT,query=QUERY))
    if read_json(p.with_name("query.json"))!={"endpoint":ENDPOINT,"query":QUERY}:
        raise ValueError("Unexpected OSM query")


def load(root,c):
    data,meta = {},{}
    for k in ("districts","evi","dw"):
        p = workspace(root)/(k+".npz")
        m = read_json(p.with_suffix(".json"))
        if m["sha256"]!=sha(p) or m["grid"]!=asdict(c.grid) or m["code"]!=sha(Path(__file__)):
            raise ValueError(k)
        meta[k] = m
        with np.load(p,allow_pickle=False) as z:
            if k!="districts":
                np.testing.assert_array_equal(z["cells"],np.flatnonzero(c.land))
            data.update({v:z[v] for v in z.files if v!="cells"})
    p = workspace(root)/"parks.json"
    meta["osm"] = {**read_json(p.with_name("query.json")),"sha256":sha(p)}
    if meta["osm"]["query"]!=QUERY:
        raise ValueError("Wrong OSM snapshot")
    return data,meta,read_json(p)["elements"]


if __name__=="__main__":
    root = Path.cwd()
    workspace(root).mkdir(parents=True,exist_ok=True)
    c = validation_grid(root)
    initialize()
    fetch_osm(root)
    with ThreadPoolExecutor(2) as pool:
        job = pool.submit(fetch_districts,root,c)
        for name in ("evi","dw"):
            fetch_image(root,c,name)
        job.result()
    load(root,c)
