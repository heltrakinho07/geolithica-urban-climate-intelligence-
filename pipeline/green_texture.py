"""Post hoc Sentinel-2 check of 2025 greenness and within-cell edges at 10 m."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import ee
import numpy as np

from pipeline.experiment import save_json
from pipeline.experiment_grid import Grid, read_raster
from pipeline.expanded_evidence import save_npz, read_json
from pipeline.green_sources import workspace
from pipeline.matching_optical import daily
from pipeline.reference_validation import sha
from pipeline.urban_sources import S2, load
from pipeline.validation_grid import initialize, validation_grid


def describe(x):
    """Fraction of high NDVI subcells and unlike 4-neighbour edges, excluding gaps."""
    valid = np.isfinite(x)
    green = (x>=.5)&valid
    n = valid.sum(axis=(1,2))
    cover = np.divide(green.sum(axis=(1,2)),n,out=np.full(len(x),np.nan),where=n>=90)
    edges = changes = 0
    for axis in (1,2):
        a,b = np.moveaxis(valid,axis,1),np.moveaxis(green,axis,1)
        both = a[:,1:] & a[:,:-1]
        edges += both.sum((1,2))
        changes += ((b[:,1:]!=b[:,:-1])&both).sum((1,2))
    return cover,np.divide(changes,edges,out=np.full(len(x),np.nan),where=n>=90)


def fetch(root,c):
    p = workspace(root)/"texture.npz"
    if p.with_suffix(".json").exists():
        return
    initialize()
    src = ee.ImageCollection(S2).filterBounds(c.rectangle()).filterDate("2025-06-01","2025-09-01")
    old,info = load(root,c,"s2")
    if src.aggregate_array("system:index").sort().getInfo()!=info["ids"]:
        raise ValueError("Sentinel archive drift")
    def ndvi(i):
        scl = i.select("SCL")
        return i.normalizedDifference(["B8","B4"]).updateMask(scl.eq(4).Or(scl.eq(5))).rename(
            "value").toFloat().copyProperties(i,["system:time_start"])
    col = daily(src.map(ndvi))
    image = col.median().updateMask(col.count().gte(3)).unmask(-9999,False)
    rr,cc = np.where(c.land)
    tile = 90
    tiles = np.unique(np.c_[rr//tile,cc//tile],axis=0)
    cells = np.flatnonzero(c.land)
    code = sha(Path(__file__))
    def get(q):
        i,j = map(int,q*tile)
        part = p.with_name(f"fine_{code[:12]}_{i}_{j}.npz")
        use = (rr//tile==q[0]) & (cc//tile==q[1])
        if not part.exists():
            g = c.grid
            w = g.window(i,j,min(tile,g.height-i),min(tile,g.width-j))
            win = Grid(g.crs,10,w.west,w.north,w.width*10,w.height*10)
            pix = read_raster(image,win)["value"].reshape(w.height,10,w.width,10).transpose(0,2,1,3)
            save_npz(part,{"cells":cells[use],"value":pix[rr[use]-i,cc[use]-j]})
        with np.load(part,allow_pickle=False) as z:
            np.testing.assert_array_equal(z["cells"],cells[use])
            return use,z["value"]
    values = np.empty((len(rr),10,10),np.float32)
    with ThreadPoolExecutor(5) as pool:
        for k,(use,v) in enumerate(pool.map(get,tiles)):
            values[use] = v
            print(k+1,len(tiles),flush=True)
    values[values<-1] = np.nan
    cover,edges = describe(values)
    ok = np.isfinite(cover)
    mean = np.nanmean(values[ok],axis=(1,2))
    diff = abs(mean-old["ndvi"][ok])
    np.testing.assert_allclose(mean,old["ndvi"][ok],rtol=0,atol=1e-5)
    save_npz(p,dict(cells=cells,cover=cover,edges=edges))
    save_json(p.with_suffix(".json"),dict(code=code,sha256=sha(p),ids=info["ids"],
              compared=int(ok.sum()),max_ndvi_difference=float(diff.max())))


if __name__=="__main__":
    root = Path.cwd()
    fetch(root,validation_grid(root))
