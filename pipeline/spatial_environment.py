"""12D Earth Engine covariates. No target temperatures used for extraction."""
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from datetime import date, datetime, timedelta
from pathlib import Path

import ee
import numpy as np
from pyproj import Transformer

from pipeline.expanded_evidence import read_json, save_npz
from pipeline.experiment import save_json
from pipeline.experiment_grid import Grid, read_raster
from pipeline.reference_validation import sha
from pipeline.spatial_year import workspace
from pipeline.thermal_passages import load_period, _cache_path
from pipeline.validation_grid import initialize, validation_grid

HEIGHT = "JRC/GHSL/P2023A/GHS_BUILT_H/2018"
ALBEDO = "MODIS/061/MCD43A3"
ET = "MODIS/061/MOD16A2"
ERA = "ECMWF/ERA5_LAND/HOURLY"
YEARS = (2023,2025,2024,2022,2026)
METEO = Grid("EPSG:4326", .1, 32.05, -25.35, 14, 14)


def archive(root, c, year):
    work = {2022:root/"results/stage12c_cache",2024:workspace(root)}.get(year,root)
    if not _cache_path(work,c,year,"cool").exists():
        raise FileNotFoundError(year)
    return load_period(work,c,year,"cool")


def hours(day):
    d = date.fromisoformat(day)
    return [d.strftime("%Y%m%dT")+h for h in ("01","07")] + [
        (d-timedelta(days=j)).strftime("%Y%m%dT06") for j in (1,2,3)]


def era_cells(c):
    r, k = np.where(c.land)
    lon, lat = Transformer.from_crs(c.grid.crs, METEO.crs, always_xy=True).transform(
        c.grid.west+(k+.5)*c.grid.scale, c.grid.north-(r+.5)*c.grid.scale)
    x = np.floor((lon-METEO.west)/METEO.scale).astype(int)
    y = np.floor((METEO.north-lat)/METEO.scale).astype(int)
    return np.ravel_multi_index((y,x),(METEO.height,METEO.width))


def meteo(c, period):
    dates = sorted(set(p["date"] for p in period.passes))
    times = [s["date_utc"] for s in period.scene_rows]
    if not all(datetime.fromisoformat(t).hour == 7 for t in times):
        raise ValueError("Check 07 UTC wind against overpass times")
    ids = sorted({v for d in dates for v in hours(d)})
    images = []
    for i in ids:
        im = ee.Image(ERA+"/"+i)
        if i.endswith("06"):
            x = im.select("volumetric_soil_water_layer_1").rename("s"+i)
        else:
            x = im.select(["u_component_of_wind_10m","v_component_of_wind_10m"],["u"+i,"v"+i])
        images.append(x.toFloat().unmask(-9999,False))
    raw = read_raster(ee.Image.cat(images), METEO)
    def get(band):
        a = raw[band].ravel().astype(float)
        return np.where(a == -9999, np.nan, a)
    rows = []
    for d in dates:
        night, morning, *prior = hours(d)
        soil = np.mean([get("s"+i) for i in prior],axis=0)
        rows.append([soil,get("u"+morning),get("v"+morning),get("u"+night),get("v"+night)])
    return {"native": np.array(rows), "era_id":era_cells(c)}, {
        "source":ERA,"ids":ids,"dates":dates,"acquisitions":times,"grid_native":asdict(METEO)}


def modis(c, year, kind):
    albedo = kind=="albedo"
    src = ALBEDO if albedo else ET
    # ET dates are start dates. The last admissible interval begins on 24 August.
    end = "09-01" if albedo else "08-25"
    col = ee.ImageCollection(src).filterDate(f"{year}-06-01",f"{year}-"+end)
    ids = col.aggregate_array("system:index").sort().getInfo()
    def flag(i):
        if albedo:
            v = i.select("Albedo_BSA_shortwave").multiply(.001)
            good = i.select("BRDF_Albedo_Band_Mandatory_Quality_shortwave").eq(0).And(v.lte(1))
        else:
            v = i.select("ET").multiply(.1/8)
            qa = i.select("ET_QC")
            good = qa.bitwiseAnd(1).eq(0).And(qa.rightShift(5).lte(1)).And(v.lte(32700*.1/8))
        return v.updateMask(good.And(v.gte(0))).rename(kind).toFloat()
    values = col.map(flag)
    if len(ids) < 3:
        raise ValueError("Incomplete MODIS catalogue")
    proj = col.first().select(0).projection()
    # Request integer row and column on the original sinusoidal grid before encoding.
    xy = ee.Image.pixelCoordinates(proj).reproject(proj).floor()
    summary = values.median() if albedo else values.mean()
    stack = ee.Image.cat([summary.unmask(-9999,False), values.count().unmask(0,False).rename("n"),
                          xy.select("y").toDouble().multiply(100000).add(xy.select("x")).rename("native")])
    raw = read_raster(stack,c.grid)[c.land]
    valid = (raw["n"] >= 3) & (raw[kind] >= 0)
    native = raw["native"].astype(np.int64)
    if not 100 < np.unique(native).size < 5000 or np.any(native == np.iinfo(np.int32).max):
        raise ValueError("Invalid MODIS identifiers")
    return {kind:np.where(valid,raw[kind],np.nan), kind+"_n":raw["n"],
            kind+"_id":native}, {"source":src,"ids":ids}


def path(root, year, kind):
    return workspace(root)/"native_environment"/f"{kind}_{year}.npz"


def read(root,c,year,kind):
    p = path(root,year,kind)
    meta = read_json(p.with_suffix(".json"))
    if (meta["sha256"] != sha(p) or meta["code"] != sha(Path(__file__)) or
            meta["grid"] != asdict(c.grid) or (meta["year"],meta["kind"])!=(year,kind)):
        raise ValueError("Changed environmental input")
    with np.load(p,allow_pickle=False) as z:
        np.testing.assert_array_equal(z["cells"],np.flatnonzero(c.land))
        return {k:z[k] for k in z.files if k!="cells"},meta


def extract(root,c,year,kind):
    p = path(root,year,kind)
    p.parent.mkdir(exist_ok=True,parents=True)
    if not p.with_suffix(".json").exists():
        if kind=="era":
            arrays,meta = meteo(c,archive(root,c,year))
        elif kind=="height":
            h = ee.Image(HEIGHT).select("built_height").toFloat().unmask(-9999,False)
            a = read_raster(h,c.grid)["built_height"][c.land]
            arrays,meta = {"building_h":np.where(a>=0,a,np.nan)}, {"source":HEIGHT}
        else:
            arrays,meta = modis(c,year,kind)
        save_npz(p,{"cells":np.flatnonzero(c.land),**arrays})
        save_json(p.with_suffix(".json"),{**meta,"year":year,"kind":kind,"code":sha(Path(__file__)),
                                          "grid":asdict(c.grid),"sha256":sha(p)})
    read(root,c,year,kind)
    print(year,kind,"OK",flush=True)


if __name__ == "__main__":
    root = Path.cwd()
    c = validation_grid(root)
    initialize()
    with ThreadPoolExecutor(4) as pool:
        jobs = [(2018,"height")]+[(y,k) for y in YEARS for k in ("albedo","et","era")]
        futures = [pool.submit(extract,root,c,y,k) for y,k in jobs]
        for future in futures:
            future.result()
