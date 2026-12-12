"""Earth Engine seasonal exports; verified AOI and reference required."""
import argparse,json
from pathlib import Path
import ee
from pipeline.common import BANDS,SEASONS
def geometry(path):
    o=json.loads(Path(path).read_text())
    if o["type"]=="FeatureCollection": return ee.FeatureCollection([ee.Feature(f) for f in o["features"]]).geometry()
    return ee.Geometry(o["geometry"] if o["type"]=="Feature" else o)
def preprocess(i):
    q=i.select("QA_PIXEL")
    u=i.select("ST_QA").multiply(.01).rename("LST_QA")
    mask=q.bitwiseAnd(63).eq(0).And(q.bitwiseAnd(128).eq(0)).And(i.select("QA_RADSAT").eq(0)).And(u.lte(3)).And(i.select("ST_CDIST").multiply(.01).gte(1))
    sr=i.select(["SR_B3","SR_B4","SR_B5","SR_B6"],["G","R","N","S"]).multiply(.0000275).add(-.2)
    def idx(a,b,n):
        d=sr.select(a).add(sr.select(b))
        return sr.select(a).subtract(sr.select(b)).divide(d).updateMask(d.gt(1e-6)).rename(n)
    lst=i.select("ST_B10").multiply(.00341802).add(149).subtract(273.15).rename("LST")
    out=lst.addBands([idx("N","R","NDVI"),idx("S","N","NDBI"),idx("G","N","NDWI"),u])
    return out.updateMask(mask).updateMask(out.mask().reduce(ee.Reducer.min())).copyProperties(i,["system:time_start","SPACECRAFT_ID","LANDSAT_PRODUCT_ID"])
def run(cfg,aoi,ref,year,season,l8,submit):
    scale=cfg["scale"];crs=cfg["crs"];start,end=SEASONS[season]
    c=ee.ImageCollection("LANDSAT/LC08/C02/T1_L2")
    if not l8:c=c.merge(ee.ImageCollection("LANDSAT/LC09/C02/T1_L2"))
    c=c.filterBounds(aoi).filterDate(ee.Date.fromYMD(year,start,1),ee.Date.fromYMD(year,end,1)).filter(ee.Filter.eq("PROCESSING_LEVEL","L2SP")).map(preprocess)
    total=ee.Number(ee.Image.constant(1).rename("n").reduceRegion(ee.Reducer.count(),ref,scale=scale,crs=crs,maxPixels=1e9).get("n"))
    def normalize(i):
        s=i.select("LST").reduceRegion(ee.Reducer.mean().combine(ee.Reducer.count(),sharedInputs=True),ref,scale=scale,crs=crs,maxPixels=1e9,tileScale=4)
        n=ee.Number(ee.Algorithms.If(s.get("LST_count"),s.get("LST_count"),0))
        mean=ee.Number(ee.Algorithms.If(n.gt(0),s.get("LST_mean"),0))
        coverage=n.divide(total.max(1))
        ok=n.gte(cfg["min_reference_pixels"]).And(coverage.gte(cfg["min_reference_coverage"]))
        return i.addBands(i.select("LST").subtract(mean).rename("SUHI")).set({"accepted":ok,"reference_count":n,"reference_lst":mean,"coverage":coverage,"date":i.date().format("YYYY-MM-dd")})
    norm=c.map(normalize); matched=norm.filter(ee.Filter.eq("accepted",1))
    n=matched.size().getInfo();print(year,season,"qualified scenes:",n)
    if n==0:return
    obs=matched.select("LST").count().rename("OBS_COUNT")
    comp=matched.median().addBands(ee.Image("USGS/SRTMGL1_003").select("elevation").rename("ELEV")).addBands(obs).select(BANDS).updateMask(obs.gte(cfg["min_observations"])).clip(aoi)
    def decorate(f):
        xy=f.geometry().transform(crs,1).coordinates()
        return f.set({"x":xy.get(0),"y":xy.get(1),"year":year,"season":season}).setGeometry(None)
    samples=comp.sample(region=aoi,projection=ee.Projection(crs),scale=scale,numPixels=cfg["samples"],seed=cfg["seed"],geometries=True,tileScale=4).map(decorate)
    scenes=ee.FeatureCollection(norm.toList(norm.size()).map(lambda i:ee.Feature(None,ee.Image(i).toDictionary(["date","SPACECRAFT_ID","LANDSAT_PRODUCT_ID","reference_count","reference_lst","coverage","accepted"]))))
    print("Candidate sample size:",samples.size().getInfo())
    if not submit:return
    name=f"climate_{year}_{season}"+("_l8" if l8 else "")
    folder="GEOLITHICA_GEO_RDI_2027_001"
    tasks=[ee.batch.Export.image.toDrive(image=comp.toFloat().unmask(-9999),description=name,folder=folder,region=aoi,scale=scale,crs=crs,maxPixels=1e10,fileFormat="GeoTIFF",formatOptions={"cloudOptimized":True,"noData":-9999}),ee.batch.Export.table.toDrive(collection=samples,description=name+"_samples",folder=folder,fileFormat="CSV"),ee.batch.Export.table.toDrive(collection=scenes,description=name+"_scenes",folder=folder,fileFormat="CSV")]
    for t in tasks:t.start();print(t.id)
def main():
    p=argparse.ArgumentParser();p.add_argument("--config",default="config/study.json");p.add_argument("--year",type=int,choices=range(2015,2027),default=2025);p.add_argument("--season",choices=SEASONS,default="warm");p.add_argument("--all",action="store_true");p.add_argument("--submit",action="store_true");p.add_argument("--landsat8-only",action="store_true");a=p.parse_args()
    cfg=json.loads(Path(a.config).read_text())
    if not cfg["boundary_reviewed"]:raise SystemExit("Review and document boundaries first.")
    ee.Initialize(project=cfg["project"]);aoi=geometry(cfg["aoi"]);ref=geometry(cfg["reference"])
    if aoi.intersection(ref,1).area(1).getInfo()>1:raise SystemExit("Reference overlaps AOI.")
    for year in (range(2015,2027) if a.all else [a.year]):
        for season in (SEASONS if a.all else [a.season]):run(cfg,aoi,ref,year,season,a.landsat8_only,a.submit)
if __name__=="__main__":main()
