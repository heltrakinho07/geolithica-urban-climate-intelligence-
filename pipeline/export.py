"""Earth Engine seasonal exports; verified AOI and reference required."""
import argparse

import ee

from pipeline.common import BANDS,SEASONS
from pipeline.landsat import preprocess, seasonal_scenes, surface_temperature_scenes
from pipeline.study import geometry, load_config, study_geometry

def run(cfg,aoi,ref,year,season,l8,submit):
    scale, crs = cfg["scale"], cfg["crs"]
    c = surface_temperature_scenes(seasonal_scenes(aoi, year, season, l8)).map(preprocess)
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
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default="config/study.json")
    parser.add_argument("--year", type=int, choices=range(2015, 2027), default=2025)
    parser.add_argument("--season", choices=SEASONS, default="warm")
    parser.add_argument("--all", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--landsat8-only", action="store_true")
    args = parser.parse_args()

    config = load_config(args.config)
    if not config["boundary_reviewed"]:
        raise SystemExit("Review and document boundaries first.")

    ee.Initialize(project=config["project"])
    aoi = study_geometry(config)
    reference = geometry(config["reference"])
    if aoi.intersection(reference, 1).area(1).getInfo() > 1:
        raise SystemExit("Reference overlaps AOI.")

    years = range(2015, 2027) if args.all else [args.year]
    seasons = SEASONS if args.all else [args.season]
    for year in years:
        for season in seasons:
            run(config, aoi, reference, year, season, args.landsat8_only, args.submit)


if __name__ == "__main__":
    main()
