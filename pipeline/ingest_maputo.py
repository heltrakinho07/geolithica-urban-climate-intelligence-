"""Ingest the reviewed user-supplied municipal boundary file without simplifying geometry."""
import argparse, hashlib, json
from pathlib import Path
from shapely.geometry import shape, mapping
from shapely.ops import transform, unary_union
from pyproj import Transformer

NAMES={"1101":"KaMpfumo","1102":"Nlhamankulu","1103":"KaMaxakeni","1104":"KaMavota","1105":"KaMubukwana","1106":"KaTembe","1107":"KaNyaka"}
EXPECTED="61cad945506587c042a75156b4085a7704e425d5d186e4ccad409032b4f71c60"
def ingest(source,target):
    raw=Path(source).read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    if digest!=EXPECTED: raise ValueError("Source differs from reviewed file. Verify provenance before processing.")
    doc=json.loads(raw)
    if doc.get("type")!="FeatureCollection" or doc.get("crs",{}).get("properties",{}).get("name")!="urn:ogc:def:crs:OGC:1.3:CRS84":
        raise ValueError("Expected CRS84 FeatureCollection")
    features=doc["features"]
    ids=[f["properties"]["ID_Distrit"] for f in features]
    if len(ids)!=8 or set(ids)!=set(NAMES)|{"11"}: raise ValueError("Unexpected district IDs")
    t=Transformer.from_crs(4326,32736,always_xy=True).transform
    districts=[];unassigned=[];areas={};geoms=[]
    for f in features:
        p=f["properties"];k=p["ID_Distrit"];g=shape(f["geometry"])
        if p["CodProvinc"]!="11" or g.is_empty or not g.is_valid or g.geom_type!="MultiPolygon":raise ValueError(f"Invalid feature {k}")
        m=transform(t,g)
        if any(m.intersection(prev).area>1 for prev in geoms):raise ValueError(f"Overlap at {k}")
        geoms.append(m);areas[k]=m.area/1e6
        item={"type":"Feature","properties":{"district_id":k,"district_name":NAMES.get(k,""),"source_name":p["Distrito"],"province":"Maputo Cidade"},"geometry":f["geometry"]}
        (districts if k in NAMES else unassigned).append(item)
    airport=unassigned[0]
    for d in districts:
        k=d["properties"]["district_id"]
        d["properties"]["source_ids"]=[k]
        if k=="1104":
            merged=unary_union([shape(d["geometry"]),shape(airport["geometry"])])
            if not merged.is_valid:raise ValueError("Invalid merged airport geometry")
            d["geometry"]=mapping(merged)
            d["properties"]["source_ids"]=[k,"11"]
            d["properties"]["airport_assignment"]="analytical_user_directed_unverified"
    areas["1104"]+=areas["11"]
    out=Path(target);out.mkdir(parents=True,exist_ok=True)
    for name,fs in [("maputo.geojson",districts),("airport.geojson",unassigned)]:
        (out/name).write_text(json.dumps({"type":"FeatureCollection","features":fs},ensure_ascii=False,separators=(",",":")),encoding="utf-8")
    report={"source_sha256":digest,"area_km2":areas,"districts_total_km2":sum(areas[k] for k in NAMES),"total_km2":unary_union(geoms).area/1e6,"source_vintage":None,"source_license":None,"airport_assigned_to":"1104","airport_assignment_status":"User-directed analytical convention; official jurisdiction unverified","geometry_simplified":False}
    (out/"boundary_report.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("source");p.add_argument("--out",default="data/validation");a=p.parse_args();ingest(a.source,a.out)
