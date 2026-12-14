"""Offline checks of the 12E protocol, derived files and spatial registration."""
import json
from hashlib import sha256
from pathlib import Path
from statistics import median

import numpy as np
import pandas as pd
import pytest
import rasterio

from pipeline.green_pairs import matching, contrasts, summarize, boot_blocks
from pipeline.green_sources import district_ids
from pipeline.green_texture import describe
from pipeline.green_parks import daily_pci, geometry
from pipeline.green_study import YEARS

OUT = Path(__file__).resolve().parents[1]/"docs/resultados-2025/stage12e"


def read(key):
    return pd.read_csv(OUT/(key+".csv"))


def toy():
    return pd.DataFrame(dict(x=[50,250,450,650,850],y=50,eligible=True,wc=10,
        ndvi20=[.29,.5,.51,.1,.3],ndmi=[-.1,.2,.1,.1,.1],district=1106,
        sector="SOUTH",coast="0_1",built_class="sparse",broad=.4,height=5,
        slope=1.,fraction=.03,n75=1,building_h=0))


def test_composite_code():
    d = pd.DataFrame(dict(CodProv=["10","11","11"],CodDist=["01","01","07"]))
    assert district_ids(d).tolist()==[1001,1101,1107]


def test_disjoint_pairs_without_thermal_selection():
    d = toy()
    q = matching(d,"primary")
    assert set(zip(q.u,q.v))=={(0,1),(3,2)}
    assert len(set(q.u)|set(q.v))==4
    d["temperature"] = np.nan
    pd.testing.assert_frame_equal(q,matching(d,"A"))
    assert len(matching(d,"moisture"))==1
    assert matching(d.assign(wc=40),"no_crops").empty


@pytest.mark.parametrize("name,value",[("district",1104),("fraction",.09),("height",16),
    ("broad",.91),("coast","1_3"),("slope",4.1),("built_class","mixed"),("x",150),
    ("x",1150),("eligible",False),("ndvi20",.49)])
def test_pairs_reject_violations(name,value):
    d = toy().iloc[:2].copy()
    d.loc[1,name]=value
    assert matching(d,"primary").empty


def test_no_temporal_pseudoreplication():
    p = matching(toy().iloc[:2],"primary")
    t = np.array([[10,7],[11,6],[12,7],[15,10],[1,2]])
    mask = np.ones_like(t,bool)
    mask[2,0]=False
    mask[3,1]=False
    days = contrasts(p,t,mask,["a","a","b","b","c"])
    assert days.a.iloc[0]==4 and np.isnan(days.b.iloc[0]) and days.c.iloc[0]==-1
    assert summarize(p,days)["pairs"]==0


def test_bootstrap_weights_and_gate():
    s = boot_blocks(np.array([0.,0.,9.]),np.array([1,1,2]),2000)
    assert (s==9).mean()==pytest.approx(.25,abs=.04)
    p = pd.DataFrame(dict(block=np.arange(30)//3,region=np.arange(30)//6))
    days = pd.DataFrame(np.ones((30,4)))
    assert summarize(p,days,100)["consistent"]
    assert not summarize(p,days.iloc[:,:3],100)["consistent"]
    assert not summarize(p.assign(region=1),days,100)["support"]


def test_no_vegetation_inference_at_gaps():
    x = np.zeros((4,10,10))
    x[0,:,:5]=.50
    x[1,:2]=np.nan
    x[2]=.51
    x[3,:,0]=np.nan
    cover,edge = describe(x)
    np.testing.assert_allclose(cover,[.5,np.nan,1,0])
    np.testing.assert_allclose(edge,[10/180,np.nan,0,0])


def test_pci_simultaneity_and_core_size():
    core = np.arange(10)<4
    t = np.tile([20]*4+[22]*6,(4,1))
    valid = np.ones_like(t,bool)
    valid[2,:2]=False
    valid[3,-2:]=False
    a = daily_pci(core,~core,t,valid,["a","a","b","c"])
    assert a.to_dict()=={"a":2}
    with pytest.raises(ValueError):
        geometry(dict(type="way",nodes=[1,2,3]),lambda x,y:(x,y))


def test_source_and_product_hashes():
    m = json.loads((OUT/"manifest.json").read_text(encoding="utf8"))
    review = json.loads((OUT/"review.json").read_text())
    assert m["years"]==list(YEARS) and not m["suhi"] and not m["operational"]
    for key,v in {**m["outputs"],**review["outputs"]}.items():
        assert sha256((OUT/key).read_bytes()).hexdigest()==v
    for key,v in m["source_sha256"].items():
        if key.startswith("pipeline/green_"):
            b = (OUT.parents[2]/key).read_bytes().replace(b"\r\n",b"\n")
            assert sha256(b.replace(b"\n",b"\r\n")).hexdigest()==v
    assert review["texture"]["max_ndvi_difference"]<1e-5
    assert review["texture"]["ids"]==m["sources"]["evi"]["ids"]
    assert m["sources"]["asset_check"]["land_mask_changes"]==0
    assert m["sources"]["districts"]["version"]=="0.1.4"


def test_geo_support_and_park_exclusions():
    d = read("districts")
    assert (d.agreed+d.excluded==d.land).all()
    assert d.land.sum()==read("crosswalk").n.sum()==32946
    assert d.excluded.sum()==677
    s = read("support")
    assert (s.joint<=s.qa).all() and (s.joint<=s.optical).all()
    assert (s.agreed<=s.land).all() and (s.emissivity<=s.l2sp).all()
    parks = read("parks")
    assert parks.osm_id.is_unique and parks.core_cells.max()<3
    assert read("park_dates").empty and read("rings").pci.isna().all()
    assert (read("rings").groupby("osm_id").size()==5).all()


def test_all_observations_against_pairs_and_summary():
    p = pd.read_csv(OUT/"pairs.csv.gz")
    o = pd.read_csv(OUT/"observations.csv.gz")
    index = ["year","spec","pair"]
    assert not p.duplicated(index).any() and not o.duplicated(index+["date"]).any()
    by = o.groupby(index).difference.agg(["size","median"])
    a = p.join(by,on=index)
    np.testing.assert_array_equal(a.days,a["size"].fillna(0))
    np.testing.assert_allclose(a.delta,a["median"].where(a.days>=3),atol=1e-9)
    for key,g in p.groupby(["year","spec"]):
        coords = [(x,y) for arm in ("low","high") for x,y in zip(g[arm+"_x"],g[arm+"_y"])]
        assert len(set(coords))==len(coords)
        assert g.distance_m.between(200,1000).all()
        assert abs(g.high_fraction-g.low_fraction).max()<=.0500001
        assert abs(g.high_height-g.low_height).max()<=10
        assert abs(g.high_slope-g.low_slope).max()<=3.0000001
        assert abs(g.high_broad-g.low_broad).max()<=.5000001
        if key[1]!="evi":
            assert (g.low_ndvi20<.30).all() and (g.high_ndvi20>=.50).all()
    for row in read("contrasts").itertuples():
        g = p[(p.year==row.year)&(p.sector==row.sector)&(p.spec==row.spec)]
        if row.group=="built10":
            g = g[g.built_class!="sparse"]
        elif row.group!="all":
            g = g[g.built_class==row.group]
        assert len(g)==row.matched
        g = g.dropna(subset=["delta"])
        assert len(g)==row.pairs
        values = [median(z.delta) for _,z in g.groupby("block")]
        assert row.blocks==len(values)
        if values:
            assert median(values)==pytest.approx(row.delta)
        else:
            assert pd.isna(row.delta)
        assert row.support==(row.blocks>=10 and row.pairs>=30 and row.regions>=5)
        assert row.consistent==(row.support and min(row.space_lo,row.date_lo,row.drop_day_min,row.drop_block_min)>0)


def test_review_grid_and_unobserved_cells():
    f = pd.read_csv(OUT/"field.csv.gz")
    assert (f.visit<=f.reviewable).all() and (f.reviewable<=f.eligible).all()
    assert (f.loc[f.visit,"relative_c"]>=1).all()
    assert f.loc[~f.reviewable,"relative_c"].isna().all()
    with rasterio.open(OUT/"review_2025.tif") as src:
        assert src.crs.to_epsg()==32736 and src.res==(100,100)
        cube = src.read(masked=True)
        ix = f[f.reviewable]
        row,col = rasterio.transform.rowcol(src.transform,ix.x,ix.y)
        assert cube[0].count()==len(ix)
        np.testing.assert_allclose(cube[0,row,col],ix.relative_c,atol=1e-5)
        np.testing.assert_array_equal(cube[1,row,col],ix.visit)
        assert cube[1].sum()==read("visits").visit.sum()
