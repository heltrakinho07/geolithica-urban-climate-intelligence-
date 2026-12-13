"""12D scientific invariants and offline verification of published evidence."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio

from pipeline.spatial_audit import leave_one_out
from pipeline.spatial_diagnostics import gate, paired
from pipeline.spatial_environment import hours
from pipeline.spatial_features import matrix, neighbours, weather, spatial_lags
from pipeline.spatial_regression import estimate, partition, MODELS

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"docs/resultados-2025/stage12d"


def table(name):
    return pd.read_csv(OUT/(name+".csv"))


def test_minimum_complete_neighbours_and_self():
    xy = np.c_[np.arange(11)*10,np.zeros(11)]
    w = matrix(xy,100)
    assert w.diagonal().sum()==0 and (w!=w.T).nnz==0
    x = np.arange(11,dtype=float)[:,None]
    x[0] = 999
    x[-2:] = np.nan
    z = neighbours(w,x)
    np.testing.assert_allclose(z[0],[4.5,np.std(np.arange(1,9))])
    x[-3] = np.nan
    assert np.isnan(neighbours(w,x)[0]).all()
    assert np.isnan(neighbours(matrix(xy[:5],100),x[:5])).all()


def test_neighbours_never_cross_sector_or_use_temperature():
    q = pd.DataFrame({"sector":["SOUTH"]*6+["NORTH"]*6,"x":np.arange(12),"y":0,
                      "ndmi":[1]*6+[-1]*6,"fraction":.5,"n75":2,"building_h":4,
                      "target":np.nan})
    spatial_lags(q,{2024:(q,None,None)})
    np.testing.assert_array_equal(q.W_ndmi500,q.ndmi)
    np.testing.assert_array_equal(q.W_ndmi1000,q.ndmi)


def test_weather_dates_and_projection():
    assert hours("2024-06-01")==["20240601T01","20240601T07","20240531T06","20240530T06","20240529T06"]
    days = ["a","b","c","c","d"]
    m = np.array([[.1,4,3,1,1],[.3,5,3,1,1],[.5,6,3,1,1],[.9,9,9,9,9]])[:,:,None]
    valid = np.ones((5,3),bool)
    valid[0,2] = False
    z = weather(days,np.array([True]*4+[False]),valid,{"native":m,"era_id":[0,0,0]},
                {"dates":sorted(set(days))}, (np.array([1,0,1]),np.array([0,-1,0])))
    np.testing.assert_allclose(z["soil"],[.3,.3,np.nan])
    np.testing.assert_allclose(z["onshore"],[5,-3,np.nan])
    np.testing.assert_allclose(z["change"],[4,-2,np.nan])


@pytest.mark.parametrize("size",[3000,5000,8000])
def test_spatial_buffer(size):
    a,b = np.mgrid[0:24000:500,0:18000:500]
    q = pd.DataFrame({"x":a.ravel(),"y":b.ravel(),"sector":"SOUTH"})
    visited = np.zeros(len(q),int)
    for fold in range(4):
        fit,hold,d = partition(q,"SOUTH",size,fold)
        assert fit.any() and d>=2000 and not (fit&hold).any()
        visited += hold
    assert (visited==1).all()


def test_no_test_scaling_or_target():
    train = pd.DataFrame({"x":[1,2,3,4],"target":[2,4,6,8],"lcz":1})
    test = pd.DataFrame({"x":[5,1e9],"target":[-999,42]})
    pred = estimate(train,test,["x"])
    assert pred[0]==pytest.approx(5+5/1.01)
    assert estimate(train,test.iloc[:1],["x"])[0]==pytest.approx(pred[0])
    with pytest.raises(ValueError):
        estimate(train,test,["target"])
    with pytest.raises(ValueError):
        estimate(train,test.assign(x=np.nan),["x"])


def test_weighted_blocks_and_influence():
    xy = np.array([[0,0],[100,0],[5000,0]])
    x = np.array([2.,2.,5.])
    z = paired(xy,x,x*2,x,5000)
    assert z["gain"]==3 and z["gain_lo"]==2 and z["gain_hi"]==5
    np.testing.assert_array_equal(leave_one_out(xy,x,5000).gain,[5,2])


def test_every_gate_is_required():
    ok = dict(complete=True,pct=50,regions30=10,gain=.05,lo5=.01,lo10=.01,
              r2=.3,I_new=.6,I_base=.7,gain22=.01,gain26=.01)
    assert gate(pd.DataFrame([ok])).all()
    for k in ok:
        assert not gate(pd.DataFrame([{**ok,k:.7 if k=="I_new" else 0}])).any()


def test_product_integrity():
    manifest = json.loads((OUT/"manifest.json").read_text())
    assert not manifest["suhi"] and not manifest["operational"]
    assert set(manifest["training"])=={2023,2025}
    sources = {k:v for k,v in manifest["source_sha256"].items() if k.startswith("pipeline/spatial_")}
    assert len(sources)==9
    files = {**sources,**manifest["outputs"],**json.loads((OUT/"supplement.json").read_text()),
             **json.loads((OUT/"audit.json").read_text())}
    for name, digest in files.items():
        data = ((OUT if "/" not in name else ROOT)/name).read_bytes()
        if "/" in name:
            # Windows and Linux checkouts may differ in line endings.
            lf = data.replace(b"\r\n", b"\n")
            assert digest in {sha256(s).hexdigest() for s in (lf,lf.replace(b"\n",b"\r\n"))}
        else:
            assert sha256(data).hexdigest()==digest
    for year in (2022,2023,2024,2025,2026):
        src = manifest["sources"][str(year)]
        assert len(set(src["albedo"]["ids"]))==92 and len(set(src["et"]["ids"]))==11
        assert sorted({h for day in src["era"]["dates"] for h in hours(day)})==src["era"]["ids"]
    assert (table("splits").nearest_m>=2000).all()
    assert table("support").enough.all()
    assert table("reproduction").max_abs_error.max()<1e-6


def test_published_metrics_and_rasters():
    d = pd.read_csv(OUT/"estimates.csv.gz")
    assert not d.duplicated(["year","width","x","y"]).any()
    assert set(d.year)=={2022,2024,2026} and d.days.min()>=3
    s = table("scores").query("comparison=='main'").set_index(["sector","year","width","model"])
    for key, part in d.groupby(["sector","year","width"]):
        for model in MODELS:
            row = s.loc[(*key,model)]
            err = part[model]-part.target
            assert len(err)==row.n and err.abs().mean()==pytest.approx(row.mae)
            assert (err**2).mean()==pytest.approx(row.rmse**2)
            assert err.mean()==pytest.approx(row.bias)
            assert 1-err.var(ddof=0)/part.target.var(ddof=0)-err.mean()**2/part.target.var(ddof=0)==pytest.approx(row.r2)
    for year,q in d.query("width==5000").groupby("year"):
        with rasterio.open(OUT/f"relative_{year}.tif") as src:
            assert src.crs.to_epsg()==32736 and src.res==(100,100) and src.count==6
            row,col = rasterio.transform.rowcol(src.transform,q.x,q.y)
            image = src.read(masked=True)
            assert (image.count(axis=(1,2))==len(q)).all()
            a,b = q.OLS-q.target,q.SLX500-q.target
            np.testing.assert_allclose(image.data[:,row,col],[q.target,q.OLS,q.SLX500,a,b,abs(a)-abs(b)],atol=1e-6)


def test_paired_scores_and_decision():
    d = pd.read_csv(OUT/"extension_estimates.csv.gz")
    assert not d.duplicated(["year","comparison","x","y"]).any()
    ci = table("intervals").query("model=='extended' and bootstrap_m==5000").set_index(["sector","year","comparison"])
    for key, part in d.groupby(["sector","year","comparison"]):
        gain = abs(part.paired-part.target)-abs(part.extended-part.target)
        assert gain.mean()==pytest.approx(ci.loc[key,"gain"])
    decision = table("decision")
    assert not gate(decision).any()
    assert (gate(decision)==decision.meets_criteria).all()
    assert table("influence").query("year==2024").gain.max()<.05


def test_independent_2024_spatial_check():
    d = pd.read_csv(OUT/"estimates.csv.gz").query("width==5000 and year==2024")
    targets = table("moran").query("permutations>0").set_index(["sector","model"])
    for sector,p in d.groupby("sector"):
        for model in ("OLS","SLX500"):
            row = targets.loc[(sector,model)]
            values = dict(zip(zip(p.x,p.y),p[model]-p.target))
            edges = [(k,(x+dx,y+dy)) for k in values for x,y in [k]
                     for dx,dy in [(100,0),(0,100)] if (x+dx,y+dy) in values]
            nodes = {k for edge in edges for k in edge}
            mean = np.mean([values[k] for k in nodes])
            cross = sum((values[a]-mean)*(values[b]-mean) for a,b in edges)
            ss = sum((values[k]-mean)**2 for k in nodes)
            assert len(edges)==row.edges and len(nodes)==row.connected
            assert len(nodes)*cross/(len(edges)*ss)==pytest.approx(row.I)
            assert row.p_upper==.001
