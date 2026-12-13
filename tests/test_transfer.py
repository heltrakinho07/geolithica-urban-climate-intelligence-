from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import rasterio
from scipy.spatial.distance import pdist, squareform

from pipeline.transfer import BANDS
from pipeline.transfer_models import response, split
from pipeline.transfer_spatial import holm, intervals, moran, rook, variogram

ROOT = Path(__file__).resolve().parents[1]/"docs/resultados-2025/stage12c"


def table(key):
    return pd.read_csv(ROOT/(key+".csv"))


def test_north_uses_south_only_and_two_km_halo():
    df = pd.DataFrame({"x":[0, 100, 2000, 2100, 3000], "y":[0]*5,
                       "sector":["NORTH","SOUTH","SOUTH","SOUTH","ISLAND"]})
    fit, hold, nearest = split(df, "NORTH", -1)
    assert fit.tolist() == [False,False,True,True,False] and nearest == 2000
    assert hold.tolist() == [True,False,False,False,False]


def test_reference_and_observed_medians_avoid_leakage_and_day_duplicates():
    a = np.array([[20,21], [30,28], [40,42], [20,25]], float)
    train = np.array([True,False])
    target, obs, ref, counts, records = response(a, list("aabc"), train)
    assert counts[1] == 3 and target[1] == 2 and ref[1] == 25 and obs[1] == 25
    assert target[1] != obs[1]-ref[1]
    a[:, 1] += 20
    assert records == response(a, list("aabc"), train)[-1]
    a[3, 1] = np.nan
    assert np.isnan(response(a, list("aabc"), train)[0][1])


def test_symmetric_moran_matches_dense_binary_definition():
    xy = np.array([[0,0],[100,0],[200,0],[200,100],[2000,100]])
    v = np.array([1.,2.,5.,6.,200.])
    w = squareform(pdist(xy[:-1])) == 100
    z = v[:-1]-v[:-1].mean()
    value = len(z)/w.sum()*(z@w@z)/(z@z)
    result = moran(v,rook(xy),99)
    assert result["I"] == pytest.approx(value)
    assert result["isolates"] == 1 and result["edges"] == 3
    assert result["p_upper"] >= .01
    assert len(rook(xy, [0,0,1,1,1])[0]) == 2
    assert moran(np.ones(5), rook(xy))["I"] is None
    with pytest.raises(ValueError):
        rook(xy[[0,0]])


def test_semivariogram_fft_matches_unique_pairs_with_holes():
    xy = np.array([[0,0],[100,0],[300,100],[0,200],[1000,0],[0,400]])
    v = np.array([1.,0.,-4.,2.,6.,5.])
    dist = pdist(xy)
    diff = pdist(v[:,None])**2/2
    result = variogram(xy,v,500)
    assert sum(r["pairs"] for r in result) == (dist<=500).sum()
    for r in result:
        ix = (dist > r["upper_m"]-100) & (dist <= r["upper_m"])
        assert r["pairs"] == ix.sum()
        assert r["gamma"] == pytest.approx(diff[ix].mean())
        assert r["mean_m"] == pytest.approx(dist[ix].mean())


def test_cluster_resampling_and_holm():
    xy = np.array([[0,0],[100,0],[6000,0]])
    z = intervals(xy, np.array([4.,4.,1.]), np.zeros(3),5000,1000)
    assert z["regions"] == 2 and z["mae_lo"] == 1 and z["mae_hi"] == 4
    assert z["gain_lo"] == z["gain_hi"] == 0
    np.testing.assert_allclose(holm([.5,.04,.03,.001]), [.5,.09,.09,.004])


def test_release_hashes_and_scope():
    m = json.loads((ROOT/"manifest.json").read_text())
    assert m["training"] == [2023,2025] and m["retrospective_test"] == 2022
    assert not m["operational"] and not m["suhi"]
    assert all(p["date"].startswith("2022-") for p in m["new_archive"]["thermal"]["passes"])
    for key, digest in m["outputs"].items():
        assert sha256((ROOT/key).read_bytes()).hexdigest() == digest
    q = table("partitions")
    assert (q.nearest_m >= 2000).all()
    assert (q.used <= q.thermal).all() and (q.thermal <= q.land).all()
    refs = table("references")
    assert refs.used.eq(refs.observed >= .3*refs.source_land).all()
    assert refs.used.eq(refs.reference_c.notna()).all()


def test_reconstruct_all_metrics_and_map_locations():
    df = pd.read_csv(ROOT/"evaluated.csv.gz")
    assert not df.duplicated(["year","x","y"]).any()
    assert (df.days >= 3).all()
    np.testing.assert_allclose(df.estimated, df.RF_full+df.reference, atol=1e-6)
    for row in table("scores").itertuples():
        d = df[(df.year==row.year) & (df.sector==row.sector)]
        y = d.target if row.scale=="relative" else d.observed
        pred = d[row.model] if row.scale=="relative" else d.estimated
        err = pred-y
        assert row.n == len(d)
        assert row.mae == pytest.approx(err.abs().mean())
        assert row.bias == pytest.approx(err.mean(),abs=1e-7)
        assert row.rmse == pytest.approx(np.sqrt((err**2).mean()))
        assert row.r2 == pytest.approx(1-(err**2).sum()/((y-y.mean())**2).sum())
    for year, g in df.groupby("year"):
        with rasterio.open(ROOT/f"surface_{year}.tif") as ds:
            assert ds.crs.to_epsg() == 32736 and ds.res == (100.,100.)
            assert ds.descriptions == tuple(BANDS.values())
            r,c = rasterio.transform.rowcol(ds.transform,g.x,g.y)
            for i, name in enumerate(BANDS,1):
                data = ds.read(i,masked=True)
                assert data.count()==len(g)
                np.testing.assert_allclose(data[r,c],g[name],atol=1e-5)


def test_decisions_and_residual_checks():
    s = table("screen")
    expected = (s.pct>=50)&(s.evaluated>=100)&(s.regions30>=10)&(s.r2>0)&(s.gain_lo>0)
    assert expected.equals(s.screen)
    m = table("moran").query("permutations == 999")
    assert len(m)==4 and (m.model=="RF_full").all()
    np.testing.assert_allclose(holm(m.p_upper),m.p_holm)
    assert (table("variogram").gamma>=0).all()


def test_review_and_common_locations():
    spec = json.loads((ROOT/"supplement.json").read_text())
    assert sha256((ROOT/"manifest.json").read_bytes()).hexdigest() == spec["manifest"]
    for key, digest in spec["outputs"].items():
        assert sha256((ROOT/key).read_bytes()).hexdigest() == digest
    d = pd.read_csv(ROOT/"evaluated.csv.gz")
    for row in table("persistence").query("region == -1").itertuples():
        g = d[d.sector==row.sector].copy()
        g["e"] = g[row.model]-g.target
        e = g.pivot(index=["x","y"], columns="year", values="e").dropna()
        assert len(e) == row.n
        assert np.corrcoef(e.to_numpy().T)[0,1] == pytest.approx(row.r)
        assert (e < -1).all(axis=1).sum() == row.both_under_1
        assert (e > 1).all(axis=1).sum() == row.both_over_1


def test_real_moran_and_first_lag_against_coordinate_pairs():
    from scipy.spatial import cKDTree
    data = pd.read_csv(ROOT/"evaluated.csv.gz")
    curves = table("variogram")
    for m in table("moran").query("permutations==999").itertuples():
        d = data[(data.year==m.year) & (data.sector==m.sector)]
        a, b = cKDTree(d[["x","y"]]).query_pairs(100, output_type="ndarray").T
        obs = d.error.to_numpy()
        ids = np.unique(np.r_[a, b])
        z = obs-obs[ids].mean()
        assert len(a)==m.edges and len(ids)==m.connected
        value = np.mean(z[a]*z[b])/np.mean(z[ids]**2)
        assert value == pytest.approx(m.I)
        v = curves[(curves.year==m.year) & (curves.sector==m.sector) & (curves.upper_m==100)]
        assert v.pairs.item()==len(a)
        assert v.gamma.item() == pytest.approx(np.mean((obs[a]-obs[b])**2)/2)
