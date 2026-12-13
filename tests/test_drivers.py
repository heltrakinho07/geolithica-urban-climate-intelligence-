from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pipeline.drivers import decisions
from pipeline.drivers_models import SETS, centred, metrics, partition
from pipeline.drivers_pairs import assign, admissible
from pipeline.drivers_sources import ratios

FOLDER = Path(__file__).resolve().parents[1]/"docs/resultados-2025/stage12b"


def table(name):
    return pd.read_csv(FOLDER/(name+".csv"))


def test_spectral_definitions_and_redundancy():
    sample = ratios(.6, .2, .1, .3)
    np.testing.assert_allclose(sample, [.5, 1/3, -1/3, -1/6])
    np.testing.assert_allclose(sample, ratios(6000, 2000, 1000, 3000))
    assert "ndbi" not in SETS["full"]
    assert set(SETS["full"])-set(SETS["spectral"]) == {"ndvi20"}
    assert not {"target","year","x","y","temp"}.intersection(SETS["full"])


def test_max_cardinality_first_without_replacement():
    costs = np.array([[0., 3., np.inf], [2., np.inf, np.inf], [np.inf]*3])
    i, j = assign(costs)
    assert set(zip(i, j)) == {(0, 1), (1, 0)}
    assert not assign(np.full((3, 4), np.inf))[0].size
    costs = np.array([[1., 5.], [5., 1.]])
    i, j = assign(costs)
    assert costs[i, j].sum() == 2.


def test_constraints_must_hold_on_the_same_pair():
    v = {k: np.zeros(6) for k in ["fraction","broad","channel","river","ndmi","bsi"]}
    v["lcz"] = np.array([14,14,14,14,0,14])
    v["ndmi"][1] = .051
    v["bsi"][2] = .051
    v["river"][3] = 1.01
    v["fraction"][5] = .10
    v["bsi"][5] = .05
    low, high = np.array([0]), np.arange(1, 6)
    assert np.isfinite(admissible(v, low, high, "joint")).tolist() == [[False]*4+[True]]
    assert np.isfinite(admissible(v, low, high, "physical")).sum() == 3


def test_spatial_buffer_is_applied_to_all_test_centres():
    xy = np.array([[0,0], [4900,0], [5000,0], [5900,0], [6000,0], [8500,0]])
    tr, ts, nearest = partition(xy, 0, 1000)
    assert nearest == 1000 and not (tr & ts).any()
    assert tr.tolist() == [False,False,False,True,True,True]
    tr2, ts2, _ = partition(xy, 0, 2000)
    assert np.array_equal(ts, ts2) and not (tr2 & ~tr).any()


def test_reference_ignores_held_out_temperature_and_same_day_overlap():
    fit = np.array([True, True, False])
    t = np.array([[1.,3.,4.], [1.,3.,8.], [1.,3.,12.], [1.,3.,13.]])
    y, records = centred(t, list("aabc"), fit)
    assert y[-1] == 10
    t[:, -1] = 500.
    other, loc = centred(t, list("aabc"), fit)
    assert records == loc and np.array_equal(y[:2], other[:2])
    t[-1, :2] = np.nan
    assert np.isnan(centred(t, list("aabc"), fit)[0]).all()


def test_no_metric_imputation():
    with pytest.raises(ValueError):
        metrics(np.array([1., np.nan]), np.ones(2))
    assert metrics(np.ones(2), np.zeros(2))["r2"] is None


def test_scientific_files_and_years():
    m = json.loads((FOLDER/"manifest.json").read_text())
    assert m["training_years"] == [2023,2025] and m["test_year"] == 2026
    assert not any(m[k] for k in ("operational","suhi","independent_labels"))
    assert set(m["archives"]) == {"2023","2025","2026"}
    for info in (m, json.loads((FOLDER/"supplement.json").read_text())):
        for k, digest in info["outputs"].items():
            assert sha256((FOLDER/k).read_bytes()).hexdigest() == digest
    o = table("optical")
    assert o.groupby("year").cells.sum().eq(32946).all()
    assert (o.ndmi_ndbi_error <= 1e-6).all()
    assert (o.complete <= o[["sr","dw"]].min(axis=1)).all()


def test_matches_and_missing_comparisons():
    m, p = table("matching"), table("pairs")
    assert len(m) == 15 and not m.duplicated(["sector","rule"]).any()
    assert (p.pairs >= 5).all()
    assert m.loc[m.blocks == 0, "median_c"].isna().all()
    assert (m.spatial_support == ((m.blocks >= 10) & (m.regions >= 3) & (m.dates >= 5))).all()
    for row in m.itertuples():
        d = p[(p.sector == row.sector) & (p.rule == row.rule)]
        assert d.pairs.sum() == row.pair_events
        v = d.groupby(["block","date","pass_id"]).delta.median().groupby(level=[0,1]).median()
        b = v.groupby(level=0).agg(["size","median"])
        k = b[b["size"]>=3]
        assert len(k) == row.blocks
        if len(k):
            assert k["median"].median() == pytest.approx(row.median_c)


def test_recompute_mae_and_rmse_and_reference_gates():
    scores, regions = table("scores"), table("regions")
    assert len(scores) == 70
    pd.testing.assert_frame_equal(decisions(scores), table("screen"))
    for (width, model, feature), part in regions.groupby(["buffer","model","features"]):
        row = scores[(scores.buffer==width) & (scores.model==model) &
                     (scores.features==feature) & (scores.fold==-1)].iloc[0]
        assert len(part) == part.region.nunique()
        assert row.n == part.n.sum()
        assert row.mae == pytest.approx(np.average(part.mae, weights=part.n))
        assert row.rmse**2 == pytest.approx(np.average(part.rmse**2, weights=part.n))
    folds = table("partitions")
    assert (folds.nearest_m >= folds.buffer).all()
    assert folds[folds.year==2026].groupby("buffer").land.sum().eq(11739).all()
    centres = table("centres")
    assert centres.admitted.eq(centres.observed >= .30*centres.reference_cells).all()
    assert centres.reference_c.notna().eq(centres.admitted).all()
    assert table("shap").max_add_error.max() < 1e-4


def test_fixed_reference_matches_and_uses_identical_spatial_samples():
    x = table("fixed_reference")
    assert x.groupby("region").n.nunique().eq(1).all()
    a = x[(x.buffer==2000) & x.features.isin(["base","spectral","full"])]
    original = table("regions")
    b = original[(original.buffer==2000) & (original.model=="RF")]
    z = a.merge(b,on=["region","features","fold"],validate="1:1")
    assert len(z) == len(a) == len(b)
    np.testing.assert_allclose(z.mae_x,z.mae_y,atol=1e-8)
