from hashlib import sha256
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pipeline.urban_contrasts import (by_block, classify, daily_blocks, day_support,
                                      differences, strata, summarize)
from pipeline.urban_sample import sample

HERE = Path(__file__).resolve().parents[1]/"docs/resultados-2025/stage12a"


def test_cut_points_and_missing_support():
    labels = classify(np.array([0., .1, .5, -9999]), np.array([.90, .95, 1., .89]),
                      [.10, .50], ["sparse", "mixed", "dense"])
    assert labels.tolist() == ["sparse", "mixed", "dense", "unknown"]
    with pytest.raises(ValueError):
        classify(np.array([np.nan]), np.ones(1), [.5], ["a", "b"])


def test_no_duplicate_dates_or_cross_pass_pairs():
    valid = np.ones((3, 10), bool)
    valid[0, 5:] = False
    valid[1, :5] = False
    assert (day_support(valid, ["d", "d", "e"]) == 2).all()
    group, side = np.zeros(10), np.repeat([0, 1], 5)
    for v in valid[:2]:
        assert differences(30-side, group, side, v).empty
    assert differences(30-side, group, side, valid[2]).delta.item() == 1
    assert differences(30-side, side, side, valid[2]).empty
    with pytest.raises(ValueError):
        day_support(valid, ["d"])


def test_exact_block_elevation_and_coastal_strata():
    x = np.array([1050, 1950, 2050, 1050, 1050])
    _, k = strata(x, x, np.array([19, 1, 1, 20, 19]), np.array([1, 1, 1, 1, 2]), 0)
    assert k[0] == k[1] and len(set(k)) == 4
    blocks, _ = strata(x, x, x, x, 1000)
    assert len(set(blocks)) == 1


def test_weighting_and_fragile_support():
    d = pd.DataFrame({"block": [1]*6, "date": list("aaaabc"), "pass_id": list("xxxyzt"),
                      "delta": [0., 0., 8., 8., 5., 6.]})
    days = daily_blocks(d)
    assert days.delta.tolist() == [4., 5., 6.]
    assert by_block(days)["median"].item() == 5.
    summary = summarize(days, 0, [(100, 100), (100, 100)])
    assert not summary["screen"] and summary["drop_day_lost"] == 3
    assert summary["drop_day_min"] is None and summary["drop_block_min"] is None
    assert summarize(days.iloc[:2], 0, [(100, 100)]*2)["delta"] is None


def test_screen_minima_and_spatial_concentration():
    days = pd.DataFrame([(b*10000+3500, d, .5) for b in range(200, 210) for d in range(5)],
                        columns=["block", "date", "delta"])
    assert summarize(days, 0, [(200, 100)]*2)["screen"]
    assert not summarize(days, 0, [(201, 100)]*2)["screen"]
    assert not summarize(days[days.date != 1], 0, [(200, 100)]*2)["screen"]


def test_published_hashes_and_scope():
    manifest = json.loads((HERE/"manifest.json").read_text())
    supplement = json.loads((HERE/"supplement.json").read_text())
    assert not manifest["suhi"] and not manifest["model_trained"]
    assert len(manifest["archive"]) == 12
    assert sha256((HERE/"manifest.json").read_bytes()).hexdigest() == supplement["manifest"]
    for meta in (manifest, supplement):
        for name, digest in meta["outputs"].items():
            assert sha256((HERE/name).read_bytes()).hexdigest() == digest


def test_coverage_conservation_and_nested_qa():
    c = pd.read_csv(HERE/"coverage.csv")
    assert (c.supported.between(0, c.target)).all()
    np.testing.assert_allclose(c.pct, 100*c.supported/c.target, atol=1e-6)
    totals = c.groupby(["year", "season", "domain", "qa"])[["target", "supported"]].sum()
    assert totals.target.eq(32946).all()
    assert totals.groupby(["year", "season", "qa"]).supported.nunique().eq(1).all()
    assert totals.loc[("2025", "cool", "sector", "PRIMARY"), "supported"] == 22699
    wide = c.fillna("-").pivot(index=["domain", "sector", "coast", "district", "lcz", "built",
                                         "ndvi", "season", "year"], columns="qa", values="supported")
    assert (wide.PRIMARY <= wide.A).all() and (wide.A <= wide.B).all()
    assert pd.read_csv(HERE/"composition.csv").cells.sum() == 32946


def test_rebuild_published_contrasts_from_strata():
    d = pd.read_csv(HERE/"strata.csv")
    s = pd.read_csv(HERE/"contrasts.csv")
    keys = ["year", "season", "qa", "shift", "sector", "feature"]
    assert len(s) == 144 and not s.duplicated(keys).any()
    assert (d[["size_a", "size_b"]] >= 5).all().all()
    np.testing.assert_allclose(d.median_a-d.median_b, d.delta, atol=1e-5)
    reconstructed = {}
    for key, group in d.groupby(keys):
        blocks = by_block(daily_blocks(group))
        if len(blocks):
            reconstructed[key] = blocks["median"].median()
    expected = s.set_index(keys).delta.dropna()
    assert set(expected.index) == set(reconstructed)
    np.testing.assert_allclose(expected.values, [reconstructed[k] for k in expected.index], atol=1e-5)
    assert s.loc[s.blocks == 0, "delta"].isna().all()


def test_review_sample_is_blinded_and_reproducible():
    d = pd.DataFrame({"sector": ["X"]*5, "built": list("aabbb"), "x": range(5), "y": range(5)})
    a, k = sample(d, 2)
    assert a.equals(sample(d, 2)[0]) and len(k) == 4
    blank = pd.read_csv(HERE/"review_sample.csv")
    key = pd.read_csv(HERE/"sampling_key.csv")
    assert len(blank) == blank.id.nunique() == 270
    assert "built" not in blank and blank.built_subcells.isna().all()
    assert not blank.duplicated(["x", "y"]).any() and blank.id.equals(key.id)
    assert key.groupby(["sector", "built"]).size().eq(30).all()
    np.testing.assert_allclose(key.probability, key.sampled/key.population)
    assert np.isclose((1/key.probability).sum(), 32946)
