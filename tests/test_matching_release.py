"""Offline scientific and integrity checks of the published 11B tables."""
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from pipeline.check_matching import exhaustive
from pipeline.matching_evaluation import validate
from pipeline.matching_pairs import pair_masks

ROOT = Path(__file__).resolve().parents[1]/"docs/resultados-2025/stage11b"
DESIGN = ROOT/"design"
SECTORS = ["NORTH", "SOUTH", "ISLAND"]


def load(path):
    return json.loads(path.read_text(encoding="utf8"))


def test_published_design_is_bound_to_the_evaluation():
    m = load(ROOT/"manifest.json")
    assert not m["suhi_computed"] and not m["approved"]
    design = load(DESIGN/"design.json")
    assert design["holdout_thermal_year"] == 2024 and not design["approved"]
    assert design["limits"] == m["limits"]
    assert m["design_sha256"] == sha256((DESIGN/"design.json").read_bytes()).hexdigest()
    for folder, info in ((DESIGN, design), (ROOT, m)):
        for name, digest in info["outputs"].items():
            assert sha256((folder/name).read_bytes()).hexdigest() == digest
    for source in [m["post_hoc_native"], *m["holdout"].values()]:
        assert source["design"] == m["design_sha256"]


def test_all_scenarios_and_decisions():
    f = pd.read_csv(ROOT/"feasibility.csv")
    validate(f)
    keys = ["sector", "design", "season", "scenario", "min_urban_pct"]
    assert set(map(tuple, f[keys].values)) == set(product(
        SECTORS, ["main", "tight", "no_density"], ["warm", "cool"], ["PRIMARY", "A", "B"], [5, 50]))
    np.testing.assert_allclose(f.two_pct, 100*f.two_3dates/f.urban_cells)
    assert not ((f.two_pct >= 50) & (f.two_3dates >= 100)).any()
    assert not f.status.eq("eligible_for_review_only").any()
    f.loc[0, "two_3dates"] = f.loc[0, "urban_cells"] + 1
    with pytest.raises(ValueError):
        validate(f)


def test_passage_and_day_counts():
    m = load(ROOT/"manifest.json")
    p = pd.read_csv(ROOT/"passages.csv")
    f = pd.read_csv(ROOT/"feasibility.csv")
    for season, data in m["holdout"].items():
        passes = data["passes"]
        assert len(passes) == len({(a["sensor"], a["path"], a["date"]) for a in passes})
        ids = [i for a in passes for i in a["scenes"]]
        assert len(ids) == len(set(ids))
        assert sorted(i for i in ids if "_L2SP_" in i) == m["post_hoc_native"]["ids"][season]
    for row in f[(f.design == "main") & (f.min_urban_pct == 5)].itertuples():
        t = p[(p.scenario == row.scenario) & (p.sector == row.sector) & (p.season == row.season)]
        dates = {a["pass_id"]: a["date"] for a in m["holdout"][row.season]["passes"]}
        assert len(t) == len(dates) and t.pass_id.is_unique
        assert t.pass_id.map(dates).eq(t.date).all()
        allowed = (t.urban_valid*20 >= row.urban_cells) & (t.rural_valid >= max(100, row.rural_cells/2))
        assert t.paired.eq(allowed).all()
        assert t.loc[allowed, "date"].nunique() == row.paired_dates
        assert (t.two_partners <= t.one_partner).all() and (t.one_partner <= t.urban_valid).all()


def test_masks_and_post_hoc_bounds():
    f = pd.read_csv(ROOT/"feasibility.csv")
    b = pd.read_csv(ROOT/"support_ceiling.csv").set_index(["season", "domain"])
    n = pd.read_csv(ROOT/"native_availability.csv")
    with np.load(DESIGN/"fixed_masks.npz") as masks, np.load(ROOT/"supported_indices.npz") as ok:
        for row in f[(f.design == "main") & (f.min_urban_pct == 5) & (f.scenario == "PRIMARY")].itertuples():
            key = row.sector
            urban, fixed = masks[key+"_urban"], masks[key+"_fixed"]
            assert not (urban & fixed).any() and not (fixed & ~masks[key+"_stable"]).any()
            assert urban.sum() == row.urban_cells and fixed.sum() == row.rural_cells
            ids = ok[key+"_"+row.season]
            assert len(ids) == len(np.unique(ids)) == row.two_3dates
            assert np.isin(ids, np.flatnonzero(urban)).all()
            if key == "SOUTH":
                limits = b.loc[row.season].cells
                assert row.two_3dates == limits.two_observed <= limits.two_native <= limits.one_native
                assert row.one_3dates <= limits.one_native <= row.potential_one
    south = n[n.domain == "SOUTH_fixed"]
    assert (south.sp == south.cells).all()
    assert (south.temp == south.both).all() and (south.emis == south.both).all()
    assert (south.cells - south.temp == south.no_aster_and_no_emis).all()


def test_single_constraint_diagnostics():
    d = pd.read_csv(ROOT/"sector_attrition.csv").set_index("sector")
    s = pd.read_csv(DESIGN/"selection.csv").set_index("sector")
    assert d.all_limits.eq(s.environmental).all()
    assert d.filter(regex="^without_").ge(d.all_limits, axis=0).all().all()
    assert d.loc["NORTH", "without_ocean_side"] == 3044
    assert d.loc["ISLAND", "without_river"] == 4217


def test_exhaustive_algorithm_matches_spatial_shortcuts():
    rng = np.random.default_rng(1124)
    xy = rng.integers(0, 22, size=(60, 2))*100
    far = ((xy[:, None] - xy)**2).sum(axis=2) >= 2000**2
    for rate in [0, .05, .2, .7, 1]:
        edges = rng.random((200, len(xy))) < rate
        valid = rng.random(len(xy)) >= .2
        adj = [np.flatnonzero(row) for row in edges]
        np.testing.assert_array_equal(exhaustive(edges, far, valid), pair_masks(adj, xy, valid))
