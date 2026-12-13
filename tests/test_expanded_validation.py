from dataclasses import asdict
import json

import numpy as np
import pytest

from pipeline.expanded_evidence import expansion, windows
from pipeline.expanded_validation import (
    align_passes, classify, meets_core, paired_support, run, within_30km,
)
from pipeline.experiment_grid import Grid
from pipeline.reference_validation import MARGINS
from pipeline.validation_grid import SCENARIOS, SECTORS


def test_sparse_tiles_reassemble_without_duplicates_or_grid_drift():
    active = np.zeros((11, 12), bool)
    active[2::2, 1::3] = True
    active[10, 11] = True
    field = np.arange(active.size).reshape(active.shape)
    visits = np.zeros(active.sum(), int)
    out = np.empty(active.sum(), int)
    for (y, x, h, w), idx, rr, cc in windows(active, 4):
        assert h <= 4 and w <= 4
        visits[idx] += 1
        out[idx] = field[y:y+h, x:x+w][rr, cc]
    np.testing.assert_array_equal(out, field[active])
    assert np.all(visits == 1)


def test_union_counts_each_candidate_once_and_checks_inventory(tmp_path):
    folder = tmp_path / "results/stage09/expansion"
    folder.mkdir(parents=True)
    grid = Grid("EPSG:32736", 100, 400000, 7100000, 2, 1)
    masks = {f"EXP_{s}_{q}_{b}": np.array([[b == 1, False]])
             for s in SECTORS for q in SCENARIOS for b in range(1, 5)}
    np.savez(folder / "expanded_candidate_grid.npz", **masks)
    manifest = folder / "expanded_manifest.json"
    for n in (1, 9):
        manifest.write_text(json.dumps({"grid": asdict(grid), "distinct_candidate_cells": n}))
        if n == 1:
            context, strata = expansion(tmp_path)
            assert context.active.sum() == 1 and len(strata) == 36
        else:
            with pytest.raises(ValueError, match="union"):
                expansion(tmp_path)


def test_pass_alignment_allows_extra_rows_but_not_changed_sensor_or_scene():
    a = {"pass_id": "A", "date": "2025-06-01", "scenes": ["one"]}
    b = {**a, "pass_id": "B"}
    rural = [b, {**a, "scenes": ["one", "two"]}]
    tiers = np.array([[1], [2]])
    assert align_passes([a, b], rural, tiers).tolist() == [[2], [1]]
    for invalid in ([{**a, "scenes": ["other"]}], [{**a, "pass_id": "C"}], [a, a]):
        with pytest.raises(ValueError):
            align_passes(invalid, rural, tiers)


def test_simultaneity_requires_same_pass_and_three_distinct_dates():
    urban = np.ones((4, 200), bool)
    urban[:, 100:] = False
    dates = np.array(["d1", "d1", "d2", "d3"])
    all_ok = np.ones(4, bool)
    good = paired_support(urban, dates, all_ok, 2)
    assert good["paired_dates"] == 3 and good["paired_passages"] == 4
    assert good["coverage_pct"] == 50 and good["reporting_gate"]
    assert not paired_support(urban, dates, all_ok, 1)["reporting_gate"]
    assert not paired_support(urban, dates, dates != "d3", 2)["reporting_gate"]
    urban[0] = False
    assert paired_support(urban, dates, np.arange(4) == 0, 2)["paired_dates"] == 0
    assert paired_support(urban[:, :0], dates, all_ok, 3)["coverage_pct"] is None


def test_core_rejects_small_or_insufficient_fraction():
    assert meets_core(25, 50)
    assert not meets_core(24, 24)
    assert not meets_core(25, 51)


def test_only_nearest_sector_eligible_and_ties_remain_unassigned():
    n = 100
    groups = np.repeat(np.arange(4), 25)
    profile = {k: np.ones(100) for k in MARGINS}
    profile["wc21"] = np.full(100, 10)
    distance = {k: np.full(n, i+1) for i, k in enumerate(SECTORS)}
    distance["SOUTH"][25:50] = 1
    data = {**profile, "built_km": np.ones(n)}
    history = {"stable": np.ones(n, bool), "dw_built": np.zeros(n, bool),
               "optical_ok": np.ones(n, bool), "s2_ok": np.ones(n, bool),
               "dw_ok": np.ones(n, bool), "ndmi_s2": np.ones(n)}
    history["invalid_composite"] = np.zeros(n, bool)
    native = np.full(n, 4)
    native[50] = 3
    data["elevation_m"] = np.where(groups == 3, 100, 1)
    table, sets = classify(groups, distance, {k: profile for k in SECTORS},
                           data, history, native, 4)
    assert table.decision.tolist() == ["provisional_match"] + ["excluded"] * 3
    assert table.reasons.tolist()[1:] == ["equidistant_sectors", "small_fixed_core",
                                        "outside_elevation_m"]
    assert sets["NORTH"].sum() == 25
    assert not sets["SOUTH"].any() and not sets["ISLAND"].any()


def test_distance_sensitivity_removes_entire_boundary_core():
    groups = np.array([1, 1, 2, 2])
    outer = np.array([False, True, False, False])
    masks = {"NORTH": np.ones(4, bool)}
    strata = {"EXP_NORTH_A_1": ~outer, "EXP_NORTH_A_4": outer}
    near = within_30km(strata, groups, masks)
    assert near["NORTH"].tolist() == [False, False, True, True]
    assert masks["NORTH"].all()
    with pytest.raises(ValueError, match="distances"):
        within_30km({**strata, "EXP_NORTH_B_3": outer}, groups, masks)


def test_prior_output_is_never_overwritten(tmp_path):
    out = tmp_path / "results/stage10b"
    out.mkdir(parents=True)
    (out / "prior").write_text("preserve")
    with pytest.raises(FileExistsError):
        run(tmp_path)
    assert (out / "prior").read_text() == "preserve"
    with pytest.raises(ValueError):
        run(tmp_path, "../stage09")


def test_invalid_supported_indices_veto_cells_without_replacing_values():
    from pipeline.expanded_validation import optical_screen
    data = {"wc20": np.full(4, 10), "wc21": np.full(4, 10),
            "historical_water": np.zeros(4), "elevation_ok": np.ones(4)}
    for y in range(2015, 2027):
        data.update({f"ln{y}": np.full(4, 3), f"dw_n{y}": np.full(4, 5),
                     f"dw_built{y}": np.zeros(4), f"ndmi{y}": np.full(4, .1),
                     f"ndvi{y}": np.full(4, .4)})
    for y in (2025, 2026):
        data.update({f"s2_n{y}": np.full(4, 4), f"s2_ndvi{y}": np.full(4, .5),
                     f"s2_ndmi{y}": np.full(4, .1)})
    data["ndvi2018"] = np.array([1.2, np.nan, .4, np.nan])
    data["ln2018"][-1] = 0
    data["s2_ndmi2026"][2] = -1.1
    result = optical_screen(data)
    assert result["invalid_composite"].tolist() == [True, True, True, False]
    assert result["stable"].tolist() == [False, False, False, True]
    assert data["ndvi2018"][0] == 1.2


def test_review_rejects_approval_or_changed_files(tmp_path):
    from pipeline.expanded_review import verify
    meta = {"approved": True, "suhi_computed": False, "outputs_sha256": {"data.csv": "old"}}
    manifest = tmp_path / "expanded_validation_manifest.json"
    manifest.write_text(json.dumps(meta))
    with pytest.raises(ValueError, match="approval"):
        verify(tmp_path)
    meta["approved"] = False
    manifest.write_text(json.dumps(meta))
    (tmp_path / "data.csv").write_text("changed")
    with pytest.raises(ValueError, match="Changed"):
        verify(tmp_path)


def test_neighbouring_blocks_form_one_cluster_even_on_diagonals():
    from pipeline.expanded_validation import contiguous_blocks
    assert list(contiguous_blocks([10001, 20002, 30002, 10005])) == [
        [10001, 20002, 30002], [10005]
    ]
    assert list(contiguous_blocks([])) == []

def test_recorded_stage10b_products_remain_consistent():
    from pathlib import Path
    from pipeline.expanded_review import verify
    path = Path(__file__).resolve().parents[1] / "docs/resultados-2025/stage10b"
    manifest, blocks, paired, near = verify(path)
    assert manifest["distinct_cells"] == 114047
    assert manifest["matched_cells"] == {"NORTH": 0, "SOUTH": 266, "ISLAND": 0}
    assert (blocks.decision == "provisional_match").sum() == 7
    selection = ((paired.sector == "SOUTH") & (paired.year == 2025)
                 & (paired.scenario == "PRIMARY") & (paired.variant == "DW2025_10")
                 & (paired.season == "cool"))
    assert paired.loc[selection, "paired_dates"].item() == 7
    assert paired.loc[selection, "supported_cells"].item() == 2433
    assert near.loc[selection, "rural_cells"].item() == 96
    assert not near.reporting_gate.any()
