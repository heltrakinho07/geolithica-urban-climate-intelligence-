import json

import numpy as np
import pytest

from pipeline.reference_validation import environmental_metrics, historical_screen
from pipeline.suhi_pilot import admitted_rural_means, load_approval, paired_cluster_bootstrap
from pipeline.temporal_validation import compare_bins, gap_reasons
from pipeline.thermal_passages import (
    CLEAR, EMISSIVITY, FOOTPRINT, L2SP, NATIVE, STRUCTURAL, Period, group_passages,
)
from pipeline.validation_grid import TIERS


def test_overlapping_rows_are_one_passage_only():
    def row(raw_id, path, wrs_row, sensor="LANDSAT_8", level="L2SP"):
        return {
            "SPACECRAFT_ID": sensor, "date_utc": "2015-01-22T08:00:00+00:00",
            "WRS_PATH": path, "WRS_ROW": wrs_row, "LANDSAT_PRODUCT_ID": raw_id,
            "system:time_start": wrs_row, "PROCESSING_LEVEL": level,
        }

    groups = group_passages([
        row("one", 166, 77), row("two", 166, 78, level="L2SR"),
        row("three", 167, 77), row("four", 166, 77, sensor="LANDSAT_9"),
    ])
    assert len(groups) == 3
    duplicate = next(group for group in groups if len(group["scenes"]) == 2)
    assert duplicate["rows"] == [77, 78]
    assert duplicate["l2sp_scenes"] == 1


def test_gap_attribution_separates_coverage_cloud_and_emissivity():
    full = FOOTPRINT | L2SP | EMISSIVITY | NATIVE | CLEAR | STRUCTURAL
    flags = np.tile([0, FOOTPRINT, FOOTPRINT | L2SP | CLEAR,
                     FOOTPRINT | L2SP | EMISSIVITY,
                     FOOTPRINT | L2SP | EMISSIVITY | NATIVE,
                     full, full], (3, 1))
    valid = np.tile([False] * 6 + [True], (3, 1))
    assert gap_reasons(flags, valid).tolist() == [1, 2, 3, 4, 5, 7, 0]


def test_calendar_comparison_requires_three_matched_bins_per_cell():
    def example(year, offsets, temps):
        from datetime import date, timedelta

        dates = [{"date": (date(year, 1, 1) + timedelta(days=d)).isoformat()} for d in offsets]
        layers = np.array(temps, dtype=float)
        tier = np.where(np.isfinite(layers), TIERS["PRIMARY"], 0)
        return Period(year, "warm", [], dates, tier, np.zeros(layers.shape), layers)

    left = example(2018, [1, 17, 35], [[30, 25], [31, 26], [32, 27]])
    right = example(2025, [2, 21, 42, 53], [[28, 19], [28, 20], [28, np.nan], [99, 23]])
    delta, count = compare_bins(left, right, left.valid("PRIMARY"), right.valid("PRIMARY"))
    assert count.tolist() == [3, 2]
    assert delta.tolist()[0] == 3
    assert np.isnan(delta[1])


def test_historical_screen_rejects_detected_building_and_weak_coverage():
    data = {"wc20": np.array([10, 10, 10]), "wc21": np.array([10, 10, 10]),
            "elevation_ok": np.ones(3), "historical_water": np.zeros(3)}
    for year in range(2015, 2027):
        data[f"ln{year}"] = np.array([3, 3, 3 if year >= 2021 else 0])
        data[f"dw_n{year}"] = np.array([4, 4, 4])
        data[f"dw_built{year}"] = np.array([0, year == 2018, 0])
        data[f"ndvi{year}"] = np.array([.3, .3, .3])
        data[f"ndmi{year}"] = np.array([.1, .1, .1])
    for year in (2025, 2026):
        data[f"s2_n{year}"] = np.array([6, 6, 6])
        data[f"s2_ndmi{year}"] = np.array([.1, .1, .1])
        data[f"s2_ndvi{year}"] = np.array([.3, .3, .3])
    outcome = historical_screen(data)
    assert outcome["stable"].tolist() == [True, False, False]


def test_environmental_scoring_has_no_temperature_input_and_respects_sector():
    field = np.ones(112)
    domains = np.arange(112)
    values = {name: field for name in ("elevation_m", "slope_deg", "coast_km", "river_km", "ndmi_s2")}
    classification = np.full(112, 10)
    candidate, sector = domains >= 100, domains < 100
    assert environmental_metrics(values, classification, sector, candidate, True, True)[0]
    decision = environmental_metrics(values, classification, sector, candidate, False, True)
    assert not decision[0] and "outside_nearest_sector" in decision[2]


def test_suhi_requires_a_signed_mask_approval(tmp_path):
    with pytest.raises(PermissionError):
        load_approval(tmp_path)
    approval = tmp_path / "rural_reference_approval.json"
    approval.write_text(json.dumps({"approved": True, "approved_by": "Reviewer",
                                    "approved_on": "2026-12-12",
                                    "reference_ids": ["REF_GLOBAL"], "primary_reference": "REF_GLOBAL",
                                    "fixed_mask_sha256": "wrong"}), encoding="utf-8")
    (tmp_path / "rural_reference_fixed_masks.geojson").write_text("test", encoding="utf-8")
    with pytest.raises(PermissionError, match="não corresponde"):
        load_approval(tmp_path)


def test_suhi_uses_only_simultaneous_valid_rural_pixels_and_blocks():
    lst = np.array([[32, 32, 26, 26], [33, 33, 27, 27], [34, 34, 28, 28]], dtype=float)
    rural = np.array([False, False, True, True])
    lst_with_gap = lst.copy()
    lst_with_gap[0, 2] = np.nan
    mean, count, ok = admitted_rural_means(
        lst_with_gap, np.isfinite(lst_with_gap), rural, min_cells=2, min_fraction=.5,
    )
    assert count.tolist() == [1, 2, 2]
    assert ok.tolist() == [False, True, True]
    assert np.isnan(mean[0]) and mean[1] == 27
    estimate = paired_cluster_bootstrap(
        lst, np.isfinite(lst), ~rural, rural, np.ones(3, dtype=bool), np.arange(4), draws=30
    )
    assert estimate == {"bootstrap_draws_used": 30, "ci_p025_c": 6, "ci_p975_c": 6}
