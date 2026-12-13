from pathlib import Path

import numpy as np
import pytest

from pipeline.matching_domain import LIMITS, ORBITS, eligible_neighbours, radar_screen
from pipeline.matching_freeze import freeze, local_core


def test_eligibility_needs_same_broad_side_and_both_elevations():
    fields = {k: np.zeros(5) for k in LIMITS}
    fields["ocean_side"][1] = 1
    fields["srtm"][2] = 11
    fields["copernicus"][3] = 11
    for k in ("channel", "broad"):
        fields[k][4] = 2
    target = np.arange(5) == 0
    selected = eligible_neighbours(fields, target, ~target)
    assert selected.tolist() == [False, False, False, False, True]
    assert not eligible_neighbours(fields, ~target & target, ~target).any()


def test_radar_requirements_are_per_orbit_not_pooled():
    data = {}
    for orbit in ORBITS:
        for s in ("warm", "cool"):
            k = f"sar_{orbit}_{s}_"
            data[k+"n"] = np.array([3, 7, 3 if (s == "warm") == (orbit == 6) else 0])
            data[k+"vv"] = np.array([-18., -11., -14.])
            data[k+"dark"] = np.array([2, 2, 0])
    result = radar_screen(data)
    assert result["observed"].tolist() == [True, True, False]
    assert result["alert"].tolist() == [True, False, False]
    assert np.isnan(result["vv_delta"][2])
    data["sar_6_warm_dark"][0] = 4
    with pytest.raises(ValueError):
        radar_screen(data)


def test_centred_neighbourhood_does_not_depend_on_block_origin():
    source = np.zeros((30, 30), bool)
    source[7:17, 7:17] = True
    stable = source.copy()
    stable[8:12, 10] = False
    initial = local_core(source, stable)
    assert initial.any() and not initial[9, 10]
    assert np.array_equal(np.roll(initial, 5, axis=0),
                          local_core(np.roll(source, 5, axis=0), np.roll(stable, 5, axis=0)))
    with pytest.raises(ValueError):
        local_core(stable, source)


def test_neighbourhood_enforces_25_and_half():
    source = np.ones((15, 15), bool)
    stable = np.zeros_like(source)
    stable[5:10, 5:10] = True
    assert not local_core(source, stable)[7, 7]
    assert local_core(stable, stable)[7, 7]
    stable[7, 6] = False
    assert not local_core(stable, stable).any()


def test_design_is_not_overwritten(tmp_path):
    (tmp_path/"results/stage11b_design").mkdir(parents=True)
    with pytest.raises(FileExistsError):
        freeze(tmp_path)


def test_diameter_is_exact_and_does_not_confuse_bbox_with_separation():
    from pipeline.matching_pairs import separated
    assert separated(np.array([[0, 0], [1200, 1600]]))
    assert not separated(np.array([[0, 800], [1600, 800], [800, 0], [800, 1600]]))
    assert not separated(np.empty((0, 2)))


def test_no_cross_pass_partner_pooling_or_duplicate_dates():
    from pipeline.matching_pairs import feasibility
    urban = np.ones((4, 100), bool)
    rural = np.ones((4, 200), bool)
    rural[0, 100:] = False
    rural[1, :100] = False
    xy = np.zeros((200, 2))
    xy[100:, 0] = 2000
    neighbours = [[0, 100]] * 100
    dates = np.array(["a", "a", "b", "c"])
    result, _, _ = feasibility(urban, rural, dates, neighbours, xy, .05)
    assert (result["paired_dates"], result["plain_3dates"], result["one_3dates"]) == (3, 100, 100)
    assert result["two_3dates"] == 0
    rural[0, 100] = True
    result, _, _ = feasibility(urban, rural, dates, neighbours, xy, .05)
    assert result["two_3dates"] == 100 and result["delete_date_min"] == 0


def test_empty_set_is_distinct_from_cloud_failure():
    from pipeline.matching_pairs import feasibility
    urban = np.ones((3, 120), bool)
    result, _, _ = feasibility(urban, np.zeros((3, 0), bool), np.arange(3),
                               [[] for _ in range(120)], np.empty((0, 2)), .05)
    assert result["status"] == "insufficient_domain"
    assert result["urban_only_3dates"] == 120 and result["paired_dates"] == 0
