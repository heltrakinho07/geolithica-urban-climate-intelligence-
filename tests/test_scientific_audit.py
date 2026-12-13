import numpy as np
import pytest

from pipeline.coastal_exposure import coastal_component, distance_km
from pipeline.experiment_grid import Grid
from pipeline.reference_stress import shifted_groups, potential_matches, summarize
from pipeline.scientific_audit import date_counts, joint_support, run


def test_ocean_connection_is_distinct_from_inland_water_and_mangroves():
    a = np.zeros((10, 12), int)
    a[:, 10:] = 80
    a[4, 9] = 95
    a[4, 6:9] = 80
    a[:, :4] = 80
    water = coastal_component(a)
    assert water.sum() == 20
    assert coastal_component(a, True).sum() == 24
    with pytest.raises(ValueError, match="eastern"):
        coastal_component(a[:, :6])


def test_proxy_distances_require_aligned_interior_points():
    component = np.zeros((10, 12), bool)
    component[:, 7:] = True
    grid = Grid("EPSG:32736", 20, 0, 200, 12, 10)
    assert distance_km(component, np.array([[110, 90], [170, 90]]), grid).tolist() == [.04, 0.]
    with pytest.raises(ValueError, match="Unaligned"):
        distance_km(component, np.array([[111, 90]]), grid)
    with pytest.raises(ValueError, match="outside"):
        distance_km(component, np.array([[10, 90]]), grid)


def test_disjoint_ranges_and_direction_of_standardized_difference():
    s = summarize([1, 2, 3], [4, 5, 6])
    assert s["range_gap"] == 1 and s["urban_in_rural_range_pct"] == 0
    assert s["standardized_mean_difference"] == -3
    with pytest.raises(ValueError):
        summarize([np.nan, 2], [3, 4])


def test_coincidence_requires_one_point_satisfying_every_dimension():
    a = np.array([[0, 0], [2, 11], [2, 11]])
    b = np.array([[0, 21], [3, 1]])
    assert potential_matches(a, b, [1, 10]).tolist() == [False, True, True]
    with pytest.raises(ValueError):
        potential_matches(a, b, [0, 1])


def test_grid_translation_does_not_move_centres():
    xy = np.array([[450, 550], [550, 550], [950, 550]])
    assert shifted_groups(xy, 0, 0).tolist() == [0, 0, 0]
    assert shifted_groups(xy, 500, 500).tolist() == [-1, 0, 0]


def test_environmental_support_requires_two_groups_in_one_pass_not_two_paths():
    names = ("coast_km", "wc20_80", "wc21_80", "wc21_80_95", "elevation_m", "slope_deg", "river_km")
    fields = {name: np.ones(2) for name in names}
    dates = np.array(["1", "1", "2", "3"])
    u = np.ones((4, 2), bool)
    r = np.array([[1, 0], [0, 1], [1, 1], [1, 1]], bool)
    result = joint_support(fields, fields, np.ones(2, bool), u, r, dates, np.array([4, 8]))
    assert date_counts(u, dates).tolist() == [3, 3]
    assert all(row["cells"] == (2 if row["min_clusters"] == 1 else 0) for row in result)


def test_audit_refuses_replacing_an_existing_result(tmp_path):
    (tmp_path / "results/stage11a").mkdir(parents=True)
    with pytest.raises(FileExistsError):
        run(tmp_path)
    with pytest.raises(ValueError):
        run(tmp_path, "../stage10b")


def test_review_manifest_and_empirical_support():
    from pathlib import Path
    import pandas as pd
    from pipeline.expanded_evidence import read_json
    from pipeline.reference_validation import sha
    folder = Path(__file__).resolve().parents[1] / "docs/resultados-2025/stage11a"
    meta = read_json(folder / "audit_manifest.json")
    assert meta["approved"] is False and meta["suhi_computed"] is False
    assert len(meta["outputs_sha256"]) == 10
    for name, digest in meta["outputs_sha256"].items():
        assert sha(folder / name) == digest
    df = pd.read_csv(folder / "joint_support.csv")
    by_group = df.pivot(index=["water", "water_km"], columns="min_clusters", values="cells")
    assert (by_group[2] <= by_group[1]).all()
    assert (by_group[1] <= 2433).all()
    assert by_group.loc[("coast_km", 3), 1] == 160
    assert by_group.loc[("wc21_80", 1), 2] == 201
    grid = pd.read_csv(folder / "grid_sensitivity.csv")
    south = grid[(grid.sector == "SOUTH") & (grid.coast_margin_km == 3)]
    assert sorted(south.cells) == [266, 314, 334, 354]
