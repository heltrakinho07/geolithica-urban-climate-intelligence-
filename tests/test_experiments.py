import numpy as np
import pytest

from pipeline.experiment_grid import Grid, centre_pixels, read_raster
from pipeline.qa_sensitivity import metrics, paired_stats, summarize
from pipeline.rural_reference import candidate_blocks, expanded_benchmark


def test_grid_alignment_and_tiled_read(monkeypatch):
    grid = Grid.from_bounds("EPSG:32736", 100, 123, 137, 485, 397)
    assert grid.extent == (100, 500, 100, 400)

    def compute(params):
        spec = params["grid"]
        affine = spec["affineTransform"]
        dimensions = spec["dimensions"]
        rows, cols = np.indices((dimensions["height"], dimensions["width"]))
        result = np.zeros(rows.shape, dtype=[("px", "i4")])
        result["px"] = (affine["translateX"] // 100 + cols) + 10 * (
            affine["translateY"] // 100 - rows
        )
        return result

    monkeypatch.setattr("ee.data.computePixels", compute)
    assert np.array_equal(read_raster(object(), grid), read_raster(object(), grid, tile_size=2))


def test_grid_rejects_invalid_scale():
    with pytest.raises(ValueError, match="positive scale"):
        Grid.from_bounds("EPSG:32736", 0, 100, 100, 400, 400)


def test_coverage_uses_separate_denominators_and_excludes_missing_lst():
    count = np.array([0, 1, 2, 4, 4])
    lst = np.array([np.nan, 22, 25, 29, 17])
    uncertainty = np.array([np.nan, 2, 3, 4, 2])
    admin = np.array([True, True, True, True, False])
    land = np.array([True, True, True, False, False])
    stats = metrics(count, lst, uncertainty, admin, land, minimum=2)
    assert stats["admin_coverage_pct"] == 50
    assert stats["eligible_coverage_pct"] == pytest.approx(100 / 3)
    assert stats["lst_median_c"] == 25
    assert stats["observations_on_all_land"] == 3
    assert stats["observations_on_eligible_support"] == 2
    assert metrics(count, lst, uncertainty, admin, land, 3)["lst_mean_c"] is None


def test_paired_stats_operates_only_on_identical_valid_cells():
    left = np.array([100.0, 30.0, np.nan, 35.0])
    right = np.array([0.0, 32.0, 21.0, 39.0])
    paired = paired_stats(left, right, np.array([False, True, True, True]))
    assert paired["common_pixels"] == 2
    assert paired["left_median_c"] == 32.5
    assert paired["delta_median_c"] == -3.0
    assert summarize([10, 20, 30])["std"] == pytest.approx(np.sqrt(200 / 3))


def test_rural_caliper_and_minimum_area_of_candidate():
    values = np.linspace(0, 1, 101)
    bounds = expanded_benchmark(values, np.ones(101, dtype=bool), 0.1, lower_bound=0)
    assert bounds["min"] == 0
    assert bounds["max"] == pytest.approx(1.05)

    grid = Grid("EPSG:32736", 100, 0, 1000, 20, 10)
    matching = np.zeros((10, 20), dtype=bool)
    matching[:5, :] = True
    matching[4, 19] = False
    fields = ("elevation_m", "coast_km", "NDVI_recent", "NDMI_recent",
              "abs_delta_ndvi", "abs_delta_ndmi")
    data = {field: np.full(matching.shape, 1.0) for field in fields}
    blocks, candidates = candidate_blocks(data, matching, grid)
    assert candidates["qualified_pixels"].tolist() == [50]
    assert candidates["qualified_area_km2"].iloc[0] == pytest.approx(0.5)
    assert np.count_nonzero(blocks[:, :10]) == 50
    assert not blocks[:, 10:].any()



def test_region_centres_use_pixel_indices_and_leave_other_cells_outside():
    grid = Grid("EPSG:32736", 100, 400, 500, 4, 3)
    mask = centre_pixels(grid, [[0.5, 1.5], [3.5, 0.5]])
    assert np.argwhere(mask).tolist() == [[0, 3], [1, 0]]
    assert not centre_pixels(grid, []).any()
    with pytest.raises(ValueError, match="outside"):
        centre_pixels(grid, [[4.5, 1.5]])
