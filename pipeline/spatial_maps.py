"""Stage 12D. Observed support only, 5 km design, no interpolation."""
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin

BANDS = ("relative_LST", "OLS", "SLX500", "error_OLS", "error_SLX500", "gain_absolute_error")


def export(dest, c, d):
    g = c.grid
    for year, part in d[d.width == 5000].groupby("year"):
        r = ((g.north - part.y.to_numpy()) // g.scale).astype(int)
        col = ((part.x.to_numpy() - g.west) // g.scale).astype(int)
        assert (part.x == g.west + (col + .5) * g.scale).all()
        assert (part.y == g.north - (r + .5) * g.scale).all()
        assert c.land[r, col].all() and (c.district[r, col] == part.district).all()
        e0, e1 = part.OLS - part.target, part.SLX500 - part.target
        data = np.full((6, g.height, g.width), -9999, dtype="float32")
        data[:, r, col] = np.array([part.target, part.OLS, part.SLX500, e0, e1, abs(e0)-abs(e1)])
        path = dest / f"relative_{year}.tif"
        with rasterio.open(path, "w", driver="GTiff", width=g.width, height=g.height,
                           count=6, dtype="float32", nodata=-9999, compress="deflate",
                           crs=g.crs, transform=from_origin(g.west, g.north, g.scale, g.scale)) as dst:
            dst.write(data)
            dst.descriptions = BANDS
            dst.update_tags(unit="degC", season="JJA", reference="training land per split and overpass")
        with rasterio.open(path) as src:
            assert (src.read_masks(1)>0).sum() == len(part)
            np.testing.assert_array_equal(src.read(), data)
