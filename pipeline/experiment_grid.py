"""Transport Earth Engine images on a reproducible, aligned metric grid."""

from dataclasses import dataclass
from io import BytesIO
from math import ceil, floor

import ee
import numpy as np


@dataclass(frozen=True)
class Grid:
    crs: str
    scale: int
    west: int
    north: int
    width: int
    height: int

    @classmethod
    def from_bounds(cls, crs, scale, west, south, east, north):
        if scale <= 0:
            raise ValueError("Expected a positive scale.")
        left, top = floor(west / scale) * scale, ceil(north / scale) * scale
        width, height = ceil((east - left) / scale), ceil((top - south) / scale)
        if width <= 0 or height <= 0:
            raise ValueError("Expected a positive scale and non-empty grid.")
        return cls(crs, scale, left, top, width, height)

    @classmethod
    def over(cls, region, crs, scale):
        projection = ee.Projection(crs)
        ring = region.bounds(1, projection).coordinates().getInfo()[0]
        xs, ys = zip(*ring)
        return cls.from_bounds(crs, scale, min(xs), min(ys), max(xs), max(ys))

    @property
    def extent(self):
        return (
            self.west, self.west + self.width * self.scale,
            self.north - self.height * self.scale, self.north,
        )

    def window(self, row, col, height, width):
        return Grid(
            self.crs, self.scale, self.west + col * self.scale,
            self.north - row * self.scale, width, height,
        )

    def request(self):
        return {
            "dimensions": {"width": self.width, "height": self.height},
            "crsCode": self.crs,
            "affineTransform": {
                "scaleX": self.scale, "translateX": self.west, "shearX": 0,
                "scaleY": -self.scale, "translateY": self.north, "shearY": 0,
            },
        }


def read_raster(image, grid, tile_size=None):
    """Read a server-computed image. Interpret numeric bands with their support flags."""
    if tile_size is None:
        data = ee.data.computePixels({
            "expression": image,
            "fileFormat": "NUMPY_NDARRAY",
            "grid": grid.request(),
        })
        if isinstance(data, np.ndarray):
            return data
        return np.load(BytesIO(data), allow_pickle=False)

    result = None
    for row in range(0, grid.height, tile_size):
        for col in range(0, grid.width, tile_size):
            rows = min(tile_size, grid.height - row)
            cols = min(tile_size, grid.width - col)
            pixels = read_raster(image, grid.window(row, col, rows, cols))
            if result is None:
                result = np.empty((grid.height, grid.width), dtype=pixels.dtype)
            result[row:row + rows, col:col + cols] = pixels
    return result



def region_centres(region, grid):
    """Rasterize the Earth Engine sample using only cell centres in the region."""
    affine = [grid.scale, 0, grid.west, 0, -grid.scale, grid.north]
    projection = ee.Projection(grid.crs, affine)
    centres = ee.Image.pixelCoordinates(projection).sample(
        region=region, projection=projection, geometries=False
    )
    coordinates = centres.reduceColumns(ee.Reducer.toList(2), ["x", "y"]).get("list").getInfo()
    return centre_pixels(grid, coordinates)


def centre_pixels(grid, coordinates):
    included = np.zeros((grid.height, grid.width), dtype=bool)
    if coordinates:
        cols, rows = np.floor(coordinates).astype(np.intp).T
        if ((cols < 0) | (cols >= grid.width) | (rows < 0) | (rows >= grid.height)).any():
            raise ValueError("An Earth Engine centre falls outside the requested grid.")
        included[rows, cols] = True
    return included
