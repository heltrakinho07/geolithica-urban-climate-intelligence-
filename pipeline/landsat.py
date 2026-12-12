"""Shared Landsat 8/9 preparation for seasonal exports and quality diagnostics."""

import ee

from pipeline.common import SEASONS


LANDSAT_8 = "LANDSAT/LC08/C02/T1_L2"
LANDSAT_9 = "LANDSAT/LC09/C02/T1_L2"
LANDSAT_PROPERTIES = ("system:time_start", "SPACECRAFT_ID", "LANDSAT_PRODUCT_ID")
# USGS Landsat 8 and 9 Collection 2 Tier 1 Level 2 Earth Engine catalogs.
LST_SCALE, LST_OFFSET_K = 0.00341802, 149.0
QA_SCALE_K, CDIST_SCALE_KM = 0.01, 0.01
SR_SCALE, SR_OFFSET = 0.0000275, -0.2
KELVIN_TO_CELSIUS = 273.15
BASELINE_QA_K, BASELINE_CDIST_KM = 3, 1.0


def seasonal_scenes(aoi, year, season, landsat8_only=False):
    start, end = SEASONS[season]
    return landsat_scenes(
        aoi,
        ee.Date.fromYMD(year, start, 1),
        ee.Date.fromYMD(year, end, 1),
        landsat8_only,
    )


def landsat_scenes(aoi, start, end, landsat8_only=False):
    scenes = ee.ImageCollection(LANDSAT_8)
    if not landsat8_only:
        scenes = scenes.merge(ee.ImageCollection(LANDSAT_9))
    return scenes.filterBounds(aoi).filterDate(start, end)


def surface_temperature_scenes(scenes):
    return scenes.filter(ee.Filter.eq("PROCESSING_LEVEL", "L2SP"))


def spectral_indices(image):
    reflectance = (
        image.select(["SR_B3", "SR_B4", "SR_B5", "SR_B6"], ["G", "R", "N", "S"])
        .multiply(SR_SCALE)
        .add(SR_OFFSET)
    )

    def index(a, b, name):
        first, second = reflectance.select(a), reflectance.select(b)
        denominator = first.add(second)
        return first.subtract(second).divide(denominator).updateMask(
            denominator.gt(1e-6)
        ).rename(name)

    return ee.Image.cat([
        index("N", "R", "NDVI"),
        index("S", "N", "NDBI"),
        index("G", "N", "NDWI"),
    ])


def native_uncertainty(image):
    return image.select("ST_QA").multiply(QA_SCALE_K).rename("LST_QA").updateMask(
        image.select("ST_B10").mask()
    )


def _products(image):
    lst = image.select("ST_B10").multiply(LST_SCALE).add(LST_OFFSET_K).subtract(
        KELVIN_TO_CELSIUS
    )
    uncertainty = image.select("ST_QA").multiply(QA_SCALE_K).rename("LST_QA")
    return lst.rename("LST").addBands([spectral_indices(image), uncertainty])


def _optical_masks(image):
    qa = image.select("QA_PIXEL")
    return {
        "non_fill": qa.bitwiseAnd(1).eq(0),
        "clear": qa.bitwiseAnd(0b111110).eq(0),
        "land": qa.bitwiseAnd(1 << 7).eq(0),
        "unsaturated": image.select("QA_RADSAT").eq(0),
    }


def clear_land_spectral_indices(image):
    """Landsat optical-only indices without thermal availability requirements."""
    valid = ee.Image.constant(1)
    for mask in _optical_masks(image).values():
        valid = valid.And(mask)
    indices = spectral_indices(image)
    moisture = indices.select("NDBI").multiply(-1).rename("NDMI")
    return indices.select("NDVI").addBands(moisture).updateMask(valid)


def _quality_steps(image, products):
    masks = _optical_masks(image)
    distance = image.select("ST_CDIST").multiply(CDIST_SCALE_KM)
    return (
        ("non_fill", masks["non_fill"]),
        ("native_lst", image.select("ST_B10").mask().gt(0)),
        ("clear", masks["clear"]),
        ("land", masks["land"]),
        ("unsaturated", masks["unsaturated"]),
        ("uncertainty", products.select("LST_QA").lte(BASELINE_QA_K)),
        ("cloud_distance", distance.gte(BASELINE_CDIST_KM)),
        ("common_valid", products.mask().reduce(ee.Reducer.min()).gt(0)),
    )


def thermal_inputs(image):
    """Apply the protocol masks shared by all QA and cloud-distance thresholds."""
    products = _products(image)
    distance = image.select("ST_CDIST").multiply(CDIST_SCALE_KM).rename("CDIST")
    valid = distance.mask().gt(0)
    for name, mask in _quality_steps(image, products):
        if name not in ("uncertainty", "cloud_distance"):
            valid = valid.And(mask)
    return products.select(["LST", "LST_QA"]).addBands(distance).updateMask(
        valid
    ).copyProperties(image, list(LANDSAT_PROPERTIES))


def threshold_thermal(image, max_qa_k, min_cloud_km):
    valid = image.select("LST_QA").lte(max_qa_k).And(
        image.select("CDIST").gte(min_cloud_km)
    )
    return image.select(["LST", "LST_QA"]).updateMask(valid)


def _cumulative_masks(image, products):
    cumulative = image.select("QA_PIXEL").mask().gt(0)
    masks = {"qa_available": cumulative}
    for name, condition in _quality_steps(image, products):
        cumulative = cumulative.And(condition)
        masks[name] = cumulative
    return masks


def preprocess(image):
    products = _products(image)
    valid = _cumulative_masks(image, products)["common_valid"]
    return products.updateMask(valid).copyProperties(image, list(LANDSAT_PROPERTIES))


def _quality_report(image, aoi, scale, crs):
    masks = _cumulative_masks(image, _products(image))
    coverage = ee.Image.constant(1).rename("aoi_pixels").addBands([
        mask.rename(f"{name}_pixels").unmask(0, sameFootprint=False).uint8()
        for name, mask in masks.items()
    ])
    counts = coverage.reduceRegion(
        ee.Reducer.sum().unweighted(),
        geometry=aoi,
        scale=scale,
        crs=crs,
        maxPixels=1e8,
        tileScale=4,
    )
    return ee.Feature(None, counts).set({
        "product_id": image.get("LANDSAT_PRODUCT_ID"),
        "sensor": image.get("SPACECRAFT_ID"),
        "date": image.date().format("yyyy-MM-dd"),
    })


def scene_quality(scenes, aoi, scale, crs):
    """Fetch cumulative counts over the entire AOI, including water."""
    scenes = scenes.sort("LANDSAT_PRODUCT_ID")
    total = scenes.size().getInfo()
    rows = []
    # Each scene runs a region reduction. Fetch small batches sequentially to
    # stay within Earth Engine's concurrent aggregation limit.
    batch_size = 4
    for offset in range(0, total, batch_size):
        images = scenes.toList(min(batch_size, total - offset), offset)
        reports = ee.FeatureCollection(
            images.map(lambda item: _quality_report(ee.Image(item), aoi, scale, crs))
        )
        rows.extend(feature["properties"] for feature in reports.getInfo()["features"])
    return sorted(rows, key=lambda row: (row["date"], row["product_id"]))
