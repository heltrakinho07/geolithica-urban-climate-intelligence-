"""Analysis domains and environmental layers shared by the 2025 experiments."""

import ee


WORLDCOVER_2020 = "ESA/WorldCover/v100"
WORLDCOVER_2021 = "ESA/WorldCover/v200"
JRC_WATER = "JRC/GSW1_4/GlobalSurfaceWater"
SRTM = "USGS/SRTMGL1_003"


def worldcover(collection_id=WORLDCOVER_2021):
    return ee.ImageCollection(collection_id).first().select("Map")


def eligible_land():
    cover = worldcover()
    water = ee.Image(JRC_WATER).select("seasonality").eq(12).unmask(0)
    return cover.gt(0).And(cover.neq(80)).And(water.Not())


def domain_image(districts, aoi):
    district_code = districts.map(
        lambda feature: feature.set("code", ee.Number.parse(ee.String(feature.get("dist_id"))))
    )
    districts_raster = ee.Image.constant(0).toInt16().paint(district_code, "code").rename(
        "district"
    )
    return eligible_land().rename("land").uint8().addBands(districts_raster).clip(aoi)
