# Data contract
AOI and reference: verified polygon GeoJSON EPSG:4326, disjoint. Shapefile conversion requires all sidecars or a zip. Select intended administrative units explicitly. 
Drive outputs climate_YYYY_warm or climate_YYYY_cool: TIFF bands LST (C), SUHI (C), NDVI, NDBI, NDWI, ELEV (m), OBS_COUNT, LST_QA (K); nodata -9999. _samples.csv contains matching predictors, LST, SUHI, projected x/y, year and season. _scenes.csv contains scene metadata, reference counts/means/coverage. For split rasters mosaic first. File names with _l8 are sensitivity runs and excluded from primary analyses.
Map overlays are display products; source rasters preserve scientific precision. 
