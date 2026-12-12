# Maputo setup

The Python notebooks and export can use the Earth Engine table configured in `aoi_asset`. In the study-area notebook, check the table schema, district IDs and area against the [boundary metadata](../data/metadata/maputo-boundaries.md). Record the table provenance and review date before setting `boundary_reviewed` in `config/study.json`.

For local boundaries, clear `aoi_asset` and set `aoi` to the reviewed EPSG:4326 polygon GeoJSON. To prepare the previously reviewed source file, run `python -m pipeline.ingest_maputo "limites administrativos.geojson"` from the repository root. This writes `maputo.geojson` with seven analytical districts, `airport.geojson` with source feature 11, and `boundary_report.json` to `data/validation/`. Use the local district GeoJSON for district raster summaries.

Use an independently reviewed terrestrial rural reference GeoJSON for seasonal exports. Preserve river and estuary exclusions. District summaries currently use the total administrative grid area as their denominator. Publication requires an eligible-land denominator, airport inclusion sensitivity and hydrographic distance predictors.
