# Maputo setup
The validated original file is provided separately. Ingest it locally using python -m pipeline.ingest_maputo "limites administrativos.geojson". See data/metadata/maputo-boundaries.md. Do not commit source data without redistribution permission.
For the pilot in Earth Engine, upload the resulting maputo.geojson as a table asset and import as studyArea. Alternatively use the Python pipeline after authentication and reference polygon review. Run python -m pipeline.district_stats after raster export downloads.
District statistics use pixel centres and valid-pixel fractions; denominator includes all grid cells within administrative polygons, including water and missing coverage. Interpret coverage accordingly. No thermal results have been calculated.
