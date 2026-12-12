# Maputo municipal boundaries — validation record
User-supplied file: limites administrativos.geojson. SHA-256: 61cad945506587c042a75156b4085a7704e425d5d186e4ccad409032b4f71c60.
Source geometry: CRS84, eight valid MultiPolygons. No positive-area overlaps observed. Projected area calculated in EPSG:32736.
| ID | District | km² |
|---|---|---:|
|1101|KaMpfumo|13.435|
|1102|Nlhamankulu|8.051|
|1103|KaMaxakeni|12.599|
|1104|KaMavota|72.692|
|1105|KaMubukwana|55.709|
|1106|KaTembe|122.738|
|1107|KaNyaka|49.076|
|11|Unassigned|6.617|
Named districts union 334.300 km²; all features union 340.918 km². ID 11 has blank district name and code and is disjoint in area from named districts. Retain separately, exclude from primary AOI pending identification; assess sensitivity if its status becomes known. Do not infer its administrative status.
Original source date, issuing institution and redistribution licence are unknown. Raw geometries are kept local rather than published to the public repository. No simplification of analytical geometry.
From repository root, run:
```bash
python -m pipeline.ingest_maputo "limites administrativos.geojson"
```
This writes data/validation/maputo.geojson (seven districts), unassigned.geojson and boundary_report.json. The external nonurban reference is still required; do not use the unassigned polygon or KaNyaka automatically as reference. Review the source and rural reference before setting boundary_reviewed=true in local config.
