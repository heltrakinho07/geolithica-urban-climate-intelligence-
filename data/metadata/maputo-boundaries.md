# Maputo municipal boundaries — v2
Original file SHA-256: 61cad945506587c042a75156b4085a7704e425d5d186e4ccad409032b4f71c60. CRS84; eight valid source MultiPolygons. Source date, institution and licence unknown.
User identified source ID 11 as Maputo International Airport and directed its analytical assignment to KaMavota (1104). The polygon touches four districts; whole-airport official administrative jurisdiction has not been independently confirmed. This is an analytical convention, not an official boundary revision. Preserve original airport geometry separately. Assess district metrics with/without airport and treat airport as distinct land-use stratum.
| ID | District | km² |
|---|---|---:|
|1101|KaMpfumo|13.435|
|1102|Nlhamankulu|8.051|
|1103|KaMaxakeni|12.599|
|1104|KaMavota incl. airport|79.309|
|1105|KaMubukwana|55.709|
|1106|KaTembe|122.738|
|1107|KaNyaka|49.076|
Total 340.918 km²; airport 6.617 km². Calculated using EPSG:32736, no simplification. Seven derived district polygons validated locally. Original geometries remain local pending licence review.
Retain original river/estuary exclusions; no convex hull or hole filling. Exclude water from land LST and SUHI statistics, distinguish water from cloud/missing observations. Preserve water as separate contextual layer and consider distance to rivers/coast as predictor; do not compute distance from AOI-clipped water alone. Use an external hydrography dataset and matched terrestrial rural reference. Report land-only coverage denominator separately from administrative area. OECD methodology: https://localdataportal.oecd.org/methodology.html?lang=en&view=general
