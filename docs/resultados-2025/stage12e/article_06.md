# Greenness and daytime surface temperature in Maputo, Mozambique

*Research manuscript for review, GEO-RDI-2027-001, Article 06*

## Abstract

How much cooler are greener surfaces when neighbouring sites have similar built cover, terrain and proximity to water? We paired 100 m cells in Maputo using Sentinel-2 greenness, Dynamic World built cover and physical constraints. GeoMoz supplied an administrative cross-check. We required three days of simultaneous Landsat 8 or 9 observations per pair. In June–August 2025, low-greenness surfaces were warmer by a median of 2.23 °C across 17 northern blocks and 1.80 °C across 33 blocks in KaTembe. Only 59 of 147 northern pairs passed thermal screening, all in two districts. In KaTembe, 301 of 321 pairs qualified, mostly in sparsely built areas. Positive contrasts recurred in four other cool seasons. Restricting differences in spectral moisture left insufficient observations in both sectors. None of 109 mapped park and garden polygons met our core-area requirement. The results identify where a daytime greenness contrast can be measured and where a planning decision would require finer observations.

*Keywords — urban vegetation, land surface temperature, spatial matching, Landsat, GeoMoz, Mozambique*

## 1. A planning question with two spatial scales

Urban land-use assessments have identified opportunities to integrate vegetation into heat adaptation in Maputo [1]. A planner might ask whether greener neighbourhood surfaces are cooler and how far individual parks cool their surroundings. The two questions require different observations. Spectral indices respond to several types of vegetation. Comparisons of urban trees with other land covers indicate that vegetation type matters [2]. Satellite studies of parks also identify variation with park characteristics and surrounding urban form [3].

We first test whether differences persist between nearby low- and high-greenness cells after restricting physical differences and requiring simultaneous measurements. We then test whether mapped parks are large enough for a separate comparison with their surroundings. Both analyses concern daytime land surface temperature (LST). They cannot quantify air temperature, pedestrian comfort or the response to planting trees.

We report the observations lost at each stage because two areas with similar optical coverage can differ sharply in thermal availability. These losses determine which parts of the city can contribute to an estimate.

<!-- page -->

## 2. Study area and measurements

The study covers the northern mainland and KaTembe, south of Maputo Bay. We audited KaNyaka separately and excluded it from thermal comparisons under the existing study design. We used the Google Earth Engine Python API and a fixed 100 m grid in UTM zone 36S. The primary window was June–August 2025. Four retrospective checks used the same months in 2022, 2023, 2024 and 2026. Earlier project stages had already examined these years. We recorded the matching rules before estimating the new contrasts [4].

### Administrative agreement

GeoMoz 0.1.4 supplied the 2017 district layer [5]. We combined province and district codes, selected Maputo City, repaired one invalid geometry in memory and assigned each cell centre to a district. A fresh Earth Engine extraction reproduced all district labels and the original land mask. GeoMoz agreed on 32,269 of 32,946 land cells across seven districts. Of 677 disagreements, 664 were assigned to KaMavota in the study grid and KaMubukwana in GeoMoz. We excluded disagreements without adjudicating legal boundaries.

### Vegetation and physical context

We retained the original terrestrial domain and excluded WorldCover 2021 water, herbaceous wetlands and mangroves. For each season we calculated the normalized difference vegetation index (NDVI) and a moisture index (NDMI) from Sentinel-2 surface reflectance. We averaged 10 m near-infrared and red reflectances to the 20 m shortwave-infrared grid before computing both indices. We aggregated daily observations to seasonal medians and then averaged subcells within each 100 m cell [4, 6].

For each 10 m Dynamic World subcell, we counted days when built cover was the leading class with probability of at least 0.60. A subcell counted as built when this occurred on at least 30% of observed days [7]. We required at least three valid days per supported subcell and at least 90% spatial support per optical product. We used SRTM elevation and slope and the distance to wide water connected to the sea, including the bay. This static proxy does not resolve tides.

### Thermal quality control

We used Landsat Collection 2 Level 2 surface temperature. We retained clear, unsaturated terrestrial observations under the project mask, with reported uncertainty at most 3 K and cloud distance at least 1 km. We grouped overlapping rows by sensor, date and path before pairing. Emissivity gaps can persist across scenes [8]. We preserved missing values.

<!-- page -->

## 3. Matching, uncertainty and park screening

We selected pairs without consulting temperatures or thermal availability. Each pair contained one cell with NDVI below 0.30 and one at or above 0.50. Both had to lie in the same district, 2 km block and coastal distance band, with boundaries at 1, 3 and 6 km. We used three built-fraction classes with cut points of 0.10 and 0.50. Within each class we limited the absolute difference in built fraction to 0.05.

Centres were 200–1,000 m apart. Differences could not exceed 500 m in distance to wide water, 10 m in elevation or 3° in slope. We divided each difference by its limit and added centre separation divided by 1,000 m. We accepted the lowest-cost available links first, resolving ties by grid order and using each cell once per design.

### Estimating a contrast

For each overpass we subtracted LST at the greener site from LST at the less green site. We took the median within each UTC day and required three distinct shared days. We calculated successive medians across days within each pair, pairs within each block and blocks within each sector. This gives each contributing block equal weight.

We resampled 5 km regions, assigning each block by its centre, and separately resampled dates across pairs. Each analysis used 2,000 draws with replacement. Date resampling retained the original eligible pairs wherever sampled observations existed. We also omitted each date in turn, reapplying the three-day rule, and omitted each block in turn. We required 30 pairs, ten blocks and five regions to interpret stability. Positive lower percentile limits and positive deletion estimates were required in both dimensions. The intervals describe separate sources of variability conditional on the sample. They omit instrument error and uncertainty in matching.

### Testing whether parks could be assessed

We queried OpenStreetMap for parks and gardens as of 31 August 2025 [9]. We used representative points for municipal membership. A park required at least three eligible centres 75 m or more inside the polygon and a core median NDVI of at least 0.50. We checked overlaps and defined exterior rings at 0–100, 100–200, 200–300, 300–500 and 500–1,000 m, excluding other mapped parks. We required three core and five exterior observations, covering at least half the eligible cells on each side, on three shared days. The proposed park contrast was exterior minus core LST.

<!-- page -->

## 4. Results

Of 468 optical pairs in 2025, 360 survived simultaneous thermal screening. The north retained 59 of 147 pairs across eight spatial regions. KaTembe retained 301 of 321 across ten regions. Median counts of common days were six and fourteen, respectively. The northern result came entirely from KaMavota (32 pairs) and KaMubukwana (27). Only five northern pairs were within 1 km of wide water.

| 2025 sector | Positive blocks | Contrast | Spatial 95% range | Date 95% range |
|---|---:|---:|---:|---:|
| North | 16 of 17 | 2.23 °C | 1.09 to 2.96 °C | 1.88 to 2.46 °C |
| KaTembe | 32 of 33 | 1.80 °C | 1.60 to 2.26 °C | 1.70 to 2.04 °C |

*Table 1. Block-weighted contrasts and separate percentile intervals for the primary comparison.*

![Seasonal greenness contrasts](seasonal.png)

*Figure 1. The shaded year is the primary comparison. Pair membership varies by year.*

The smallest contrast after dropping any single day was 2.18 °C in the north and 1.77 °C in KaTembe. Omitting individual blocks gave minima of 2.12 and 1.80 °C. The four other seasons produced positive contrasts ranging from 0.60 to 1.55 °C in the north and 1.03 to 1.47 °C in KaTembe. Changes in the matched sample preclude interpreting these differences as a trend.

Of 301 KaTembe pairs, 295 had less than 10% built cover. The north retained 32 pairs with at least 10% built cover, with a contrast of 1.96 °C across twelve blocks. The 26 pairs in the densest northern class alone fell below the minimum sample size.

<!-- page -->

## 5. Sensitivity and geographic limits

The mean absolute difference in built fraction was 0.012 in the north and 0.002 in KaTembe. Restricting pairs further to differences of at most five detected buildings per hectare and 3 m of mean building height yielded contrasts of 1.67 and 1.76 °C [4]. Replacing NDVI with the enhanced vegetation index, below 0.20 versus at least 0.35, yielded 2.29 and 2.06 °C. Shifting the block origin by 1 km reduced the northern contrast to 1.31 °C and raised KaTembe’s to 1.90 °C.

Moisture remained strongly associated with greenness. Mean NDMI was −0.115 versus 0.111 in the north and −0.194 versus 0.048 in KaTembe. Limiting NDMI differences to 0.10 left only nine and 29 pairs, respectively. Contrasts of −0.14 and 1.04 °C in those small subsets could not meet the stability criteria. Moisture may contribute to the physical mechanism and also reflect different site conditions.

![Support and candidate field locations](support.png)

*Figure 2. Coverage, matching and exploratory field screening. Only 303 of 2,234 northern coastal land cells passed the joint eligibility checks in 2025.*

With an uncertainty limit of 5 K and cloud distance of 0.5 km, the north retained 107 pairs and the contrast fell to 1.68 °C. Restricting that calculation to the original 59 pairs gave 2.17 °C. The difference illustrates how changing quality criteria changes the geography sampled. The accepted days may also change.

<!-- page -->

## 6. Planning implications and conclusions

Ten of the 119 municipal OpenStreetMap records were points. Of 109 polygons, 108 had no eligible core centre and one had a single centre. We therefore report no park cooling intensity or cooling distance. This finding concerns the inventory and measurement scale. Smaller green spaces could still be important to residents.

For exploratory field planning, we considered cells with at least 10% built cover and three valid observations. We computed departures from the sector median when at least 30 cells and 30% of this built sample were observed. Among 8,822 cells meeting the date rule, 413 combined a median departure of at least +1 °C, NDVI below 0.30 and less than 10% confidently mapped green cover. A second Sentinel-2 calculation found under 10% high-NDVI subcells in 405 of these. The two screens share optical inputs. They guide site visits and require local checks of canopy, water, access, land tenure and population exposure before planning interventions.

The positive greenness contrast was repeatable within observed sites. Its magnitude depended on spatial boundaries, quality criteria and the mix of land uses. A finer thermal survey inside and outside verified parks, with measurements of shade and moisture, would better address the expected benefit of specific interventions.

## References and data

[1] Sustainable Energy for All (2022). Chilling Prospects 2022, urban land-use and heat analysis, Maputo. https://www.seforall.org/data-stories/urban-land-use-and-heat-analysis

[2] Schwaab J. et al. (2021). The role of urban trees in reducing land surface temperatures in European cities. Nature Communications. doi.org/10.1038/s41467-021-26768-w

[3] Agathangelidis I. et al. (2025). Global climatology of the daytime surface cooling of urban parks using satellite observations. Geophysical Research Letters. doi.org/10.1029/2024GL112887

[4] GEOLÍTHICA (2026). GEO-RDI-2027-001, stage 12E. Protocol fcb1adf, code and supporting tables. github.com/heltrakinho07/geolithica-urban-climate-intelligence-

[5] GeoMoz 0.1.4 (2026). Districts of Mozambique, 2017 layer. pypi.org/project/geomoz/0.1.4/

[6] European Union, Copernicus. Contains modified Copernicus Sentinel data (2022–2026). ESA WorldCover 2021. Terrain from NASA SRTM, water from JRC Global Surface Water.

[7] Brown C. F. et al. (2022). Dynamic World, Near real-time global 10 m land use land cover mapping. Scientific Data. doi.org/10.1038/s41597-022-01307-4

[8] USGS. Landsat 8 and 9 Collection 2 Level 2. Surface temperature data gaps due to missing ASTER GED. https://www.usgs.gov/landsat-missions/landsat-collection-2-surface-temperature-data-gaps-due-missing-aster-ged

[9] © OpenStreetMap contributors (2025). ODbL 1.0. www.openstreetmap.org/copyright
