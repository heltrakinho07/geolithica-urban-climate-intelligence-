# Resultados experimentais de Maputo

GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001

O piloto inclui a sensibilidade das máscaras Landsat e a comparação sazonal de 2025, assim como a revisão das referências rurais e a robustez térmica em 2015, 2018, 2021, 2023, 2025 e 2026. As máscaras rurais em GeoJSON são candidatas provisórias. O piloto SUHI aguarda uma referência utilizável e aprovação científica.

| Etapa | Relatórios e resultados |
|---|---|
| Piloto Landsat e sensibilidade | [Relatório técnico de 2025](relatorio_tecnico_2025.md) · [Diagnóstico original](landsat_quality_2025_warm.csv) · [120 cenários](qa_sensitivity_2025.csv) · [Cobertura por distrito](qa_sensitivity_districts_2025.csv) · [Mapas](qa_coverage_maps_2025.png) |
| Sazonalidade | [Comparação](seasonal_comparison_2025.csv) · [Suporte comum](seasonal_common_pixels_2025.csv) · [Figura](seasonal_comparison_2025.png) |
| Referência rural | [Relatório para decisão](relatorio_validacao_rural.md) · [Inventário dos blocos](rural_reference_inventory.csv) · [Classificação por sector](rural_reference_validation.csv) · [Candidatos](rural_reference_candidates.geojson) · [Máscaras fixas provisórias](rural_reference_fixed_masks.geojson) · [Mapa](rural_reference_validation_map.png) |
| Robustez temporal | [Cobertura e bandas nativas](temporal_qa_validation.csv) · [Suporte comum](temporal_qa_common_support.csv) · [Janelas temporais comparáveis](temporal_qa_2025_matched_windows.csv) · [Mapa de lacunas](temporal_qa_gap_map.png) |
| Proveniência | [Inventário Landsat 2025](landsat_scenes_2025.csv) · [Inventário térmico dos seis anos](temporal_landsat_scene_inventory.csv) · [Manifesto QA](qa_manifest_2025.json) · [Manifesto rural](rural_reference_validation_manifest.json) · [Manifesto temporal](temporal_qa_manifest.json) |

Para reproduzir a análise, execute os [notebooks](../../notebooks/) pela ordem registada no [README do projecto](../../README.md). Os manifestos referem-se às execuções originais e podem indicar arquivos de trabalho locais. Essas matrizes, caches e credenciais são geradas no ambiente de execução. Os limites administrativos de origem exigem acesso ao Asset do projecto e revisão da sua proveniência. [Metadados dos limites](../../data/metadata/maputo-boundaries.md)

As fontes incluem USGS/NASA Landsat e SRTM, ESA WorldCover, Copernicus Sentinel-2, WRI/Google Dynamic World, JRC Global Surface Water, WWF HydroSHEDS e Natural Earth. Os identificadores, versões, atribuições e limitações estão nos [métodos de 2025](../experiment-methods-2025.md) e nos [métodos de validação](../validation-methods.md).
