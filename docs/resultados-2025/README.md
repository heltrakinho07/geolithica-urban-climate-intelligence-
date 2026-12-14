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

## Reformulação rural e auditoria urbana

| Etapa | Resultados |
|---|---|
| 09 · Reformulação rural | [Relatório](stage09/relatorio_reformulacao_rural.md) · [Concordância ASTER/Landsat](stage09/aster_landsat_gap_agreement.csv) · [Alternativas](stage09/rural_reference_alternative_sets.csv) · [Mapa](stage09/rural_reference_redesign_map.png) · [Manifesto](stage09/redesign_manifest.json) |
| 09 · Prospecção expandida | [Inventário](stage09/expansion/expanded_candidate_inventory.csv) · [Candidatos GeoJSON](stage09/expansion/expanded_external_candidates.geojson) · [Máscaras](stage09/expansion/expanded_candidate_grid.npz) · [Manifesto](stage09/expansion/expanded_manifest.json) |
| 10A · Auditoria urbana | [Inventário por domínio](stage10a/urban_benchmark_inventory.csv) · [Suporte por referência e sector](stage10a/urban_reference_support.csv) · [Mapa](stage10a/urban_benchmark_map.png) · [Máscaras](stage10a/urban_benchmark_masks.npz) · [Manifesto](stage10a/urban_benchmark_manifest.json) |

## Infraestrutura verde e temperatura de superfície — Etapa 12E

[Relatório](stage12e/relatorio_12e.md) · [Protocolo](../green-protocol.md) · [Artigo 06](stage12e/article_06.md) · [Word](stage12e/article_06.docx) · [Contrastes](stage12e/contrasts.csv) · [Cobertura e locais de verificação](stage12e/support.png) · [GeoTIFF](stage12e/review_2025.tif)

## Morfologia urbana, ambiente e regressão espacial · Etapa 12D

[Relatório](stage12d/relatorio_12d.md) · [Protocolo](../spatial-drivers-protocol.md) · [Decisão](stage12d/decision.csv) · [Métricas](stage12d/scores.csv) · [Mapa de erros](stage12d/errors.png) · [Incerteza](stage12d/gain.png) · [Auditoria costeira](stage12d/subsets.csv)

O candidato espacial falhou os critérios de substituição nos dois sectores. Os três GeoTIFF representam desvios térmicos nas células observadas em Junho–Agosto.

## Transferência espacial e estabilidade temporal · Etapa 12C

[Parecer](stage12c/relatorio_12c.md) · [Protocolo](../transfer-protocol.md) · [Mapas](stage12c/maps.png) · [Diagnósticos](stage12c/diagnostics.png) · [Métricas](stage12c/scores.csv) · [GeoTIFF de 2022](stage12c/surface_2022.tif) · [GeoTIFF de 2026](stage12c/surface_2026.tif)

Os modelos de KaTembe foram testados no norte sem ajuste local. A dependência espacial dos erros e a cobertura costeira incompleta limitam o uso por bairro.

## Factores ambientais e GeoAI · Etapa 12B

[Parecer](stage12b/relatorio_12b.md) · [Protocolo](../drivers-protocol.md) · [Figura](stage12b/review.png) · [Pares](stage12b/matching.csv) · [Erros de teste](stage12b/scores.csv) · [TreeSHAP](stage12b/shap.csv)

A comparação de 2025 encontrou 16 blocos fisicamente comparáveis em KaTembe. O controlo adicional por NDMI e BSI eliminou o suporte necessário. A avaliação de Random Forest e XGBoost refere-se à temperatura relativa na época fresca.

## Viabilidade intraurbana · Etapa 12A

[Parecer](stage12a/relatorio_12a.md) · [Protocolo](../intraurban-protocol.md) · [Mapa e contrastes](stage12a/review.png) · [Cobertura](stage12a/coverage.csv) · [Estabilidade](stage12a/robustness.csv) · [Amostra sem rótulos](stage12a/review_sample.csv)

A época fresca em KaTembe oferece dados para investigar a relação entre vegetação e temperatura de superfície. A validação independente do uso do solo e a avaliação da representatividade das zonas densamente construídas permanecem pendentes.

## Correspondência ambiental · Etapa 11B

[Parecer com a decisão proposta](stage11b/relatorio_11b.md) · [Protocolo](../matching-protocol.md) · [Mapa](stage11b/feasibility.png) · [Cenários](stage11b/feasibility.csv) · [Passagens](stage11b/passages.csv) · [Disponibilidade das bandas](stage11b/native_availability.csv)

A avaliação reservada de 2024 encontrou suporte ambiental e térmico em 19,90% do alvo de KaTembe na época fresca. No norte e em KaNyaka, não se obteve um conjunto fixo de candidatas. A referência externa permanece suspensa.

## Parecer científico · Etapa 11A

[Revisão de KaTembe](stage11a/parecer_cientifico.md) · [Distribuição ambiental](stage11a/environmental_support.png) · [Inspecção Sentinel-2](stage11a/sentinel_review.png) · [Correspondência simultânea](stage11a/joint_support.csv)

A cobertura térmica de 81,24% da época fresca de 2025 foi reproduzida. A comparabilidade ambiental depende da definição de proximidade à água e da origem da grelha. A recomendação é conservar os sete blocos para investigação e suspender a adopção como referência externa.

## Validação da expansão rural · Etapa 10B

[Relatório de decisão](stage10b/relatorio_referencias_externas.md) · [Mapa](stage10b/expanded_review_map.png) · [Blocos](stage10b/expanded_block_review.csv) · [Suporte por época](stage10b/expanded_paired_support.csv) · [Contribuição dos agrupamentos](stage10b/cluster_support_2025.csv) · [Métodos](../expanded-validation.md)

Apenas KaTembe apresentou correspondência sob os critérios estritos. Os sete blocos somam 2,66 km². Quatro blocos contíguos da faixa de 30–50 km concentram 170 das 266 células. As 96 restantes não atingem o mínimo rural de 100. O piloto fresco de 2025 depende da inclusão da área distante. A referência continua por aprovar.

Para verificar estes produtos na raiz do repositório, execute `python -m pipeline.expanded_review docs/resultados-2025/stage10b`. Os hashes dos resultados usam os bytes originais. A reprodução integral requer os dados locais descritos nos métodos.

A prospecção de 2 a 50 km identificou 1 140,47 km² de células distintas na união dos
sectores e cenários. A validação histórica e a comparação ambiental da área
expandida integram a etapa 10B.

A etapa 10A avaliou dez variantes da máscara urbana. Em KaNyaka, Dynamic World
2025 a 10% identificou 132 células urbanas. Em junho–agosto de 2025, as duas
alternativas externas costeiras tiveram 112 células com suporte em nove datas
no cenário B, correspondendo a 84,85% do alvo. Os cenários principal e A tiveram
11 e 52 células com suporte, respectivamente. Em KaTembe, o contraste interno
com a mesma variante passou a triagem no cenário principal, com 2 526 de
2 995 células e 15 datas. Os limiares são experimentais e a aprovação científica
continua pendente.

Para reproduzir a análise, execute os [notebooks](../../notebooks/) pela ordem registada no [README do projecto](../../README.md). Os manifestos referem-se às execuções originais e podem indicar arquivos de trabalho locais. Essas matrizes, caches e credenciais são geradas no ambiente de execução. Os limites administrativos de origem exigem acesso ao Asset do projecto e revisão da sua proveniência. [Metadados dos limites](../../data/metadata/maputo-boundaries.md)

As fontes incluem USGS/NASA Landsat e SRTM, ESA WorldCover, Copernicus Sentinel-2, WRI/Google Dynamic World, JRC Global Surface Water, WWF HydroSHEDS e Natural Earth. Os identificadores, versões, atribuições e limitações estão nos [métodos de 2025](../experiment-methods-2025.md) e nos [métodos de validação](../validation-methods.md).
