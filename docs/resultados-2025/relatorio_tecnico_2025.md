# Relatório técnico dos ensaios de Maputo

GEO-RDI-2027-001 · GEOLÍTHICA Urban Climate Intelligence

Execução em 12 de dezembro de 2026 · Google Earth Engine Python API

## Decisão científica recomendada

Manter **ST_QA ≤3 K, ST_CDIST ≥1 km e pelo menos três observações** como cenário principal do protocolo. Com essa regra, janeiro–março de 2025 não tem suporte para uma composição sazonal. Junho–agosto pode ser avaliado no subconjunto de terra coberto, que representa 68,90% da área elegível.

Usar **5 K, 1 km e três observações** como sensibilidade complementar, aplicado às duas épocas. A opção recuperou 25,93% da terra elegível em janeiro–março, com fortes diferenças por distrito. Passar de 5 para 6 K, mantendo os outros critérios, acrescentou apenas 22 células em janeiro–março e nove em junho–agosto. A diferença mediana de LST em células comuns entre 5 e 6 K foi de 0,00 °C em ambos os períodos. Conservar a margem de 1 km e a contagem de três observações evita basear uma decisão de protocolo apenas no aumento de cobertura.

A adopção de uma alternativa para a série histórica depende de revisão por distrito, estabilidade noutros anos e validação de uma referência rural com disponibilidade térmica simultânea. A série completa e o cálculo de SUHI continuam pendentes.

## Sensibilidade das máscaras

Foram testadas **120 combinações de período e configuração**, com 60 configurações por período e 840 registos distritais. A grelha de 100 m em EPSG:32736 tem 34 100 centros de célula dentro dos limites administrativos e 32 946 em terra elegível. Verificaram-se os factores ST_B10 ×0,00341802 +149 K, ST_QA ×0,01 K e ST_CDIST ×0,01 km antes da execução. A estrutura da máscara manteve os filtros do piloto. [Catálogo Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2), [catálogo Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2).

Mantendo **1 km e três observações**, os resultados foram os seguintes.

| ST_QA máximo | Cobertura terrestre jan–mar | Cobertura terrestre jun–ago | LST mediana jan–mar | LST mediana jun–ago |
|---:|---:|---:|---:|---:|
| 2 K | 0,00% | 20,56% | — | 26,47 °C |
| 3 K | 0,00% | 68,90% | — | 26,78 °C |
| 4 K | 21,35% | 79,21% | 35,67 °C | 26,56 °C |
| 5 K | 25,93% | 79,37% | 35,67 °C | 26,56 °C |
| 6 K | 26,00% | 79,39% | 35,67 °C | 26,56 °C |

A mediana espacial das medianas de ST_QA em janeiro–março passou de **6,955 K** na disponibilidade térmica nativa para **4,29 K** após as máscaras comuns. Em junho–agosto passou de **3,05 K** para **2,83 K**. No cenário de 5 K, 1 km e três observações, a mediana de ST_QA das observações retidas foi de **3,59 K** e **2,43 K**, respectivamente.

Com 5 K e três observações, encurtar a distância mínima de 1 para 0,5 km elevou a cobertura terrestre de janeiro–março de 25,9% para 51,1%. O ensaio de maior permissividade, 6 K, 0 km e uma observação, alcançou 96,69% e 98,13% nos dois períodos. Estes valores quantificam a sensibilidade à proximidade de nuvens e à exigência de repetição. A escolha científica exige considerar as duas fontes de risco.

## Comparação sazonal

Janeiro–março teve **19 cenas L2SP**, sete Landsat 8 e 12 Landsat 9. Junho–agosto teve **23**, 11 Landsat 8 e 12 Landsat 9. As datas são distintas dentro de cada período.

O cenário principal deu **67,35% de cobertura administrativa** e **68,90% de cobertura terrestre** em junho–agosto. Com 5 K, a cobertura administrativa foi de 25,25% em janeiro–março e 77,66% em junho–agosto, face a 25,93% e 79,37% de terra elegível. A cobertura terrestre de janeiro–março nesse cenário variou de **0,00% em KaNyaka** a **59,35% em KaTembe**. KaMpfumo ficou em 0,30%.

Com 5 K, 1 km e três observações, **8 155 células terrestres** tiveram suporte nos dois períodos, equivalentes a 24,75% da terra elegível. A mediana das diferenças célula a célula, junho–agosto menos janeiro–março, foi de **−8,67 °C**, com p05 de −12,65 °C e p95 de −4,23 °C. Essa amostra mede o contraste sazonal de LST diurna em céu limpo no suporte comum. O cálculo de SUHI requer uma referência rural aprovada e comparável nas mesmas cenas.

A intersecção das 60 configurações ficou vazia em janeiro–março, e incluiu 6 772 células em junho–agosto. As intersecções por pares em cada época e entre períodos estão nas tabelas de suporte comum. As estatísticas ausentes identificam ausência de suporte.

## Triagem rural

A faixa exterior de 5–30 km foi filtrada por cobertura WorldCover 2020/2021, extensão de água JRC e estabilidade de NDVI e NDMI em duas janelas Landsat 8. Foram inspeccionadas 48 cenas na janela 2018–2020 e 50 em 2023–2025, ambas em junho–agosto.

O filtro eliminou água mapeada, vegetação de zonas húmidas, manguezais, construção e mudanças detectadas. A comparação ambiental usou **2 372 células vegetadas e estáveis na área de Maputo**. Os intervalos de rastreio, com as margens exploratórias, foram **−44 a 118 m de altitude**, **0 a 14,13 km da costa** e **−0,133 a 0,601 de NDMI**. A versão da linha costeira declarada pelo próprio arquivo e o seu hash estão no manifesto.

| Etapa da triagem | Células de 100 m |
|---|---:|
| Faixa 5–30 km | 687 176 |
| Cobertura do solo estável e filtro de água | 59 477 |
| Estabilidade óptica e dados de altitude | 52 399 |
| Intervalos ambientais compatíveis | 20 122 |
| Pegadas em blocos com a área mínima | 8 452 |

O resultado foi **125 blocos candidatos de 1 km** com **84,52 km² de pegadas elegíveis**, incluindo áreas potencialmente fragmentadas. As medianas por bloco variaram de 6 a 61 m de altitude, 0,13 a 13,81 km de distância costeira e −0,069 a 0,518 de NDMI. A revisão deve verificar urbanização recente, agricultura e regadio, humidade sazonal, continuidade espacial e sobreposição de cenas térmicas com Maputo. A linha costeira generalizada é uma aproximação à exposição costeira. As diferenças de algoritmo entre as edições WorldCover e as mudanças que os índices não captam também limitam o rastreio. A decisão sobre a referência rural permanece aberta.

## Verificações técnicas e arquivos

O recorte raster inclui células de borda. A selecção pelos centros de célula no Earth Engine reproduziu os **43,35%** de cobertura administrativa do piloto com pelo menos uma observação e **0%** com três. A máscara parametrizada e a máscara do piloto deram contagens idênticas no cenário original. A leitura de WorldCover no anel rural foi dividida em mosaicos para manter a resolução sem exceder o limite de reprojecção do Earth Engine. Os índices ópticos sem suporte permaneceram ausentes.

Os notebooks 01 e 02 e o CSV do piloto foram preservados byte a byte. Os notebooks 03, 04 e 05 foram executados. Os oito testes passaram, e foram verificadas as contagens da grelha, a monotonicidade do suporte com os limiares, a soma dos resultados distritais e a área e validade do GeoJSON candidato. A revisão para publicação encontrou apenas código, documentação e notebooks sem outputs nos ficheiros destinados ao Git. As credenciais, a configuração local, os dados brutos e as matrizes de trabalho permanecem fora do Git. Os produtos derivados desta revisão acompanham o código e os notebooks nesta pasta.

| Produto | Ficheiros |
|---|---|
| Sensibilidade | [CSV geral](qa_sensitivity_2025.csv), [distritos](qa_sensitivity_districts_2025.csv), [ST_QA](qa_uncertainty_distribution_2025.csv), [pixels comuns](qa_common_pixels_2025.csv) |
| Figuras de sensibilidade | [Cobertura por configuração](qa_coverage_heatmaps_2025.png), [mapas de cobertura](qa_coverage_maps_2025.png), [distribuição ST_QA](qa_uncertainty_2025.png), [LST em células comuns](qa_common_temperature_2025.png) |
| Sazonalidade | [Estatísticas](seasonal_comparison_2025.csv), [disponibilidade](seasonal_scene_availability_2025.csv), [células comuns](seasonal_common_pixels_2025.csv), [figura sazonal](seasonal_comparison_2025.png) |
| Referência rural | [Critérios por bloco](rural_candidates_2025.csv), [pegadas GeoJSON](rural_candidate_footprints_2025.geojson), [mapa de candidatos](rural_candidates_2025.png) |
| Proveniência | [Manifesto térmico](qa_manifest_2025.json), [cenas térmicas](landsat_scenes_2025.csv), [manifesto rural](rural_manifest_2025.json), [cenas ópticas](rural_landsat_scenes_2025.csv), [método](../experiment-methods-2025.md) |
