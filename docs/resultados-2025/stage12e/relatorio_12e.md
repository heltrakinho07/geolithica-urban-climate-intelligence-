# 12E — Vegetação e temperatura diurna de superfície em Maputo

GEO-RDI-2027-001, Artigo 06, 14 de Dezembro de 2026

**Parecer.** Há suporte para relatar uma associação entre maior actividade da vegetação e menor temperatura de superfície (LST) nas células comparáveis da época fresca. Falta suporte para estimar o efeito de plantar árvores, a intensidade de arrefecimento de parques ou uma diferença média para toda a cidade. A proposta de artigo foi delimitada em função desses resultados.

[Manuscrito em inglês](article_06.md) · [Word editável](article_06.docx) · [Notebook](../../../notebooks/12e_green_infrastructure.ipynb) · [Protocolo publicado antes dos contrastes](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/fcb1adf2b954b013fa8fe6d3f716ef2bbbb8bfa1)

## 1. Resultado principal

Comparam-se locais próximos de menor e maior NDVI na **mesma passagem**. Valores positivos indicam que a superfície menos verde era mais quente. A mediana é calculada por dia, por par, por bloco de 2 km e entre blocos, sem ponderar pelo número de células. O ano principal é 2025, de Junho a Agosto. O NDVI e a fracção construída foram recalculados por época nos arquivos de 12B–D. A etapa 12A usava classes fixas de 2025 e outra agregação. As estimativas têm populações de referência diferentes.

| Sector | Pares ópticos | Pares com ≥3 dias comuns | Blocos positivos / total | Diferença | Intervalo espacial 95% | Intervalo por datas 95% |
|---|---:|---:|---:|---:|---:|---:|
| Norte continental | 147 | 59 | 16 / 17 | +2,23 °C | 1,09–2,96 | 1,88–2,46 |
| KaTembe | 321 | 301 | 32 / 33 | +1,80 °C | 1,60–2,26 | 1,70–2,04 |

No norte, os pares observados situam-se apenas em KaMavota (32) e KaMubukwana (27). Nos dois distritos, 32 pares tinham pelo menos 10% de fracção construída, com contraste de +1,96 °C em 12 blocos. Isoladamente, a classe densa tinha apenas 26 pares. Em KaTembe 295 dos 301 pares tinham menos de 10% de construção. As duas estimativas sectoriais representam contextos distintos.

![Contrastes sazonais por sector](seasonal.png)

| Junho–Agosto | Norte, °C | KaTembe, °C |
|---|---:|---:|
| 2022 | +0,98 | +1,03 |
| 2023 | +0,60 | +1,35 |
| 2024 | +1,06 | +1,21 |
| 2025 | +2,23 | +1,80 |
| 2026 | +1,55 | +1,47 |

Os dez contrastes principais passaram os mínimos experimentais de 30 pares, dez blocos e cinco regiões. A amostra muda anualmente e os anos já foram usados em estudos anteriores. A repetição do sinal é uma verificação retrospectiva. Não permite inferir uma tendência.

## 2. Integração da GeoMoz e perda de cobertura

Usámos [GeoMoz 0.1.4](https://pypi.org/project/geomoz/0.1.4/) para ler efectivamente os distritos de 2017, construir identificadores compostos e definir a máscara administrativa comum. A integração está no [pipeline deste projecto](../../../pipeline/green_sources.py). A biblioteca externa permanece inalterada. O ficheiro de origem é identificado pelo SHA-256 no [manifesto](manifest.json). O parâmetro de simplificação da versão instalada não selecciona outro ficheiro.

* Reprojectámos para EPSG:32736 e corrigimos uma geometria inválida de KaMaxakeni (1103) numa cópia. Nenhum centro ficou atribuído a mais de um distrito. A consulta Python ao asset `projects/geoprocessamento-426809/assets/maputo_districts` reproduziu os códigos e a máscara de terra da grelha de 07 ao aplicar a mesma pertença administrativa.
* Dos 32 946 centros terrestres, 32 269 coincidiram (97,95%). Foram retiradas 677 células. A GeoMoz atribuiu 664 centros de KaMavota e um de Nlhamankulu a KaMubukwana. Doze centros de KaTembe ficaram fora dos polígonos da GeoMoz. A divergência exige revisão cartográfica com a autoridade competente. [Acordo por distrito](districts.csv) e [matriz de correspondência](crosswalk.csv).
* Mantivemos KaNyaka no diagnóstico de cobertura e fora das comparações segundo 12D. Os zeros de elegibilidade da ilha no quadro distrital são exclusões de desenho. Retirámos ainda água, zonas húmidas herbáceas e manguezais de WorldCover 2021.
* Em 2025 obtivemos 23 datas Landsat no domínio, 89 cenas Sentinel-2 e 68 Dynamic World. Na faixa norte a menos de 1 km de água larga, dos 2 234 centros terrestres, 1 955 tinham emissividade em pelo menos três dias, 326 passaram a qualidade térmica em pelo menos três dias e 303 também cumpriram a elegibilidade administrativa e óptica. Apenas cinco pares tiveram observação simultânea suficiente. Em KaTembe, 871 de 1 629 centros costeiros cumpriram a elegibilidade conjunta.
* Em cinco épocas frescas, 1 489 dos 2 234 centros costeiros do norte nunca alcançaram três dias térmicos válidos numa mesma época. Destes, 266 não tinham emissividade observável em nenhuma época e 1 205 tinham alguma emissividade em todas. Uma ausência no produto pode ser compatível com [lacunas ASTER GED documentadas pelo USGS](https://www.usgs.gov/landsat-missions/landsat-collection-2-surface-temperature-data-gaps-due-missing-aster-ged). Não atribuímos todas as lacunas à emissividade nem identificámos efeitos causais de maré.

[Suporte anual](support.csv) apresenta os indicadores separadamente. As contagens de dias com cada indicador não formam uma sequência de causas exclusivas. [Persistência](persistence.csv) contém contagens de épocas com ≥3 dias QA, alguma emissividade e suporte conjunto, respectivamente nas colunas `qa`, `emis` e `joint`.

## 3. Sensibilidade e qualidade do emparelhamento

O [protocolo](../../green-protocol.md) fixa a geometria, os limites e os mínimos. Para morfologia adoptámos diferenças máximas de cinco centróides Open Buildings por hectare e 3 m de altura média GHSL. Estes dois limites adicionais são escolhas exploratórias. A ordem de emparelhamento é determinística e sem reutilização. Uma selecção gulosa pode deixar pares potenciais de fora.

| Variação em 2025 | Norte, pares e °C | KaTembe, pares e °C |
|---|---:|---:|
| Principal, 3 K e 1 km | 59 / +2,23 | 301 / +1,80 |
| A, 5 K e 1 km | 82 / +2,00 | 306 / +1,89 |
| B, 5 K e 0,5 km | 107 / +1,68 | 316 / +1,79 |
| Origem deslocada 1 km | 47 / +1,31 | 291 / +1,90 |
| Sem culturas mapeadas | 57 / +2,23 | 291 / +1,80 |
| Controlo adicional de morfologia | 43 / +1,67 | 298 / +1,76 |
| EVI baixo e alto | 31 / +2,29 | 70 / +2,06 |
| Diferença de NDMI ≤0,10 | 9 / −0,14 | 29 / +1,04 |

**Humidade.** A última linha não atingiu o mínimo em nenhum sector. O NDMI médio dos locais de baixo e alto NDVI foi −0,115 e +0,111 no norte, −0,194 e +0,048 em KaTembe. Os grupos continuam diferentes em humidade e morfologia, mesmo com fracções construídas muito próximas. O NDMI e o NDVI partilham a banda do infravermelho próximo. Restringir a humidade pode retirar parte do mecanismo de arrefecimento e alterar a população estudada. [Equilíbrio das covariáveis](balance.csv).

**Qualidade.** Sobre os [mesmos pares](common_qa.csv) da análise principal, a configuração B deu +2,17 °C no norte e +1,80 °C em KaTembe. As datas admitidas ainda podem mudar. O maior número de pares da configuração B altera a composição espacial. Mantivemos os critérios primários.

**Incerteza.** Duas reamostragens separadas de 2 000 repetições. A espacial sorteia regiões de 5 km com reposição e mantém os blocos de 2 km atribuídos pelo seu centro. A temporal sorteia datas com reposição nas mesmas posições para todos os pares originais, omitindo valores ausentes. Reaplicámos o mínimo de três dias ao retirar uma data por vez. Existiram apenas oito e dez regiões principais. Os intervalos são condicionais e não propagam todas as fontes de erro. [Resultados e exclusões](contrasts.csv) · [Pares](pairs.csv.gz) · [Contrastes diários](observations.csv.gz).

## 4. Parques e aplicação ao planeamento

O [inventário](parks.csv) usa um corte histórico de 31 de Agosto de 2025. Dos 130 objectos no rectângulo, 119 tinham ponto representativo no município. Dez eram pontos e 109 polígonos. Seis polígonos foram assinalados por sobreposição. Considerando todos os polígonos, 108 tinham zero centros elegíveis a pelo menos 75 m do limite. O Jardim Tunduru tinha um, com sobreposição. O Parque dos Continuadores tinha zero. Nenhum satisfez os três centros exigidos.

Os [545 anéis](rings.csv) descrevem o contexto. A [tabela de contrastes de parques](park_dates.csv) está intencionalmente sem observações. Não se atribuiu zero ao efeito, não se estimou distância de arrefecimento e não se interpretou o inventário colaborativo como cadastro completo. Recomendamos levantamento de perímetros, medições emparelhadas dentro e fora dos parques e observações térmicas mais finas.

![Observações, pares e locais de verificação](support.png)

A triagem **exploratória**, posterior ao plano principal, usa células com fracção construída ≥10% e três dias válidos. Em cada passagem subtraímos a mediana sectorial dessa amostra se pelo menos 30 células e 30% da amostra estavam disponíveis. Exigimos três dias após esse controlo. De 8 822 células, 413 cumpriram simultaneamente desvio mediano ≥1 °C, NDVI <0,30 e fracção verde Dynamic World <10%. A fracção verde conta subcélulas com árvores, gramíneas ou arbustos como classe vencedora e probabilidade ≥0,60 em pelo menos 30% dos dias, com no mínimo três dias disponíveis. Sob esta regra, o indicador verde e o arbóreo diferiram em apenas uma célula de toda a grelha terrestre. Não são estimativas independentes nem um inventário de copas.

Recalculámos o NDVI a 10 m com ≥90 subcélulas válidas por hectare. A média reproduziu 12A em 32 615 células com diferença máxima de 1,79 × 10⁻⁷. Em 405 dos 413 locais, menos de 10% dessas subcélulas atingiram NDVI ≥0,50. O [diagnóstico de textura](texture.csv) descreve a fracção verde e a proporção de arestas internas entre subcélulas contíguas de classes diferentes. Depende da própria cobertura. Não demonstra um efeito isolado da fragmentação.

[Visitas por distrito](visits.csv) · [Grelha de auditoria](field.csv.gz) · [GeoTIFF](review_2025.tif). As bandas representam desvio térmico em °C, indicador de visita, fracção de alto NDVI e fracção de arestas de classes diferentes. NoData = −9999. Não recomendamos priorizar investimentos com estes dados sem validar o terreno e integrar população, viabilidade, acesso e posse do solo.

## 5. Reprodução

O [notebook](../../../notebooks/12e_green_infrastructure.ipynb) e os testes funcionam sem credenciais com os derivados publicados. Para nova extracção são necessários os arquivos locais de 07, 11B, 12A–D, a conta Earth Engine configurada e acesso a GeoMoz e Overpass. As consultas verificam as grelhas, identificadores, hashes e versões. Em caso de mudança do catálogo, preservar os arquivos originais. Os hashes históricos dos módulos dependem dos finais de linha do ambiente original Windows.

```powershell
python -m pip install -r requirements-green.txt
python -m pipeline.green_sources
python -m pipeline.green_boundaries
python -m pipeline.green_texture
python -m pipeline.green_study --folder stage12e_final
python -m pipeline.green_review --folder stage12e_final
python -m pipeline.verify_green --folder stage12e_final
python -m compileall -q pipeline backend
python -m pytest -q
```

Usar outra pasta iniciada por `stage12e` para repetir. O processamento preserva os resultados anteriores. Duas execuções produziram os mesmos 21 produtos científicos byte a byte. A versão publicada teve uma alteração de desenho do mapa para evitar linhas brancas de renderização. A verificação independente [verify_green](../../../pipeline/verify_green.py) reconstruiu 38 359 diferenças diárias de 4 320 pares incluindo sensibilidades, com discrepância máxima de 1,78 × 10⁻¹⁵ °C. [Manifesto](manifest.json) · [Diagnósticos adicionais](review.json). O [conversor Word](../../../scripts/build_article06.py) requer python-docx 1.2.0 e lê o manuscrito Markdown. A versão em inglês é uma minuta para revisão de autoria, bibliografia, formato e interpretação. Não houve submissão.

## 6. Proveniência e utilização

* [OpenStreetMap](https://www.openstreetmap.org/copyright) © OpenStreetMap contributors. O inventário de parques, identificadores, localizações e informação geográfica derivada de OSM são disponibilizados sob [ODbL 1.0](https://opendatacommons.org/licenses/odbl/1-0/). A consulta histórica está no manifesto. Limites administrativos brutos, polígonos originais e imagens não são redistribuídos.
* [GeoMoz](https://pypi.org/project/geomoz/0.1.4/), [dados distritais](https://huggingface.co/datasets/geolithicamz/geomoz-data), USGS [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2), [Sentinel-2 SR](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED). Contains modified Copernicus Sentinel data (2022–2026).
* [Dynamic World, Google e WRI](https://doi.org/10.1038/s41597-022-01307-4), [Google Open Buildings v3](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_Research_open-buildings_v3_polygons), produtos agregados sob [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), [GHS-BUILT-H, Comissão Europeia, JRC](https://doi.org/10.2905/85005901-3A49-48DD-9D19-6261354F56FE), SRTM, WorldCover e JRC Global Surface Water conforme [12D](../stage12d/relatorio_12d.md). A altura é de 2018 e não temos uma série anual de edifícios.
* Revisão dirigida de [planeamento térmico em Maputo](https://www.seforall.org/data-stories/urban-land-use-and-heat-analysis), [diferenças entre coberturas vegetais](https://doi.org/10.1038/s41467-021-26768-w) e [avaliação térmica de parques](https://doi.org/10.1029/2024GL112887). A revisão não é sistemática e a novidade do trabalho ainda exige avaliação editorial.
