# Etapa 12A · Onde é possível estudar a temperatura de superfície em Maputo?

**GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001 · 13 de Dezembro de 2026**

**Recomendação — manter Maputo e avançar para validação local em KaTembe na época fresca.** O sinal mais consistente é a diferença de temperatura diurna da superfície entre locais com baixa e alta actividade da vegetação. Nas mesmas localizações elegíveis de KaTembe, a mediana desta diferença foi de +1,56 °C em 2023, +1,76 °C em 2025 e +1,80 °C em 2026. Os 24 blocos apresentaram diferenças positivas nos três anos. A comparação por fracção construída mudou de sinal.

Estes resultados descrevem aquisições diurnas suficientemente limpas, condicionadas à disponibilidade de dados. Não estimam SUHI, temperatura do ar, exposição nocturna ou o arrefecimento que resultaria de plantar árvores. A avaliação não aprovou referências externas, não treinou modelos e não iniciou a série térmica integral.

[Protocolo anterior ao cálculo](../../intraurban-protocol.md) · [Registo Git](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/3c51a36) · [Notebook de revisão](../../../notebooks/12a_intraurban_feasibility.ipynb) · [Manifesto](manifest.json)

![Cobertura da época fresca e contrastes locais com suporte temporal comum](review.png)

## 1. Cobertura e selecção espacial

A grelha de 100 m inclui 32 946 células terrestres nos sete distritos. Mantiveram-se os locais sem cobertura no denominador. As observações Landsat 8 e 9 foram agrupadas por sensor, trajectória e data, deduplicando dias UTC. A contagem por célula de 2025 coincidiu com a experiência 03 nas duas épocas. Sob ST_QA ≤3 K, ST_CDIST ≥1 km e pelo menos três datas, Janeiro–Março ficou sem células elegíveis. Em Junho–Agosto houve 22 699 (68,90%). Um resultado ausente não é uma diferença térmica nula.

| Sector | Elegíveis em Jun–Ago 2025 | Cobertura | <1 km de água larga | ≥6 km | Elegíveis nos seis anos frescos¹ |
|---|---:|---:|---:|---:|---:|
| Continental norte | 9 501 / 16 709 | 56,86% | 14,59% | 83,73% | 630 (3,77%) |
| KaTembe | 10 784 / 11 739 | 91,86% | 74,52% | 98,43% | 6 385 (54,39%) |
| KaNyaka | 2 414 / 4 498 | 53,67% | 36,32% | Sem território | 0 (0%) |

¹ Intersecção das células elegíveis em Junho–Agosto de 2015, 2018, 2021, 2023, 2025 e 2026. A distância é uma aproximação à água larga ligada ao mar, incluindo a baía, conforme a [etapa 11B](../stage11b/relatorio_11b.md). Não mede vento, maré ou exposição directa à brisa. A distribuição das lacunas impede generalizar os resultados do interior para toda a frente costeira.

A classe LCZ mais frequente no norte é a 6 (8 496 células, 62,86% com suporte em 2025), em KaTembe a 14 (4 112, 90,78%) e em KaNyaka a 12 (1 585, 65,17%). A camada LCZ representa cerca de 2018. O código 0 assinala classificação indisponível. A [composição](composition.csv) cruza distrito, classe, distância, construção e NDVI. Na [cobertura](coverage.csv), filtrar uma única família de agregação na coluna `domain` para evitar contar as mesmas células várias vezes. `common` identifica a intersecção dos seis anos.

## 2. Consistência da classificação urbana

Na época fresca de 2025 foram agregadas por data 68 cenas Dynamic World e 89 cenas Sentinel-2 SR. A frequência da classe construída foi calculada em subcélulas de 10 m antes de agregar a 100 m. O limiar de 10% mudou a pertença de 104 células face à etapa 10A, com 100 saídas e quatro entradas. O alvo antigo foi preservado. A fracção classificada não equivale à percentagem de pavimento impermeável. A classificação de NDVI deixou 331 células sem suporte óptico suficiente.

| Fracção construída | Células | Com ≥1 detecção de edifício a 0,75 | Com ≥1 a 0,90 |
|---|---:|---:|---:|
| <10% | 17 538 | 3 179 (18,13%) | 220 |
| 10 a <50% | 1 953 | 1 631 (83,51%) | 279 |
| ≥50% | 13 455 | 13 298 (98,83%) | 5 402 |

O gradiente é coerente com as [detecções externas](building_evidence.csv). A sensibilidade à confiança do detector é elevada. Open Buildings v3 resulta de inferência realizada em Maio de 2023 sobre imagens de alta resolução, sem garantia de contemporaneidade com 2025. Contaram-se centróides. Uma estrada pode ser classificada como construída sem conter edifícios e uma casa isolada pode coexistir com baixa fracção construída. **Ainda não se conhece a exactidão da classificação urbana.**

### Amostra para validação independente

Geraram-se [270 células sem rótulos](review_sample.csv) por amostragem aleatória sem reposição, 30 por combinação de sector e classe construída, semente 12027. Cada centro x, y em EPSG:32736 delimita uma célula de 100 × 100 m, com 50 m para cada lado. O conjunto é intencionalmente desproporcional. A [chave separada](sampling_key.csv) contém as probabilidades de inclusão e deve ficar oculta aos intérpretes até ao fecho dos rótulos.

Para a próxima etapa, dois intérpretes devem usar imagens independentes autorizadas com data e resolução conhecidas e um manual comum para construções, vias, solos expostos e sombras. Registar por célula quantas das 100 subcélulas são predominantemente construídas e quantas são indeterminadas. Manter desacordos e ausências explícitos. Antes da avaliação, fixar as regras de adjudicação, ponderar pelo inverso da probabilidade de inclusão e estimar a incerteza respeitando a estratificação. Não usar estas células para afinar o classificador que se pretende avaliar.

## 3. Diferenças locais em Junho–Agosto de 2025

A comparação usa medianas na mesma passagem, sector, quadrícula de 2 km, faixa de elevação de 20 m e faixa de distância à água, com pelo menos cinco células de cada grupo. A diferença de vegetação é NDVI <0,30 menos NDVI ≥0,50. A diferença de construção é fracção ≥50% menos fracção <10%. Usou-se a mediana por bloco e passagem, depois por dia, depois por bloco com pelo menos três dias e finalmente entre blocos. Os quartis descrevem dispersão espacial e não constituem intervalos de confiança.

| Sector e diferença | Blocos | Dias | Mediana (°C) | Quartis 25–75 (°C) | Deslocamento da grelha 1 km (°C) | Triagem GeoAI |
|---|---:|---:|---:|---:|---:|---|
| Norte · construção | 28 | 16 | +0,56 | −0,41 a +1,75 | +0,51 | Cumpre |
| Norte · vegetação | 26 | 16 | +1,57 | +0,95 a +2,17 | +1,44 | Falha cobertura |
| KaTembe · construção | 16 | 19 | −0,08 | −0,46 a +0,06 | −0,22 | Cumpre |
| KaTembe · vegetação | 24 | 19 | +1,76 | +1,36 a +2,99 | +2,07 | Cumpre |
| KaNyaka · construção | 0 | 0 | — | — | — | Insuficiente |
| KaNyaka · vegetação | 1 | 3 | Não generalizar | — | — | Insuficiente |

A triagem mede volume e dispersão de dados segundo limites experimentais. Não valida um modelo. No norte só 1 591 de 3 298 células de NDVI alto foram elegíveis (48,24%, mínimo de 50%). Em KaNyaka houve apenas uma célula elegível entre 50 densamente construídas. A estimativa isolada de vegetação desaparece ao retirar qualquer dos três dias que a sustentam.

[Contrastes e critérios](contrasts.csv) · [Medianas por passagem e estrato](strata.csv) · [Robustez](robustness.csv)

## 4. O que resiste à análise de sensibilidade

- **Qualidade térmica.** Em KaTembe a diferença por vegetação foi +1,76 °C no principal, +1,64 °C em A e +1,61 °C em B. O conjunto elegível varia. Estes números incluem a alteração da composição amostral. Manter o cenário principal.
- **Datas e blocos.** Retirando separadamente cada uma das 23 datas do catálogo fresco de 2025 e voltando a aplicar o mínimo de três datas por célula, a diferença em KaTembe variou de +1,66 a +1,80 °C, com 22 a 24 blocos. Retirar um bloco de cada vez produziu +1,76 a +1,77 °C. Em `contrasts.csv`, a retirada de datas mantém a elegibilidade inicial das células. O diagnóstico completo está em `robustness.csv`, linha de análise `full_delete_day`.
- **Tempo.** Na intersecção da elegibilidade de 2023, 2025 e 2026, mantendo blocos comuns, a diferença por construção em KaTembe foi +0,27, −0,08 e +0,17 °C. No norte foi +0,72, +0,56 e +0,75 °C. As datas e as células disponíveis em cada passagem variam. As classes são fixas em 2025. Estes três anos não permitem inferir tendência ou transformação urbana.
- **Diagnóstico posterior de composição.** Em 2025, restringindo a comparação por vegetação a células com menos de 10% de construção, os 21 blocos comparáveis de KaTembe apresentaram diferenças positivas, com mediana de +2,00 °C. Não houve blocos comparáveis nas classes mista e densa. Este resultado pode reflectir humidade, solo exposto, usos agrícolas e outros factores. Não permite quantificar o benefício de arborizar bairros densos. [Comparações condicionais](conditional.csv)

**Decisão proposta para 12B.** Priorizar a validação das classes e distinguir solo exposto, vegetação, humidade e construção em KaTembe. Manter o norte como análise separada com controlo da selecção costeira. Limitar KaNyaka à descrição da disponibilidade. Antes de treinar modelos, definir blocos espaciais de validação com separação adequada, reservar datas inteiras e verificar se há exemplos suficientes em cada combinação. A dependência espacial e o uso de sensores comuns limitam a interpretação.

## 5. Reprodução e fontes

A revisão offline usa o notebook e as tabelas publicadas. A execução completa requer os arquivos locais 03–07 e 11B, a autenticação Earth Engine no projecto registado e o ambiente do repositório. Os blocos nos ficheiros usam o índice este da quadrícula multiplicado por 10 000 mais o índice norte, já descontado o deslocamento. A classe de altitude é o piso da elevação SRTM dividida por 20.

```powershell
python -m pipeline.urban_sources
python -m pipeline.intraurban
python -m pipeline.urban_review
python -m pipeline.urban_sample
python -m pytest -q
```

A execução principal protege a pasta original. Para repetir apenas o cálculo usar `python -m pipeline.intraurban --folder stage12a_repeticao`. Os suplementos lêem a execução original. O [manifesto](manifest.json) liga os arquivos Landsat, IDs, fontes e parâmetros às tabelas. O [suplemento](supplement.json) regista a figura, o diagnóstico condicional e a amostra. Uma segunda implementação verificou os contrastes principais das três épocas frescas a partir das mesmas medições. Esta concordância confirma o cálculo e não substitui a validação externa.

- [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2), USGS Collection 2 Level 2. Temperatura de superfície amostrada na grelha do projecto.
- [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1), Google e WRI, e [Sentinel-2 SR](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED). Contains modified Copernicus Sentinel data (2025).
- [Google Open Buildings v3](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_Research_open-buildings_v3_polygons), Google Research, Sirko et al. (2021), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Foram publicadas contagens agregadas.
- [LCZ global](https://doi.org/10.5194/essd-14-3835-2022), Demuzere et al. (2022), [SRTM](https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003) e [ESA WorldCover 2021](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v200) processados na etapa 11B.
