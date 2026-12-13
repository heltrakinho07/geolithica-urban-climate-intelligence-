# Etapa 12B · Quanto conseguimos explicar da variação térmica em KaTembe?

**GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001 · 13 de Dezembro de 2026**

**Decisão proposta — manter KaTembe como piloto de modelação da temperatura relativa da superfície na época fresca.** No teste espacial e temporal, os índices espectrais melhoraram a estimativa face ao modelo de relevo, hidrografia, construção e classe climática. A informação adicional do NDVI foi pequena e instável quando já se dispunha de NDMI e BSI. A evidência não permite quantificar isoladamente o efeito da vegetação nem o arrefecimento esperado de uma intervenção.

[Protocolo](../../drivers-protocol.md) · [Registo anterior ao ajuste](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/addb840) · [Notebook de revisão](../../../notebooks/12b_environmental_drivers.ipynb) · [Manifesto](manifest.json)

![Número de blocos comparáveis e sensibilidade dos erros com referência térmica fixa](review.png)

O painel B mantém a referência térmica da separação de 2 km nas duas avaliações. A tabela principal abaixo recalcula a referência para cada distância. As duas experiências respondem a perguntas diferentes.

## 1. O que aconteceu à diferença de temperatura de 12A?

Na [etapa 12A](../stage12a/relatorio_12a.md), a mediana das diferenças entre zonas com NDVI baixo e alto foi +1,76 °C em KaTembe em Junho–Agosto de 2025. Mantivemos os grupos originais (NDVI inferior a 0,30 e pelo menos 0,50). Em 12B passámos a calcular a mediana das diferenças de pares individuais. Cada célula entra no máximo uma vez por passagem. A escolha dos pares maximiza o número disponível e depois minimiza a soma das diferenças ambientais normalizadas, sem usar a temperatura. Empates seguem a ordem da grelha.

| Condições cumulativas em KaTembe | Pares possíveis¹ | Blocos com ≥3 dias | Diferença mediana |
|---|---:|---:|---:|
| Bloco de 2 km, altitude e faixa costeira | 442 | 24 | +1,78 °C |
| Anteriores e condições físicas detalhadas | 275 | 16 | +1,75 °C |
| Físicas e NDMI semelhante | 7 | 0 | Indeterminada |
| Físicas e BSI semelhante | 9 | 0 | Indeterminada |
| Físicas, NDMI e BSI semelhantes | 7 | 0 | Indeterminada |

¹ Máximo sem exigir simultaneidade entre células com pelo menos três datas e em estratos com pelo menos cinco candidatas por grupo. A comparação exige ≥5 pares na mesma passagem e estrato. Os três últimos ensaios partem da segunda linha. O zero indica insuficiência de suporte.

O controlo físico exigiu a mesma LCZ conhecida, fracções construídas com diferença até 10 pontos percentuais e diferenças até 1 km em cada distância à água larga, aos canais e aos rios. A diferença foi positiva nos 16 blocos de KaTembe, distribuídos por oito regiões de 5 km e 19 datas. A tolerância adicional foi de 0,05 para cada índice. No norte continental, 12 blocos deram +1,73 °C com controlo físico e apenas um permaneceu com todos os controlos. Em KaNyaka nenhum bloco superou o controlo físico. Não extrapolar para células excluídas.

[Resultados por sector](matching.csv) · [Estratos por passagem](pairs.csv). As colunas ambientais em `pairs.csv` são diferenças absolutas médias entre os elementos dos pares. As contagens de eventos permitem reutilização em datas diferentes.

## 2. Dados e dependência entre variáveis

Em três épocas frescas processámos 256 cenas Sentinel-2 SR e 194 cenas Dynamic World, agrupadas por dia UTC. Na grelha municipal de 32 946 células terrestres, 32 615 tiveram suporte espectral em 2025, das quais 11 599 em KaTembe. Usámos o [Sentinel-2 harmonizado](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED), SCL 4 ou 5, e as médias de B8, B4 e B2 na grelha nativa de 20 m da B11. Exigiram-se três datas por subcélula e pelo menos 90% de suporte na célula de 100 m. A análise de pares usa as classes de NDVI de 10 m de 12A. Os modelos usam índices contínuos de 20 m e fracção construída de cada ano.

| Índice | Expressão adoptada |
|---|---|
| NDVI | (B8 − B4) / (B8 + B4) |
| NDMI | (B8 − B11) / (B8 + B11) |
| NDBI | (B11 − B8) / (B11 + B8) |
| BSI | (B11 + B4 − B8 − B2) / (B11 + B4 + B8 + B2) |

A soma NDMI + NDBI foi zero em todas as células com suporte. Excluímos NDBI dos modelos. Em KaTembe, em 2025, a correlação de Spearman foi −0,991 entre NDMI e BSI e +0,804 entre NDVI e NDMI. Estes índices partilham bandas e são muito dependentes entre si. A exigência de igualá-los restringe fortemente os extremos de NDVI. O [NDMI](https://www.usgs.gov/landsat-missions/normalized-difference-moisture-index) é sensível à água na vegetação. Não medimos directamente a humidade do solo. O BSI também não identifica inequivocamente solo exposto. [Estatísticas ópticas](optical.csv)

## 3. Validação espacial da construção

Comparou-se a classificação de pelo menos 10% de construção em Dynamic World com a presença de pelo menos um centróide de edifício detectado por [Google Open Buildings v3](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_Research_open-buildings_v3_polygons). Os dois produtos têm definições e datas diferentes. A amostra de 12A tem 30 células em cada classe de cada sector. Ponderámos pelo inverso da probabilidade de inclusão e calculámos o erro padrão amostral com correcção de população finita em cada estrato.

| Sector | Blocos de 2 km amostrados | Concordância ponderada a 0,75 | Erro padrão em pontos percentuais | Concordância no território a 0,75 | No território a 0,90 |
|---|---:|---:|---:|---:|---:|
| Norte | 43 | 96,33% | 1,65 | 93,98% | 56,07% |
| KaTembe | 29 | 85,15% | 5,25 | 82,33% | 78,82% |
| KaNyaka | 17 | 77,25% | 7,61 | 87,15% | 97,31% |

Uma concordância elevada pode decorrer de muitas ausências simultâneas, sobretudo na ilha. A variação no norte mostra a sensibilidade à confiança do detector. O erro padrão descreve a amostragem deste indicador, sem quantificar os erros dos sensores. A validação independente requer imagens autorizadas e interpretação externa. Não estavam disponíveis rótulos independentes. A amostra cega permanece intacta. [Amostra ponderada](sample.csv) · [Detecções por bloco](detector_blocks.csv)

## 4. Ensaio GeoAI em KaTembe

A resposta é a mediana sazonal dos desvios da temperatura de superfície em relação à mediana de KaTembe fora da zona de teste e da faixa de separação, na mesma passagem. Exigiram-se observações em pelo menos 30% da área de referência e três dias por célula. A referência provém de observações térmicas contemporâneas. O teste mede a capacidade de descrever diferenças espaciais relativas em épocas observadas. Não é uma previsão de temperatura absoluta, do ar ou do clima futuro.

O treino usou 2023 e 2025. A avaliação de 2026 excluiu do treino os próprios blocos de teste nos dois anos e as células próximas. As quatro partições cobriram 15 quadrículas de 5 km com 10 984 células avaliáveis em 11 739 (93,57%). Cada célula de teste entrou uma vez por distância. O ano de 2026 já tinha sido examinado em 12A. A avaliação é exploratória e a autocorrelação espacial impede tratar cada célula como réplica independente.

| Modelo | MAE a 1 km | MAE a 2 km | RMSE a 2 km | R² a 2 km |
|---|---:|---:|---:|---:|
| Desvio previsto igual a zero | 1,153 | 1,178 | 1,459 | −0,001 |
| Random Forest base | 1,019 | 1,066 | 1,355 | 0,136 |
| Random Forest base + NDMI e BSI | 0,736 | 0,781 | 0,993 | 0,536 |
| Random Forest completo | 0,732 | 0,794 | 1,016 | 0,515 |
| XGBoost base | 1,023 | 1,104 | 1,400 | 0,078 |
| XGBoost base + NDMI e BSI | 0,789 | 0,827 | 1,049 | 0,483 |
| XGBoost completo | 0,788 | 0,837 | 1,070 | 0,462 |

MAE é o erro absoluto médio e RMSE a raiz do erro quadrático médio, ambos em °C. A base inclui relevo, hidrografia, LCZ e fracção construída. O conjunto completo acrescenta NDVI, NDMI e BSI. Os dois algoritmos completos superaram a base e o desvio zero nas quatro partições, às duas distâncias. Os resultados são agregados por célula. A 1 km o Random Forest completo superou o zero em 13 das 15 quadrículas. Uma quadrícula continha uma única célula observada. A média municipal pode ocultar erros locais.

[Resultados por partição e globais](scores.csv) (`fold=-1` para o agregado) · [Regiões](regions.csv) · [Critérios](screen.csv) · [Separação espacial](partitions.csv) · [Referências térmicas](centres.csv)

### Sensibilidade e interpretação

A referência térmica muda ao aumentar a separação. Num teste posterior, mantivemos a referência de 2 km para as duas distâncias, em todos os anos. O Random Forest completo obteve MAE de 0,739 e 0,794 °C. Só acrescentar NDMI à base resultou em 0,744 e 0,776 °C. Usar NDMI e BSI produziu 0,744 e 0,781 °C. O ganho marginal do NDVI muda de sinal. As diferenças de poucos centésimos não demonstram superioridade estatística. [Referência fixa](fixed_reference.csv)

As contribuições TreeSHAP do XGBoost completo reconstruíram as previsões com erro máximo inferior a 0,000003 °C. A contribuição absoluta média de NDMI foi 0,411 °C a 1 km e 0,248 °C a 2 km. A distância à água larga contribuiu com 0,249 e 0,213 °C. A atribuição depende do modelo e da correlação entre preditores. Não representa o efeito físico de alterar uma variável. [Contribuições](shap.csv)

## 5. Decisão e reprodução

Recomenda-se comparar Random Forest base + NDMI com a variante completa num período ainda não usado no desenvolvimento, reservando também zonas inteiras. Investigar os erros costeiros, obter rótulos independentes da cobertura e verificar a estabilidade fora da época fresca. Não autorizar inferência causal, modelo operacional, SUHI ou processamento térmico histórico integral com estes resultados.

O [notebook](../../../notebooks/12b_environmental_drivers.ipynb) lê as tabelas sem autenticação. Para reproduzir a extracção é necessário o projecto Earth Engine configurado e os arquivos locais das etapas 07, 11B e 12A. A partir da raiz, com o ambiente activo, executar os comandos seguintes.

```powershell
python -m pip install -r requirements-drivers.txt
python -m pipeline.drivers_sources
python -m pipeline.drivers
python -m pipeline.drivers_sensitivity
python -m pipeline.drivers_figure
python -m pytest -q
```

Para repetir o cálculo principal preservando a saída usar `python -m pipeline.drivers --folder stage12b_repeticao`. A análise suplementar lê a pasta original. As 11 tabelas principais foram reproduzidas em duas execuções locais com as mesmas entradas. Os testes automatizados verificam as tabelas e as funções sem acesso à conta Earth Engine. Os hashes dos produtos suplementares constam do [registo adicional](supplement.json).

Fontes adicionais incluem [USGS Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2), [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2), [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1), [LCZ de Demuzere et al.](https://doi.org/10.5194/essd-14-3835-2022) e as camadas da [etapa 11B](../stage11b/relatorio_11b.md). Contains modified Copernicus Sentinel data (2023, 2025, 2026). Dados agregados de Google Research Open Buildings v3, Sirko et al. (2021), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
