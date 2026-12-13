# Etapa 12D · A vizinhança melhora a estimativa da temperatura de superfície em Maputo?

GEO-RDI-2027-001 · GEOLÍTHICA Urban Climate Intelligence · 13 de Dezembro de 2026

**Decisão científica — manter a regressão linear com NDMI como referência experimental.** O modelo espacial de 500 m falhou os [critérios publicados antes da extracção térmica de 2024](../../spatial-drivers-protocol.md) nos dois sectores. Em KaTembe, o erro aumentou mesmo após retirar qualquer bloco de avaliação. No norte, o ganho foi pequeno e mudou de sinal conforme o bloco retirado. A dependência espacial dos erros persiste. Os resultados sustentam a continuação da investigação em Maputo, com atenção especial à costa. Não sustentam estimativas operacionais por bairro, aprovação de referência rural ou cálculo de SUHI.

[Notebook de revisão](../../../notebooks/12d_spatial_drivers.ipynb) · [Decisão](decision.csv) · [Métricas](scores.csv) · [Intervalos](intervals.csv) · [Inventário e versões](manifest.json)

## 1. Teste principal em Junho–Agosto de 2024

A resposta é a diferença entre a temperatura de superfície Landsat e a mediana simultânea da área de treino, agregada primeiro por dia e depois por estação. Os erros são estimativa menos observação. O ganho é o erro absoluto médio (MAE) da regressão linear menos o MAE do candidato. Um valor positivo indica melhoria. Todas as comparações principais usam as mesmas células em cada teste.

| Sector | Células avaliadas / elegíveis | Cobertura | MAE linear | MAE espacial | Ganho em °C | Intervalo de 95% a 5 km | Intervalo a 10 km |
|---|---:|---:|---:|---:|---:|---:|---:|
| Norte continental | 10 899 / 16 709 | 65,23% | 0,7115 | 0,7065 | +0,0050 | −0,0293 a +0,0256 | −0,0285 a +0,0218 |
| KaTembe | 10 863 / 11 739 | 92,54% | 0,7469 | 0,7885 | −0,0416 | −0,0906 a −0,0106 | −0,1219 a −0,0157 |

| Sector | Modelo | RMSE em °C | Viés em °C | R² | I de Moran dos erros |
|---|---|---:|---:|---:|---:|
| Norte | Linear | 0,920 | +0,334 | 0,367 | 0,771 |
| Norte | Espacial | 0,936 | +0,382 | 0,344 | 0,773 |
| KaTembe | Linear | 0,953 | −0,244 | 0,575 | 0,740 |
| KaTembe | Espacial | 0,993 | −0,103 | 0,540 | 0,756 |

Em KaTembe, o viés médio aproximou-se de zero enquanto o erro absoluto aumentou. No norte, a pequena redução do MAE coexistiu com um aumento do RMSE e do viés. **Os dois sectores atingiram os mínimos de cobertura, número de blocos e R² positivo.** Ambos falharam a melhoria mínima de 0,05 °C, os limites inferiores positivos nas duas escalas, a redução de Moran e o ganho em 2026. Em 2022 o ganho foi +0,0068 °C no norte e −0,0082 °C em KaTembe. Em 2026 foi −0,0214 e −0,0458 °C, respectivamente.

![Ganho pareado por sector e ano](gain.png)

## 2. O que a média esconde

![Erros de 2024 e mudança no erro absoluto](errors.png)

- **Costa.** A menos de 1 km de água larga conectada ao oceano, incluindo a baía, avaliaram-se 268 de 2 234 células no norte (12,0%) e 1 196 de 1 629 em KaTembe (73,4%). O erro aumentou 0,091 e 0,077 °C, respectivamente. No interior do norte a cobertura foi 73,4%. A média do norte representa sobretudo esse interior. O cinzento indica células da máscara elegível sem estimativa no teste. A linha de costa é uma aproximação estática, sujeita a mistura de superfícies e marés.
- **Erros persistentes.** Agrupámos células pelo erro da floresta aleatória completa de [12C](../stage12c/relatorio_12c.md) acima de +1 °C ou abaixo de −1 °C tanto em 2022 como em 2026. No norte, nas 675 células antes sobrestimadas, o MAE de 2024 subiu de 1,636 para 1,754 °C. Nas 1 189 antes subestimadas caiu de 0,930 para 0,778 °C. São diagnósticos retrospectivos por grupos definidos a partir de erros anteriores. [Resultados por grupo, distrito e bloco](areas.csv).
- **Dependência espacial.** Usámos pesos binários para vizinhos de lado a 100 m, excluindo isolados. Nos quatro testes principais, p unilateral de permutação = 0,001 com 999 permutações. Isto descreve concentração espacial face à permutação aleatória de valores. Não testa uma diferença entre modelos. A [semivariância](variogram.csv) do candidato em KaTembe passou de 0,228 °C² a 100 m para 1,085 °C² na classe que termina em 5 km. [I de Moran](moran.csv).

### Verificações adicionais após observar os resultados

Estas análises de sensibilidade mantêm fixos o ajuste e o critério de decisão. Ao [retirar uma quadrícula de avaliação de cada vez](influence.csv), o ganho no norte variou de −0,0066 a +0,0093 °C a 5 km e de −0,0078 a +0,0129 °C a 10 km. Em KaTembe variou de −0,0525 a −0,0209 °C e de −0,0561 a −0,0203 °C. Ao excluir arestas entre partições, [Moran em KaTembe](within_fold.csv) continuou a aumentar de 0,739 para 0,756.

A [auditoria por classe WorldCover 2021](subsets.csv) confirmou a ausência de centros da classe 80 (água permanente) na máscara elegível. Retirar zonas húmidas herbáceas e manguezais apenas da avaliação produziu ganhos de +0,0057 °C no norte e −0,0377 °C em KaTembe. Sobre a classe construída os ganhos foram +0,0313 e −0,0633 °C. Os subconjuntos sobrepõem-se. A classificação de um centro não garante homogeneidade dentro dos 100 m.

## 3. Desenho experimental e limites de interpretação

O [protocolo](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/d9d9c6594169e7377c5fa8b6bce524f5a7106233) antecedeu a nova extracção de LST. O suporte térmico de 2024 já tinha sido examinado em 11B. O teste de 2024 é uma reconstrução retrospectiva entre dois anos de ajuste. 2022 e 2026 já foram avaliados em 12C. KaNyaka continua excluída pelas limitações de suporte de 12A. Não houve validação de campo nem amostragem de toda a série histórica.

1. **Dados.** API Python do Earth Engine no projecto `geoprocessamento-426809`, asset `projects/geoprocessamento-426809/assets/maputo_districts`. Grelha herdada de 100 m, UTM 36S, máscara de WorldCover e água permanente JRC. Em 2024 foram consultadas 22 passagens Landsat 8/9 em 22 datas, 77 cenas Sentinel-2 e 58 Dynamic World. Mantivemos ST_QA ≤3 K, distância à nuvem ≥1 km, máscaras de qualidade da etapa 07 e pelo menos três dias por célula. Exigimos suporte óptico ≥90% para ambos os produtos. Sem interpolação das lacunas.
2. **Referência por passagem.** Exigimos ≥30% de cobertura do território de treino reservado para a referência em cada partição. A mediana usa só esses locais, inclusive nas datas de teste. Combinámos eventuais passagens do mesmo dia antes da mediana sazonal. Em 2024 admitiram-se 18 passagens para o norte e 16 a 20 em KaTembe, consoante a partição. Medianas de oito e doze dias por célula avaliada, respectivamente. [Admissão e medianas por passagem](references.csv). A referência varia entre partições. O mosaico mede desempenho fora do treino e não tem uma origem térmica municipal única.
3. **Separação.** Coeficientes ajustados só em KaTembe em 2023 e 2025. Retirámos os centros de treino a menos de 2 km de qualquer centro de teste, em todos os anos. Quatro partições espaciais de KaTembe, com atribuição `(floor(x/L) + 2 floor(y/L)) mod 4`. O norte foi sempre reservado por inteiro. As covariáveis contemporâneas do destino estão disponíveis na reconstrução. O modelo não usa temperaturas dos vizinhos. [Partições](splits.csv) · [Suporte por modelo](support.csv).
4. **Incerteza.** Reamostragem pareada de todos os blocos ocupados, 2 000 repetições, percentis 2,5 e 97,5, ponderação pelo número de células, semente base 12027. Norte e KaTembe têm 11 e 15 blocos de 5 km, dos quais 11 e 13 com ≥30 células, e apenas cinco e seis blocos de 10 km. A incerteza é condicional aos locais observados e aos ajustes. Poucos blocos, dependência entre blocos, selecção de dias sem nuvens e partilha de áreas de treino limitam a generalização. Os intervalos não propagam a incerteza instrumental, das datas ou do novo ajuste.

## 4. Morfologia, ambiente e escala

A referência linear de 12C usa elevação, declive, distâncias a água larga, canais e rios, exposição oceânica, fracção construída, classes climáticas locais e NDMI. A regressão ridge padroniza as variáveis no treino, omite constantes e a classe modal e usa penalização de 0,01 vezes o número de linhas de treino, com intercepto livre. A variante local acrescenta altura média e logaritmo de um mais o número de centróides detectados por hectare nominal. A regressão espacial SLX acrescenta médias de NDMI, fracção construída, densidade bruta e altura, mais o desvio-padrão da altura. Exclui o próprio centro e exige pelo menos cinco vizinhos completos e 80% dos vizinhos terrestres do sector no raio especificado.

| MAE em 2024, °C | Linear | Ridge | Morfologia local | SLX 500 m | SLX 1 km |
|---|---:|---:|---:|---:|---:|
| Norte | 0,712 | 0,711 | 0,727 | 0,707 | 0,764 |
| KaTembe | 0,747 | 0,748 | 0,748 | 0,789 | 0,842 |

A mediana da altura GHSL foi 6,46 m no norte e 0 m em KaTembe. A mediana das detecções Open Buildings com confiança ≥0,75 foi 14 e 0 por hectare. A transferência confronta territórios com distribuições distintas. Um zero de detecção pode reflectir omissão. A altura de 2018 e as detecções produzidas em 2023 têm idades distintas das observações anuais. [Inventário ambiental](environment.csv).

**Sensibilidade espacial em KaTembe.** A largura dos blocos de validação muda a área de ajuste, as passagens admitidas e a própria referência térmica. Mantivemos a separação de 2 km.

| Largura | Células de treino por ano e partição | Teste em 2024 | MAE linear | MAE SLX 500 m | R² SLX |
|---|---:|---:|---:|---:|---:|
| 3 km | 146–529 | 10 768 | 1,375 | 1,723 | −1,927 |
| 5 km | 2 331–3 100 | 10 863 | 0,747 | 0,789 | 0,540 |
| 8 km | 4 211–7 769 | 10 863 | 0,808 | 0,775 | 0,534 |

Todos os desenhos cumpriram o mínimo técnico de 100 células por ano e partição. Aos 3 km a redução extrema do treino coincidiu com R² negativo nos três anos de teste. O sinal do ganho inverteu-se aos 8 km. A escolha retrospectiva dessa largura produziria uma avaliação optimista.

### Extensões exploratórias

Cada extensão foi comparada ao SLX de 500 m reajustado nas mesmas linhas de treino e de teste disponíveis para essa variável. A tabela apresenta ganhos incrementais sobre essa base em 2024. As extensões têm suportes diferentes e não são directamente ordenáveis.

| Variável | Norte, n | Ganho em °C | KaTembe, n | Ganho em °C |
|---|---:|---:|---:|---:|
| Albedo | 10 899 | −0,0214 | 10 863 | −0,0625 |
| Evapotranspiração | 8 485 | +0,0006 | 10 440 | −0,0129 |
| Humidade antecedente | 10 090 | −0,0458 | 10 863 | −0,0749 |
| Vento projectado e variação | 10 090 | −0,0601 | 10 863 | −0,0973 |

- **Albedo.** Mediana do albedo de onda curta de céu negro MCD43A3, factor 0,001, qualidade obrigatória zero e valores em [0,1]. Pelo menos três das 92 datas centrais. As janelas de 16 dias sobrepõem-se e podem incluir dias fora da estação.
- **Evapotranspiração.** MOD16A2 regular, média das taxas diárias não negativas, factor 0,1 dividido por oito, em mm/dia, MODLAND 0 e SCF 0 ou 1. Pelo menos três dos onze intervalos completos de oito dias. Em 2024 o produto cobriu inicialmente 12 637 das 16 709 células do norte. Restaram 8 485 após conjugação com os demais dados, correspondentes a 468 pixels MODIS. O albedo usou 599 pixels no mesmo teste. Os produtos MODIS têm resolução nominal de 500 m. A atribuição à grelha de 100 m não aumenta a informação independente.
- **ERA5-Land.** Média da humidade volumétrica de 0–7 cm às 06 UTC nos três dias anteriores. Vento a 10 m às 07 UTC projectado da água larga mais próxima para terra e diferença face à 01 UTC. As aquisições Landsat de 2024 ocorreram entre 07h42 e 07h50 UTC. Usámos medianas em pelo menos três dias distintos com suporte térmico por célula. Observações às 07 UTC precedem a passagem. A grelha distribuída de 0,1° forneceu apenas seis pixels no teste do norte e três a cinco por partição de KaTembe. É insuficiente para identificar brisas marítimas locais. A direcção projectada varia com a geometria da baía. Nenhum destes resultados estima efeitos causais.

## 5. Reprodução e controlo de qualidade

A [reprodução da regressão linear de 12C](reproduction.csv) verificou 46 154 pares célula-ano em cinco partições antes de exigir suporte de vizinhança. A diferença máxima nas estimativas foi inferior a 10⁻⁶ °C. Repetimos o ajuste a partir dos mesmos arquivos locais e comparámos byte a byte 21 produtos, incluindo as estimativas, tabelas, mapas e diagnósticos adicionais. Os manifestos registam a execução e podem diferir entre repetições. As versões exactas, os identificadores de imagens e os hashes estão no [manifesto](manifest.json), [suplemento](supplement.json) e [auditoria](audit.json). Os hashes dos módulos reflectem os finais de linha do Windows.

Para a auditoria sem Earth Engine, executar `python -m pytest -q` após instalar `requirements.txt` ou abrir o [notebook](../../../notebooks/12d_spatial_drivers.ipynb) num ambiente Jupyter com pandas e NumPy. As [estimativas principais](estimates.csv.gz) e [extensões emparelhadas](extension_estimates.csv.gz) permitem recalcular métricas. Os GeoTIFF de [2022](relative_2022.tif), [2024](relative_2024.tif) e [2026](relative_2026.tif) guardam seis bandas em °C, pela ordem LST relativa, linear, SLX 500 m, erro linear, erro SLX e redução do erro absoluto. NoData = −9999.

Para repetir desde as fontes, usar a conta com acesso ao asset e os arquivos de 07 e 11B–12C indicados em [12C](../stage12c/relatorio_12c.md). O repositório publica produtos derivados e exclui credenciais, o asset administrativo e os arquivos brutos. Executar a primeira linha de extracção apenas se ainda não houver inventário de 2024 em `results/stage12d_cache`. Para outra execução, mudar o nome da pasta nos três últimos módulos.

```powershell
python -m pip install -r requirements-drivers.txt
python -m pipeline.spatial_year
python -m pipeline.spatial_environment
python -m pipeline.spatial_experiment --folder stage12d_final
python -m pipeline.spatial_review --folder stage12d_final
python -m pipeline.spatial_audit --folder stage12d_final
python -m pytest -q
```

**Prioridade científica.** Investigar a perda de observações na faixa costeira do norte por data, máscara, emissividade e classe de superfície. Definir um novo teste independente antes de escolher outro modelo. Uma avaliação da circulação marítima exigiria observações de vento costeiro e interior com resolução temporal adequada.

## 6. Dados e créditos

- USGS [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2), [Sentinel-2 SR](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED) e [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1). Contains modified Copernicus Sentinel data (2022–2026).
- Comissão Europeia, JRC, Pesaresi e Politis (2023), [GHS-BUILT-H R2023A](https://doi.org/10.2905/85005901-3A49-48DD-9D19-6261354F56FE). Google Research, Sirko et al., [Open Buildings v3](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_Research_open-buildings_v3_polygons), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), contagens agregadas. [LCZ de Demuzere et al.](https://doi.org/10.5194/essd-14-3835-2022), ESA WorldCover 2021, SRTM e JRC Global Surface Water conforme [12A](../stage12a/relatorio_12a.md) e [11B](../stage11b/relatorio_11b.md).
- NASA LP DAAC, Schaaf e Wang, [MCD43A3 v061](https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD43A3), e Running et al., [MOD16A2 v061](https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD16A2).
- Copernicus Climate Change Service, ECMWF, [ERA5-Land horário](https://doi.org/10.24381/cds.e2161bac), [catálogo Earth Engine](https://developers.google.com/earth-engine/datasets/catalog/ECMWF_ERA5_LAND_HOURLY). Contains modified Copernicus Climate Change Service information (2026). A Comissão Europeia e o ECMWF não são responsáveis pela utilização destes dados.
