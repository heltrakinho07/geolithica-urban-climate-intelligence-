# Etapa 12C · Um modelo de KaTembe funciona no norte de Maputo?

**GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001 · 13 de Dezembro de 2026**

**Recomendação — manter o estudo em Maputo e limitar a utilização dos modelos à investigação.** O Random Forest completo, escolhido antes do teste, melhorou a estimativa da temperatura relativa face ao desvio zero nos dois sectores e nos dois anos. O ganho no norte deixou de ser conclusivo quando se aumentou a dimensão dos blocos de incerteza de 5 para 10 km. Os erros voltaram a concentrar-se em locais semelhantes. A regressão linear com a base ambiental e o NDMI teve o menor erro médio nos quatro testes e merece avaliação confirmatória.

[Protocolo registado antes da consulta térmica de 2022](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/b3fc532c0a9f4a8d631004a48000849f2ae93ef6) · [Método](../../transfer-protocol.md) · [Notebook de revisão](../../../notebooks/12c_spatial_transfer.ipynb) · [Manifesto](manifest.json)

## 1. O que foi testado

Usámos Junho–Agosto de 2023 e 2025 para o ajuste. **2022** foi reservado para uma reconstrução retrospectiva e **2026** permite comparar com [12B](../stage12b/relatorio_12b.md). A nova consulta Earth Engine de 2022 incluiu 23 passagens Landsat, 74 cenas Sentinel-2 e 63 Dynamic World. A reserva abrangeu a resposta térmica. A região, a época e a máscara terrestre já tinham sido estudadas. O teste de 2022 não demonstra capacidade de previsão futura.

Em KaTembe repetimos as quatro partições espaciais de 5 km com separação mínima de 2 km. Para o norte, excluímos de todos os ajustes e referências qualquer centro de KaTembe a menos de 2 km de um centro terrestre do norte. Das 11 739 células de KaTembe restaram 11 535 potenciais centros de treino para transferência. A temperatura do norte só entrou na avaliação. KaNyaka permaneceu fora da modelação pela insuficiência de comparações nas etapas 12A e 12B.

O alvo é a mediana sazonal dos desvios diurnos da temperatura de superfície (LST) face à mediana da zona de treino na mesma passagem. Mantivemos ST_QA ≤3 K, ST_CDIST ≥1 km, cobertura mínima da zona de treino de 30% por passagem e três ou mais dias UTC distintos por célula. Os modelos usam informação óptica da própria época e a reconstrução depende de temperaturas contemporâneas da zona de treino. Avaliámos só células com observação válida e preditores completos. Não estimámos temperatura do ar, SUHI ou efeitos causais.

## 2. Desempenho fora do treino

Erros absolutos médios (MAE) em °C sobre as mesmas células de cada coluna. O desvio zero atribui a temperatura de referência à célula. O conjunto de base inclui relevo, distâncias hidrográficas, exposição à água, classe climática local (LCZ) e fracção construída. A versão completa inclui ainda NDVI, NDMI e BSI. A versão reduzida acrescenta à base apenas o índice espectral NDMI.

| Modelo | KaTembe 2022 | KaTembe 2026 | Norte 2022 | Norte 2026 |
|---|---:|---:|---:|---:|
| Desvio zero | 1,000 | 1,178 | 0,970 | 1,034 |
| Regressão linear completa | 0,718 | 0,785 | 0,768 | 0,721 |
| **Regressão linear base + NDMI** | **0,676** | **0,749** | **0,739** | **0,702** |
| Random Forest completo | 0,775 | 0,794 | 0,798 | 0,813 |
| Random Forest base + NDMI | 0,746 | 0,776 | 0,815 | 0,834 |
| XGBoost completo | 0,805 | 0,837 | 0,814 | 0,799 |
| XGBoost base + NDMI | 0,807 | 0,826 | 0,822 | 0,819 |

A regressão linear de mínimos quadrados exclui constantes e usa a LCZ modal do treino como categoria de referência, incluindo para classes ausentes do treino. Os modelos de árvores mantêm os parâmetros de 12B. A vantagem observada da regressão reduzida sobre Random Forest completo foi de 0,044 a 0,111 °C. Numa [comparação pareada posterior](linear_comparison.csv), os quatro intervalos de 95% por blocos de 5 km incluíram zero. A ordenação das médias é insuficiente para demonstrar superioridade consistente.

### Modelo principal definido no protocolo

| Sector e ano | Avaliadas / terra | Cobertura | MAE e intervalo de 95% (°C) | RMSE (°C) | Viés (°C) | R² |
|---|---:|---:|---:|---:|---:|---:|
| KaTembe 2022 | 10 897 / 11 739 | 92,83% | 0,775 [0,670 a 0,892] | 0,965 | −0,279 | 0,386 |
| KaTembe 2026 | 10 984 / 11 739 | 93,57% | 0,794 [0,650 a 0,991] | 1,016 | −0,139 | 0,515 |
| Norte 2022 | 11 798 / 16 709 | 70,61% | 0,798 [0,646 a 1,001] | 1,063 | +0,078 | 0,359 |
| Norte 2026 | 12 475 / 16 709 | 74,66% | 0,813 [0,659 a 1,010] | 1,059 | −0,184 | 0,339 |

O sinal é estimativa menos observação. RMSE é a raiz do erro quadrático médio. Em 2 000 reamostragens pareadas de quadrículas de 5 km, os limites inferiores do ganho de MAE sobre o desvio zero foram positivos. Os quatro testes cumpriram a [triagem experimental](screen.csv). Ao aumentar os blocos para 10 km sobram cinco regiões no norte e seis em KaTembe. No norte, os intervalos de ganho passam para [−0,025 a +0,252] °C em 2022 e [−0,078 a +0,337] °C em 2026. Em KaTembe o limite inferior permanece positivo nos dois anos. A incerteza é condicional aos ajustes, às datas disponíveis e à grelha. Há poucas regiões e dependência residual entre locais.

Como verificação complementar, os percentis 5 e 95 dos erros relativos de KaTembe em 2026 foram −1,793 e +1,554 °C. Subtraindo esses limites em ordem inversa à estimativa obtém-se uma faixa empírica de 3,347 °C de largura. Cobriu 92,89% das observações de KaTembe em 2022 e 88,29% e 89,52% das observações do norte em 2022 e 2026. Esta cobertura não é uma garantia por bairro. O valor de 2026 em KaTembe é de calibração.

[Métricas completas](scores.csv) · [Reamostragem espacial](intervals.csv) · [Cobertura dos intervalos](calibration.csv) · [Partições](partitions.csv) · [Referências por passagem](references.csv)

## 3. Onde falha a transferência

![Mapas sazonais de 2022 e 2026 com temperatura observada, reconstruída e erro](maps.png)

A LST observada é a mediana das temperaturas diárias válidas. Reconstituímos a temperatura em cada passagem somando o desvio estimado à mediana da zona de treino, nas mesmas datas observadas em cada célula. As diferenças entre medianas não têm de coincidir com a mediana das diferenças. Na escala absoluta o MAE foi 0,829 e 0,793 °C em KaTembe e 0,823 e 0,796 °C no norte, respectivamente em 2022 e 2026. Os mapas mostram o Random Forest completo. Não foi preenchida qualquer lacuna.

- **Costa.** No norte, a menos de 1 km de água larga ligada ao mar, houve suporte em apenas 428 de 2 234 células em 2022 e 572 em 2026. Os vieses relativos foram −0,426 e −0,622 °C. O desempenho observado no interior não representa automaticamente a faixa costeira.
- **Distritos e classes.** Os distritos 1101, 1102 e 1103 apresentaram R² local negativo em ambos os anos. Nas classes LCZ ausentes do treino, o R² foi −0,381 em 2022 e −0,582 em 2026. O R² local compara com a média observada nesse subconjunto. Pode ser negativo mesmo com um erro absoluto pequeno se a variabilidade local for baixa.
- **Persistência nas mesmas localizações.** Uma análise posterior encontrou 10 756 células comuns no norte e 10 693 em KaTembe. A correlação de Pearson entre os erros relativos dos dois anos foi 0,891 e 0,753. No norte, 1 247 células foram subestimadas em mais de 1 °C nos dois anos e 726 foram sobrestimadas nesse grau. A quadrícula UTM 911428 (este 455–460 km, norte 7 140–7 145 km) concentrou 539 subestimativas persistentes em 1 393 células comuns. Classes partilhadas, localização, modelo e processos ambientais podem contribuir para a persistência. Estes resultados não identificam uma causa.

[Resultados por distrito, costa, LCZ e região](subgroups.csv) · [Persistência dos erros](persistence.csv). O código de região é 10 000 vezes o índice este da quadrícula mais o índice norte. Em `persistence.csv`, −1 representa o sector inteiro.

## 4. Dependência espacial dos resíduos

![Incerteza por blocos e semivariogramas dos erros relativos](diagnostics.png)

Aplicámos o [I global de Moran](https://pro.arcgis.com/en/pro-app/latest/tool-reference/spatial-statistics/h-how-spatial-autocorrelation-moran-s-i-spatial-st.htm) aos erros relativos, com pesos binários simétricos entre vizinhos de lado, sem centros isolados. Usaram-se 999 permutações unilaterais e correcção de Holm para os quatro diagnósticos principais. O [semivariograma empírico](https://pro.arcgis.com/en/pro-app/latest/help/analysis/geostatistical-analyst/creating-empirical-semivariograms.htm) usa metade da média das diferenças quadráticas por classe de distância, sem duplicar pares.

| Sector | I em 2022 | I em 2026 | Semivariância a 100 m em 2022 / 2026 (°C²) | Classe até 10 km em 2022 / 2026 (°C²) |
|---|---:|---:|---:|---:|
| KaTembe | 0,719 | 0,757 | 0,228 / 0,232 | 0,984 / 1,180 |
| Norte | 0,826 | 0,816 | 0,183 / 0,182 | 1,492 / 1,353 |

Os quatro valores de p ajustados foram 0,004 sob a hipótese de erros permutáveis no espaço. Retirar as ligações entre partições de KaTembe deixou I em 0,724 e 0,758. Na regressão linear reduzida os valores descritivos variaram entre 0,714 e 0,822. O agrupamento persiste. Os semivariogramas não estabelecem uma distância única de independência. As faixas de exclusão de 2 km impedem treino imediatamente adjacente, sem garantir independência.

[Moran](moran.csv) · [Semivariogramas e números de pares](variogram.csv)

## 5. Decisão e reprodução

Recomenda-se conservar a regressão linear base + NDMI como referência de simplicidade e o Random Forest completo como candidato pré-definido. Antes de uso por bairro, investigar os erros persistentes com amostras independentes, rever classes ausentes do treino e reservar áreas costeiras inteiras para uma próxima avaliação. Os resultados não autorizam mapas operacionais sem observação local. A validação independente da classificação urbana, a referência rural e o processamento histórico integral permanecem pendentes.

Os GeoTIFF de [2022](surface_2022.tif) e [2026](surface_2026.tif) estão em EPSG:32736, 100 m e NoData −9999. As sete bandas são LST observada, LST reconstruída, erro da reconstrução, desvio observado, desvio estimado, erro relativo e dias válidos. As seis primeiras usam °C. [Tabela comprimida por célula](evaluated.csv.gz) · [Produtos suplementares](supplement.json).

Duas execuções locais reproduziram as tabelas e os rasters. Os resultados de 2026 de KaTembe para Random Forest e XGBoost completos reproduziram 12B em cada partição e no conjunto. Uma implementação independente da vizinhança verificou Moran e a primeira classe do semivariograma nos dados reais. Os testes verificam os produtos publicados sem autenticação.

Para executar desde as fontes, usar os arquivos locais de 07, 11B, 12A e 12B, a conta Earth Engine com acesso ao projecto e o ambiente do repositório. A extracção adicional fica isolada em `results/stage12c_cache`. O notebook de revisão usa apenas os resultados publicados.

```powershell
python -m pip install -r requirements-drivers.txt
python -m pipeline.transfer_sources
python -m pipeline.transfer
python -m pipeline.transfer_review
python -m pytest -q
```

Para repetir o ajuste numa pasta nova usar `python -m pipeline.transfer --folder stage12c_repeticao`. O módulo de revisão lê a execução original. O manifesto inclui hashes dos arquivos térmicos, versões e identificadores de 2022. Os restantes identificadores constam do [manifesto de 12B](../stage12b/manifest.json).

Fontes dos produtos derivados incluem USGS [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2), [Sentinel-2 SR](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED), [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1), [LCZ de Demuzere et al.](https://doi.org/10.5194/essd-14-3835-2022) e as camadas auxiliares de [11B](../stage11b/relatorio_11b.md). Contains modified Copernicus Sentinel data (2022, 2023, 2025, 2026).
