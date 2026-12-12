# Ensaios de sensibilidade, sazonalidade e referência rural

Projecto GEO-RDI-2027-001. As análises de temperatura usam as cenas de 2025 da área de Maputo. A triagem rural inclui duas janelas Landsat 8 para detecção de mudanças de cobertura. Os notebooks 03–05 e os módulos Python associados registam os ensaios.

## Fontes e unidade de análise

| Dados | Identificador Earth Engine ou fonte | Utilização |
|---|---|---|
| Limites de Maputo | `projects/geoprocessamento-426809/assets/maputo_districts` | Sete distritos administrativos |
| Landsat 8 e 9 | `LANDSAT/LC08/C02/T1_L2`, `LANDSAT/LC09/C02/T1_L2` | LST, incerteza, distância a nuvens e reflectância |
| ESA WorldCover | `ESA/WorldCover/v100`, `ESA/WorldCover/v200` | Classes de cobertura do solo em 2020 e 2021 |
| JRC Global Surface Water | `JRC/GSW1_4/GlobalSurfaceWater` | Água de 12 meses para a terra elegível e extensão máxima para a triagem rural |
| SRTM | `USGS/SRTMGL1_003` | Altitude para a triagem ambiental |
| Natural Earth | Linha costeira 1:10m, versão do arquivo no manifesto | Proxy de exposição costeira |

As bandas ST_B10, ST_QA e ST_CDIST têm factores 0,00341802, 0,01 e 0,01, respectivamente. ST_B10 tem desvio de +149 K e é convertida em °C subtraindo 273,15. ST_QA fica em kelvin e ST_CDIST em quilómetros. A reflectância usa 0,0000275 e −0,2. [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2), [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2).

As operações de imagem são executadas no Earth Engine. A API Python extrai matrizes já alinhadas em EPSG:32736, com pixel de análise de 100 m e amostragem por vizinho mais próximo. NumPy resume os pixels extraídos e Matplotlib produz as figuras. As contagens de suporte distinguem uma célula sem observações de uma medição de temperatura. A resolução térmica efectiva não é inferida da dimensão da grelha.

## Sensibilidade e comparação sazonal

Os períodos vão de 1 de janeiro a 1 de abril e de 1 de junho a 1 de setembro de 2025, com fim exclusivo. O inventário contém IDs, instantes de aquisição UTC, sensor, WRS path/row e nível de processamento. Para LST, entram cenas L2SP. As regras fixas excluem preenchimento, nuvem dilatada, cirrus, nuvem, sombra, neve, água QA e saturação. Exigem ST_B10 nativa e disponibilidade comum de LST, ST_QA e índices com denominadores válidos. ST_CDIST também tem de estar disponível.

Em cada período, o ensaio cruza cinco limites superiores inclusivos de ST_QA (2–6 K), quatro limites inferiores inclusivos de ST_CDIST (0, 0,25, 0,5 e 1 km) e três contagens mínimas (1–3 cenas por célula). A configuração pré-especificada é 3 K, 1 km e três observações. As sensibilidades são avaliadas separadamente do protocolo. Nesta amostra, os 19 registos de janeiro–março e os 23 de junho–agosto têm datas UTC distintas dentro de cada período.

A cobertura administrativa usa as células cujos centros pertencem à área administrativa, amostradas no Earth Engine. A cobertura terrestre toma a área administrativa com classe WorldCover 2021 válida e diferente de 80 e exclui água de 12 meses no JRC. O denominador terrestre permanece fixo nas duas épocas. As estatísticas térmicas usam a distribuição espacial das medianas sazonais por célula terrestre elegível. O desvio-padrão é populacional e os percentis usam interpolação linear. A mediana espacial de ST_QA por célula descreve incerteza das observações retidas; não é um intervalo de confiança da mediana sazonal.

A distribuição de ST_QA é medida antes das máscaras comuns, depois delas e após os limiares de cada cenário. As comparações de temperatura incluem a intersecção das 60 configurações e a intersecção de cada cenário com 6 K, 1 km, três observações. Na comparação sazonal, a diferença é calculada célula a célula como junho–agosto menos janeiro–março. Suporte vazio fica sem estatísticas. A disponibilidade de céu limpo, hora de passagem, litoral e selecção espacial limitam a interpretação.

## Triagem rural exploratória

A faixa entre 5 e 30 km é calculada em EPSG:32736 fora do limite completo de Maputo. A precaução costeira usa [Natural Earth](https://www.naturalearthdata.com/downloads/10m-physical-vectors/), a altitude usa [SRTM](https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003) e a máscara de água usa [JRC](https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_GlobalSurfaceWater). As duas edições do WorldCover usam versões de processamento diferentes. A concordância da classe serve como filtro conservador. [WorldCover 2020](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v100), [WorldCover 2021](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v200).

1. Exigir classe concordante em floresta, arbusto, campo herbáceo ou agricultura. Rejeitar células de 100 m com subpixels de classe diferente ou excluída, incluindo construção, manguezal, zona húmida e água. Rejeitar água da extensão máxima JRC. Ausência de detecção no JRC não demonstra terreno seco.
2. Usar composições ópticas Landsat 8 de junho–agosto de 2018–2020 e de 2023–2025. Exigir três observações válidas em cada janela e variação absoluta ≤0,15 em NDVI e NDMI. O filtro óptico usa as máscaras fixas de nuvem, preenchimento, sombra, neve, água e saturação. A disponibilidade de LST não é exigida para o rastreio das mudanças.
3. Comparar altitude, distância costeira e NDMI recente com células vegetadas e estáveis de Maputo. Usar o intervalo p05–p95 com margens exploratórias de 50 m, 5 km e 0,05, respectivamente. A linha costeira à escala 1:10m é generalizada. NDMI é um proxy de humidade da superfície ou vegetação e é usado somente para verificar semelhança ambiental nesta triagem.
4. Agregar as células elegíveis em blocos alinhados de 1 km. Cada bloco precisa de pelo menos 50 células de 100 m qualificadas. O GeoJSON contém as pegadas qualificadas, que podem estar fragmentadas dentro do bloco.

A revisão científica deve verificar imagens recentes, usos agrícolas e regadio, fragmentação, vegetação, água sazonal, exposição costeira e disponibilidade térmica simultânea. A triagem não cobre por si só o clima, a urbanização subpixel ou alterações não detectadas pelos índices. Nenhuma pegada é adoptada como referência rural nesta fase.

## Reprodução e publicação

Os manifestos JSON identificam o projecto, Asset, parâmetros, versões, grelha, data UTC e hashes de código. Os inventários CSV identificam as cenas. Cada execução escreve os seus artefactos locais em `results/`. A [edição publicada dos resultados derivados](resultados-2025/README.md) inclui as tabelas, figuras e o relatório. As credenciais são geridas localmente pelo Earth Engine. O código e os notebooks de origem devem ser revistos sem outputs persistidos antes de publicar. As fontes reutilizáveis exigem registo de licença e atribuição. Os ensaios não desencadeiam a série de 2015–2026.
