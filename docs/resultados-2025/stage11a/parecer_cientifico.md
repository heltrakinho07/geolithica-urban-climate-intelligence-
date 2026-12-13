# KaTembe · A referência rural permite estimar a ilha de calor de superfície?

**GEO-RDI-2027-001 · Parecer técnico 11A · 13 de Dezembro de 2026**

**Decisão recomendada — manter os sete blocos como candidatos e suspender a sua adopção como referência de KaTembe.** A disponibilidade de observações em Junho–Agosto de 2025 é reprodutível. A altitude, a exposição à água e a concentração geográfica deixam dúvidas materiais sobre o que explicaria uma diferença de temperatura. Esta auditoria não estimou a intensidade da ilha de calor de superfície (SUHII), nem o sinal ou a dimensão de um eventual viés.

## 1. O que resistiu à revisão

Verificaram-se os hashes dos 87 ficheiros de entrada do [estudo 10B](../stage10b/relatorio_referencias_externas.md) e reproduziu-se a pertença às máscaras originais a partir dos dados de trabalho. A concordância entre grelhas documentada na etapa anterior confirma consistência computacional. Ambas usam as mesmas fontes e grande parte dos mesmos algoritmos.

O cenário principal aplica ST_QA ≤ 3 K, ST_CDIST ≥ 1 km e pelo menos três datas UTC distintas por célula. Os factores de escala no código coincidem com os catálogos [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2). ST_QA mede incerteza do produto de temperatura. O limiar de 3 K não é um intervalo de confiança da SUHII. A falta de emissividade ASTER pode produzir lacunas persistentes, logo a população observada pode diferir sistematicamente do território.

Recalculei a simultaneidade nas duas épocas dos seis anos para DW2025_10, a variante de continuidade da auditoria. Cada passagem coincide em sensor, trajectória e data. O denominador urbano é de 2 995 células de 100 m com pelo menos 10% de fracção classificada como construída pelo Dynamic World e suporte suficiente. Uma célula pode incluir bastante vegetação. As áreas referem-se às células seleccionadas, sem equivalência directa à área impermeável.

| Junho–Agosto | Datas simultâneas | Células com ≥3 datas | Cobertura do alvo |
|---|---:|---:|---:|
| 2015 | 1 | 0 | 0,00% |
| 2018 | 3 | 1 408 | 47,01% |
| 2021 | 2 | 0 | 0,00% |
| 2023 | 9 | 2 672 | 89,22% |
| 2025 | 7 | 2 433 | 81,24% |
| 2026 | 6 | 2 587 | 86,38% |

Em 2025, exigir 5%, 30% ou 50% do alvo urbano por passagem mantém as sete datas. Com 80%, restam duas. Em Janeiro–Março de 2025 não houve pares no cenário principal. A cobertura de 81,24% descreve a época fresca sob céu suficientemente limpo. Não representa um ano inteiro nem permite extrapolar para os outros sectores.

A intersecção espacial das épocas frescas de 2023, 2025 e 2026 tem 2 426 células (81,00%). Nos seis anos é vazia. Esta intersecção fixa locais com pelo menos três datas em cada ano, sem igualar as datas entre anos. Os três anos recentes foram destacados após observar o suporte. A selecção original já usou a época fresca de 2025 e informação óptica até 2026. Nenhum destes resultados constitui teste prospectivo de uma tendência urbana. [Limiares por passagem](coverage_threshold.csv) · [Intersecções](common_cells_by_year.csv)

## 2. Onde a comparabilidade falha

A etapa 10B comparou **medianas de blocos rurais** com o intervalo P05–P95 das **áreas vegetadas do sector**, alargado por tolerâncias. A pergunta científica exige ainda confrontar a distribuição ambiental das células rurais com a das células construídas efectivamente observadas. As duas avaliações deram respostas diferentes.

![Altitude e distância à água nas células urbanas e nos três grupos rurais](environmental_support.png)

| Variável nas máscaras fixas | Mediana urbana | Mediana rural | Diferença padronizada |
|---|---:|---:|---:|
| Linha costeira Natural Earth | 2,23 km | 8,82 km | −5,92 |
| Água ligada ao mar, WorldCover 2021 | 2,14 km | 3,55 km | −1,16 |
| Altitude SRTM | 29 m | 8 m | +1,10 |
| Distância à rede fluvial | 1,48 km | 1,79 km | −0,54 |
| Declive | 1,39° | 1,13° | +0,16 |

A diferença padronizada usa a média urbana menos a rural dividida pela raiz da média das variâncias amostrais. É descritiva. Não se atribuíram graus de liberdade independentes a pixels vizinhos.

- **Linha costeira original.** A maior distância urbana é 7,01 km e a menor rural é 7,90 km. A separação mantém-se nas dez variantes urbanas. O P95 vegetado é 7,56 km. A margem de 3 km elevou o limite a 10,56 km e permitiu a entrada dos sete blocos. Com margens de 0, 1, 2 e 3 km, mantendo a grelha original, passam respectivamente 0, 3, 5 e 7 blocos.
- **Outra definição de exposição.** Amostrei [WorldCover 2020](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v100) e [2021](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v200) a 20 m via API Python do Earth Engine. Usei a maior componente de água permanente (classe 80) ligada ao bordo oriental oceânico, com vizinhança de oito células. Testei também a inclusão de mangais (95) apenas na superfície de proximidade. Os intervalos sobrepõem-se. A medida inclui braços estuarinos e rios conectados. A [linha Natural Earth](https://www.naturalearthdata.com/downloads/10m-physical-vectors/10m-coastline/) é generalizada. Nenhuma das variáveis mede directamente a circulação da brisa marítima.
- **Altitude.** Nas sete passagens, as medianas das células observadas são 29–30 m no alvo e 14 m na referência. A composição da amostra rural varia com a observabilidade. O [USGS descreve a influência de edifícios e copas no SRTM](https://www.usgs.gov/special-topics/significant-topographic-changes-in-the-united-states/science/accuracy-assessment). A diferença é um alerta para revisão topográfica, sem conversão automática em graus Celsius.

A escolha do fundo rural e o controlo da proximidade da água e da altitude têm implicações documentadas na [literatura sobre a heterogeneidade do território rural](https://doi.org/10.3390/rs16071232). A [análise de métodos em 31 cidades](https://www.sciencedirect.com/science/article/pii/S1470160X1830044X) também justifica testar a definição rural. Não se transferiram magnitudes ou limiares desses estudos para Maputo. [Distribuições](balance.csv) · [Sete passagens](by_pass.csv)

## 3. Quantas células encontram um possível par nas mesmas datas?

Para cada célula urbana válida procurei uma célula rural válida na **mesma passagem** que respeitasse simultaneamente limites de diferença de proximidade à água, altitude, declive (4°) e distância aos rios (4 km). Exigi três datas distintas. O segundo ensaio exige candidatos em dois grupos espaciais na mesma passagem. A célula rural pode ser reutilizada e pode mudar entre datas. É um limite superior de viabilidade para cada regra, sem garantia de equilíbrio, área rural suficiente por par ou independência.

| Distância usada | Tolerância de distância e altitude | ≥1 grupo | ≥2 grupos |
|---|---|---:|---:|
| Natural Earth | 3 km e 30 m | 160 (5,34%) | 147 (4,91%) |
| Natural Earth | 1 km e 10 m | 1 (0,03%) | 0 |
| Água conectada 2021 | 3 km e 30 m | 2 431 (81,17%) | 2 395 (79,97%) |
| Água conectada 2021 | 1 km e 10 m | 1 545 (51,59%) | 201 (6,71%) |
| Água conectada 2020 | 1 km e 10 m | 1 627 (54,32%) | 198 (6,61%) |

O denominador é sempre 2 995. Estes limites foram escolhidos para diagnóstico após a triagem. O teste de 3 km e 30 m aplica as magnitudes da margem 10B directamente aos pares, uma regra diferente da aplicada às medianas. O valor de 5,34% não substitui a cobertura térmica de 81,24%. A variação entre definições impede adoptar a que produz mais pares sem justificação física prévia. [Resultados completos](joint_support.csv)

## 4. Concentração espacial e estabilidade da escolha

O grupo A tem quatro quadrículas contíguas e 170 células, o B tem duas e 63 e o C tem uma e 33. A representa 70,54–72,96% das células rurais válidas por passagem. A concentração equivale a 1,65–1,76 grupos de igual peso, calculada por 1/Σp² com p igual à fracção de células válidas de cada grupo. O índice não é tamanho amostral estatístico. Sem A sobram 96 células. A perda de todas as passagens resulta necessariamente do mínimo de 100, mesmo com boa visibilidade. Por si só, essa perda não prova que os blocos próximos sejam ambientalmente inferiores. [Medianas por grupo](cluster_medians.csv) · [Contribuições](../stage10b/cluster_support_2025.csv)

| Deslocamento da origem das quadrículas | Células de KaTembe | Comuns à máscara inicial | Intersecção / união |
|---|---:|---:|---:|
| Original | 266 | 266 | 1,000 |
| 500 m este | 314 | 111 | 0,237 |
| 500 m norte | 354 | 220 | 0,550 |
| 500 m em ambos os eixos | 334 | 139 | 0,302 |

Apenas a partição em blocos mudou. Preservaram-se os centros de 100 m, a união de candidatos e as regras. O Norte obtém um bloco de 25 ou 27 células em duas origens alternativas, ainda insuficiente. KaNyaka fica sem blocos nos quatro ensaios. A totalidade dos 236 blocos insulares de dimensão suficiente na análise inicial falhou a distância fluvial. A [rede HydroSHEDS utilizada](https://developers.google.com/earth-engine/datasets/catalog/WWF_HydroSHEDS_v1_FreeFlowingRivers) tem resolução aproximada de 500 m. Rever a pertinência ecológica da variável para uma ilha e a representação de drenagem local antes de concluir ausência de alternativas. [Sensibilidade espacial](grid_sensitivity.csv)

## 5. Inspecção óptica complementar

![Composições ópticas dos três grupos em 2024](sentinel_review.png)

Nas imagens de 2024, o grupo A atravessa faixas lineares com tonalidades distintas em terreno baixo. B apresenta um mosaico de vegetação e traçados regulares na envolvente. C fica próximo de um canal sinuoso e superfícies claras. São sinais para orientar inspecção e amostragem. As imagens não permitem classificar com segurança drenagem, uso agrícola ou construções isoladas.

Para cada janela de 5 × 5 km usei medianas por banda de [Sentinel-2 SR harmonizado](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED), com uma observação por dia e classes SCL 4, 5 e 6. A cor usa raiz quadrada da reflectância dividida por 0,26, limitada a [0, 1] apenas para visualização. Os 6 650 pontos da grelha de 20 m dentro das máscaras tiveram pelo menos três datas válidas em cada época. Nenhum foi classificado como água pela SCL nessas datas. Inundação breve, solo sazonalmente saturado e zonas húmidas não ficam excluídos. O [JRC v1.4](https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_GlobalSurfaceWater) termina em 2021. [Dynamic World](https://developers.google.com/earth-engine/datasets/catalog/GOOGLE_DYNAMICWORLD_V1) usa Sentinel-2 e já entrou na selecção. A inspecção não constitui validação independente. [Contagens](sentinel_review.csv)

## 6. Decisão científica e plano de confirmação

1. Manter como resultado defensável a disponibilidade térmica do alvo fixo e as limitações da selecção. Não atribuir uma diferença à urbanização com estes sete blocos. Manter as configurações A e B como sensibilidade e o cenário principal como referência de qualidade.
2. Antes de consultar temperaturas, definir separadamente exposição à baía ou oceano e proximidade a canais ou estuários. Verificar terreno e drenagem dos três grupos com outra fonte altimétrica, cartografia local, radar ou observação de campo. Inspeccionar também a fracção construída urbana com rótulos independentes.
3. Reabrir a procura a partir do universo terrestre anterior ao filtro térmico de 2025. Fixar as regras de correspondência ambiental, distribuição por grupos, tratamento de áreas sem par e critérios de aceitação antes de verificar o suporte num período reservado. Documentar se a inferência se restringe a um subconjunto de KaTembe. Não escolher a origem da grelha, a métrica hídrica ou o limiar pelos melhores resultados observados.
4. Manter a série histórica integral e a SUHI suspensas. Um contraste interno de KaTembe continua a ser outra pergunta científica. A comparação entre vegetação e construção dentro do município não deve receber automaticamente a interpretação de SUHI externa.

## Reprodução

Usar os arquivos locais originais das [etapas anteriores](../../expanded-validation.md), a API Python autenticada e o ambiente do projecto. Executar `python -m pipeline.scientific_audit` na raiz. Se já existir uma execução, indicar uma pasta nova com `--folder stage11a_repeticao`. As consultas adicionais são WorldCover e Sentinel-2. As análises térmicas usam os níveis QA arquivados de seis anos. Não há preenchimento de lacunas, selecção por LST ou aprovação de referência. O [manifesto](audit_manifest.json) regista as fontes, IDs, parâmetros de execução, versões e hashes das tabelas e figuras. A decisão e a interpretação visual deste parecer são revisão científica escrita separadamente.
