# Relatório para decisão científica sobre as referências rurais de Maputo

GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001

Etapas 06 a 08 · execução em 12 de dezembro de 2026 · API Python do Google Earth Engine

## Decisão recomendada

**Manter o piloto SUHI 2025 em espera e rever a prospecção rural.** Sete blocos passaram o rastreio ambiental, com 325 células de núcleo fixo. Em 2025, essas células tiveram cobertura de cenas L2SP, mas não disponibilizaram ST_B10 nem ST_EMIS. Nenhum conjunto proposto tem passagens simultâneas nas quais se possa calcular uma média rural com os critérios do piloto.

Para a próxima revisão, usar a presença de LST nativa e o suporte simultâneo como critérios de disponibilidade antes da comparação ambiental. Voltar primeiro aos blocos com dados térmicos e registar qualquer alteração aos critérios de localização ou aos intervalos ambientais. Se um sector continuar sem referência comparável, manter essa lacuna no desenho do estudo. Conservar a independência da selecção face aos valores de temperatura.

## Preservação e concentração dos blocos

O inventário contém **125 blocos e 84,52 km² originais**. O rastreio histórico deixou **55,51 km²** de núcleo estável antes de aplicar os critérios de dimensão, localização e semelhança dos blocos. Sete blocos originais continham alguma evidência de construção no histórico Dynamic World. O inventário retém todos os blocos, as suas áreas antes e depois da triagem, altitude, declive, distâncias à costa, rios e construção, classes WorldCover 2020/2021 e indicadores de estabilidade Landsat, Sentinel-2 e Dynamic World.

| Etapa anterior, do notebook 05 | Células a sul | Células a norte | Proporção a sul |
|---|---:|---:|---:|
| Faixa de prospecção | 353 409 | 333 767 | 51,43% |
| Cobertura estável com apoio óptico | 39 957 | 12 442 | 76,26% |
| Correspondência ambiental inicial | 18 156 | 1 966 | 90,23% |
| Pegadas nos blocos finais | 8 398 | 54 | 99,36% |

A divisão usa o extremo meridional do sector continental norte (7 126 000 m em EPSG:32736). A concentração já aumenta no filtro de estabilidade da cobertura, acentua-se na comparação ambiental e cresce de novo quando é exigida área suficiente por bloco. Esta decomposição mede onde se perde área. A faixa inicial inclui mar e os percentuais não identificam, por si, a causa da diferença de cobertura do solo.

Por proximidade, há um bloco para o sector continental norte, 75 para KaTembe e 49 para KaNyaka. O quadro de decisão associa cada exclusão a critérios explícitos. A distância à rede fluvial ficou fora do intervalo de KaNyaka nos 49 blocos mais próximos desse sector. Em KaTembe, o núcleo insuficiente, o NDMI, a distância à costa e a composição foram motivos recorrentes.

## Conjuntos de referência e viabilidade de 2025

| Conjunto | Blocos | Área fixa | Decisão para revisão |
|---|---:|---:|---|
| REF_GLOBAL | 7 | 3,25 km² | Provisório ambiental, sem LST nativa em 2025 |
| REF_NORTH | 1 | 0,50 km² | Provisório ambiental, sem LST nativa e abaixo das 100 células do piloto |
| REF_SOUTH | 6 | 2,75 km² | Provisório ambiental, sem LST nativa em 2025 |
| REF_ISLAND | 0 | 0,00 km² | Indisponível com os critérios do sector |
| REF_NATURAL | 7 | 3,25 km² | Coincide com o conjunto global, sem LST nativa em 2025 |
| REF_AGRICULTURAL | 0 | 0,00 km² | Sem células agrícolas no conjunto comparável |

O bloco 83 corresponde ao Norte; os blocos 46, 47, 50, 52, 57 e 74 correspondem a KaTembe. O resultado mede semelhança ambiental e não constitui aprovação da referência. O cruzamento por bloco usa 30% de cobertura rural e 5% no sector terrestre na mesma passagem; o piloto, para a referência agregada, mantém a exigência de pelo menos 100 células e 50% de cobertura rural.

Em REF_GLOBAL houve **3 250 pares célula–passagem L2SP em janeiro–março de 2025** e **3 900 em junho–agosto**, com zero observações de ST_EMIS ou ST_B10 nos dois períodos. Uma consulta independente às bandas nativas das cenas Landsat 9 de junho–agosto confirmou contagens máximas de zero na pegada fixa. Nos doze períodos estudados contam-se **29 900 pares L2SP** e apenas **15 pares com ST_EMIS e ST_B10 nativas**, em junho–agosto de 2015 e 2023. O padrão é compatível com uma lacuna persistente do produto associada à emissividade. A atribuição à fonte ASTER GED requer confirmação adicional da cobertura auxiliar. [USGS sobre lacunas de emissividade no Landsat Collection 2](https://www.usgs.gov/landsat-missions/landsat-collection-2-surface-temperature-data-gaps-due-missing-aster-ged).

Há dados térmicos em parte do conjunto mais amplo: das 5 551 células do núcleo histórico dos 125 blocos, 1 108 em janeiro–março e 4 636 em junho–agosto tiveram três passagens no cenário B. Esses pixels constituem uma base para revisão da correspondência ambiental. Eles abrangem blocos com critérios de semelhança ainda por resolver.

## Robustez térmica em seis anos

As 181 cenas produziram **180 passagens**, agrupadas por sensor, data UTC e trajectória WRS. A deduplicação reuniu duas linhas sobrepostas em janeiro–março de 2015. As percentagens abaixo usam 32 946 células terrestres municipais e três passagens mínimas. Principal usa 3 K e 1 km. A usa 5 K e 1 km. B usa 5 K e 0,5 km.

| Ano | Jan–mar principal | Jan–mar A | Jan–mar B | Jun–ago principal | Jun–ago A | Jun–ago B |
|---|---:|---:|---:|---:|---:|---:|
| 2015 | 0,00% | 3,24% | 16,25% | 25,34% | 35,24% | 50,50% |
| 2018 | 3,56% | 31,86% | 64,25% | 42,43% | 52,69% | 62,04% |
| 2021 | 10,03% | 69,19% | 82,23% | 35,01% | 50,30% | 69,73% |
| 2023 | 67,89% | 89,73% | 96,40% | 87,36% | 93,13% | 96,50% |
| 2025 | 0,00% | 25,93% | 51,10% | 68,90% | 79,37% | 90,09% |
| 2026 | 15,29% | 39,20% | 59,21% | 83,28% | 92,05% | 96,09% |

O cenário principal reproduz a cobertura terrestre do ensaio 2025. Em junho–agosto de 2025, A e principal partilham 22 699 células e 205 362 pares célula–passagem nessas células. A diferença de mediana no mesmo par foi 0,00 °C. Nas mesmas células, deixando cada máscara usar as passagens elegíveis próprias, a diferença média das composições A menos principal foi −0,158 °C. A análise distingue o efeito da selecção das datas do controlo de identidade do pixel e da passagem.

No principal, as comparações entre anos em janeiro–março não têm suporte comum com 2025. Em junho–agosto, 7 221 células de 2015 e 16 865 de 2026 têm pelo menos três janelas de 16 dias em comum com 2025, entre outros resultados registados. Essas diferenças descrevem os subconjuntos observados e não são uma estimativa de tendência histórica para toda a cidade.

Em 25 632 das 32 946 células terrestres municipais, o cenário principal falhou em pelo menos seis períodos. A categoria predominante por célula foi perda nos limiares de qualidade em 23 444 células, máscaras atmosféricas em 1 553, possível falha de emissividade em 573 e máscara estrutural em 62. Estas categorias são diagnósticos de cobertura e seguem a ordem declarada no método. Recomenda-se conservar o cenário principal como especificação e usar A e B para documentar sensibilidade e disponibilidade. A cobertura assimétrica de janeiro–março deve acompanhar qualquer comparação sazonal.

## Verificações e estado da execução

Os notebooks 06 e 07 foram executados e produziram tabelas e mapas. O notebook 08 foi executado até à verificação da aprovação, sem produzir produtos SUHI. O cálculo depende de aprovação explícita de uma máscara fixa realmente utilizável. O plano não preenche lacunas nem inicia a série térmica integral. A auditoria comprovou a preservação do piloto e a exclusão das matrizes de trabalho, fontes brutas, configuração privada e credenciais da publicação. Os produtos derivados desta revisão acompanham o código e os notebooks nesta pasta.

| Produto | Ficheiros |
|---|---|
| Inventário e decisão por bloco | [Inventário](rural_reference_inventory.csv) · [Classificação por sector](rural_reference_validation.csv) · [Candidatos GeoJSON](rural_reference_candidates.geojson) |
| Revisão espacial | [Mapa rural](rural_reference_validation_map.png) · [Distribuição norte–sul](rural_candidate_spatial_distribution.csv) · [Máscaras fixas](rural_reference_fixed_masks.geojson) |
| Suporte em 2025 | [Simultaneidade por bloco](rural_reference_thermal_coverage.csv) · [Viabilidade por conjunto](rural_reference_set_support_2025.csv) |
| Robustez temporal | [Cobertura e bandas nativas](temporal_qa_validation.csv) · [Suporte comum](temporal_qa_common_support.csv) · [Janelas de 16 dias](temporal_qa_2025_matched_windows.csv) |
| Proveniência e lacunas | [Passagens](temporal_landsat_acquisitions.csv) · [Cenas](temporal_landsat_scene_inventory.csv) · [Mapa de lacunas](temporal_qa_gap_map.png) · [Contagens de lacunas](temporal_qa_persistent_gaps.csv) |
| Método e estado | [Metodologia e aprovação](../validation-methods.md) · [Manifesto rural](rural_reference_validation_manifest.json) · [Manifesto óptico](rural_evidence_manifest.json) · [Manifesto térmico](temporal_qa_manifest.json) |
