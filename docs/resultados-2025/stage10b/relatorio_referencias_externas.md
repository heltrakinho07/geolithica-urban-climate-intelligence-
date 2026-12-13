# Maputo · Avaliação das referências externas

GEO-RDI-2027-001 · Etapa 10B · Parecer para revisão científica

**Nenhuma referência está aprovada.** Os resultados medem a estabilidade aparente, a semelhança ambiental e a possibilidade de observação simultânea. Não se calculou SUHI.

## Selecção espacial

A união da prospecção inclui 114047 células de 100 m em 5186 blocos de 1 km. A triagem óptica reteve 73009 células (730,09 km²). Em 114047 células há pelo menos uma cena com temperatura e emissividade nativas em cada um dos seis anos. A presença das bandas não garante céu limpo.

![Mapa de revisão](expanded_review_map.png)

| Sector mais próximo | Blocos examinados | Blocos comparáveis | Área (km²) | Blocos inteiros abaixo de 30 km |
|---|---:|---:|---:|---:|
| Maputo continental norte | 1873 | 0 | 0,00 | 0 |
| KaTembe | 2863 | 7 | 2,66 | 3 |
| KaNyaka | 450 | 0 | 0,00 | 0 |

O limite de 30 km mede a distância à construção de referência da etapa 09. O ensaio restrito exclui todo núcleo com uma célula na faixa de 30 a 50 km.

### Motivos de exclusão

Um bloco pode ter mais de um motivo. Um núcleo vazio impede o teste ambiental.

| Motivo no inventário | Blocos |
|---|---:|
| `small_fixed_core` | 4210 |
| `outside_coast_km` | 4095 |
| `outside_elevation_m` | 2044 |
| `landcover_composition` | 1086 |
| `empty_fixed_core` | 605 |
| `outside_river_km` | 440 |
| `outside_ndmi_s2` | 308 |
| `outside_slope_deg` | 273 |

## Observações simultâneas

O quadro usa DW2025_10 para continuidade com a auditoria urbana. As dez variantes permanecem disponíveis nas tabelas. As três configurações usam os mesmos núcleos rurais. O mínimo exploratório exige 100 células urbanas com três datas distintas, 50% de cobertura urbana e dois blocos rurais. Uma passagem exige 5% de cobertura urbana e pelo menos 100 células e 50% da referência rural.

| Sector | Época 2025 | QA | Datas | Células urbanas | Cobertura | Anos que cumprem o mínimo (total / restrito) |
|---|---|---|---:|---:|---:|---:|
| KaTembe | Jan–Mar | PRIMARY | 0 | 0/2995 | 0,00% | 0/6 · 0/6 |
| KaTembe | Jan–Mar | A | 1 | 0/2995 | 0,00% | 1/6 · 0/6 |
| KaTembe | Jan–Mar | B | 1 | 0/2995 | 0,00% | 1/6 · 0/6 |
| KaTembe | Jun–Ago | PRIMARY | 7 | 2433/2995 | 81,24% | 3/6 · 0/6 |
| KaTembe | Jun–Ago | A | 8 | 2654/2995 | 88,61% | 4/6 · 0/6 |
| KaTembe | Jun–Ago | B | 8 | 2900/2995 | 96,83% | 4/6 · 0/6 |

O quadro apresenta apenas sectores com referência provisória. Nos CSV, zero datas com área rural nula significa ausência de referência comparável. O cenário principal usa 3 K e 1 km. A e B usam 5 K com 1 e 0,5 km, respectivamente.

## Dependência espacial · Junho–Agosto de 2025

Agrupam-se quadrículas de 1 km contíguas por lado ou vértice. O teste retira cada agrupamento por inteiro, recalcula a admissão rural no cenário principal e mantém o alvo urbano DW2025_10. As datas medem simultaneidade ao nível da passagem, antes do mínimo por célula urbana.

| Sector | Blocos contíguos | Células | Contribuição nas passagens admitidas | Datas sem o grupo |
|---|---|---:|---:|---:|
| KaTembe | 70860474, 70870474, 70880474, 70890474 | 170 | 70,54–72,96% | 0 |
| KaTembe | 71140453, 71150453 | 63 | 26,14–27,04% | 7 |
| KaTembe | 71180441 | 33 | 0,00–3,32% | 7 |

[Detalhe por passagem](cluster_support_2025.csv)

**Maputo continental norte** — Dos 176 blocos com área suficiente, 176 falharam o critério `outside_coast_km`. Manter o sector sem referência externa nesta configuração.

**KaTembe** — Na época fresca, o alvo DW2025_10 cumpriu o mínimo nos seguintes anos experimentais 2023, 2025, 2026. Em 2025, 10 dos 10 alvos cumpriram o mínimo, com cobertura de 52,46% a 81,24%.

Sem os núcleos que atingem a faixa de 30–50 km restam 96 células. Mesmo em céu totalmente limpo, o mínimo de 100 seria inatingível. O resultado depende, portanto, da inclusão de áreas distantes. Recomenda-se inspeccionar esses núcleos e avaliar a sua exposição costeira antes de considerar um piloto limitado à época fresca.

**KaNyaka** — Dos 236 blocos com área suficiente, 236 falharam o critério `outside_river_km`. Manter o sector sem referência externa nesta configuração.


## Controlo independente da grelha

Em 5484 centros comuns às etapas 06 e 10B, a nova extracção registou 0 divergências em 1398420 comparações de variáveis e níveis QA. Esta verificação detecta diferenças de extracção e alinhamento, sem substituir observações de campo.

O catálogo Dynamic World devolveu 0 cenas para Junho–Agosto de 2015 nesta área. Períodos sem dados não contam como evidência de estabilidade. A verificação Landsat começa em 2015.

11 células da prospecção falharam a verificação da classe no centro ou da água histórica. Foram excluídas antes da comparação ambiental.

Em 19 células, uma composição óptica com contagem suficiente apresentou um índice não finito ou fora de [−1, 1]. Essas células foram excluídas por precaução, sem truncar nem substituir os índices.

[Auditoria entre grelhas](cross_grid_audit.csv)

## Decisão e limitações

Manter o cenário principal e rever as máscaras externas sobre imagens independentes. Verificar a influência da distância, do uso agrícola e da exposição costeira antes de decidir. Os cenários A e B apenas medem sensibilidade. Uma maior cobertura, isoladamente, não justifica alterar o protocolo.

A prospecção já depende da disponibilidade térmica de Junho–Agosto de 2025. Esse período não constitui validação independente. Os seis anos usam a geometria urbana fixa de 2025 e avaliam suporte retrospectivo. A estabilidade óptica sazonal pode omitir mudanças breves ou pequenas. Os perfis ambientais são os das áreas vegetadas de cada sector e as distâncias usam cartografia generalizada. Os blocos próximos podem ter dependência espacial. O teste de cobertura não mede a incerteza da diferença térmica.

[Inventário](expanded_block_review.csv) · [Suporte](expanded_paired_support.csv) · [Restrição espacial](paired_support_under_30km.csv) · [Sensibilidade histórica](native_year_sensitivity.csv) · [Geometrias](expanded_review.geojson) · [Manifesto](expanded_validation_manifest.json)
