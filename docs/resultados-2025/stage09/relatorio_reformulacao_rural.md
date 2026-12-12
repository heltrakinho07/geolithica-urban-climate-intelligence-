# Revisão rural — etapa 09

Estado: não aprovado. Nenhum produto SUHI foi calculado.
Conjuntos provisórios com >=3 datas, >=2 blocos e >=100 células no piloto: 9.
A elegibilidade térmica é baseada na presença e QA, não nos valores de temperatura.
A associação ASTER/Landsat não prova causalidade nem replica a cadeia USGS.
As referências internas representam contrastes intra-municipais, não SUHI externa.
A triagem usa os seis anos amostrados; não equivale à validação integral de 2015–2026.
Rever mapas, calipers, cobertura urbana, datas e estabilidade antes de aprovar qualquer máscara.
Os ficheiros da etapa 06 e o bloqueio do notebook 08 foram preservados.

## Execução autenticada e leitura dos resultados

Execução local no kernel GeoClimate Urban, commit 032269e, projecto geoprocessamento-426809.
A grelha externa estável teve 5551 células com cobertura L2SP. Das 891 sem disponibilidade térmica nativa Landsat, 890 também não tinham cobertura nas bandas de emissividade ASTER GED usadas na comparação.

O piloto de junho–agosto de 2025 reteve 9 configurações provisórias. Foram 2 externas e 7 internas. As configurações não representam conjuntos estatisticamente independentes, uma vez que algumas variantes usam as mesmas células.

| Conjunto | Área (km²) | Datas emparelhadas | Células urbanas com ≥3 passagens |
|---|---:|---:|---:|
| REF_EXTERNAL_ISLAND_ISLAND_COAST_A | 20,03 | 4 | 1 de 3 |
| REF_EXTERNAL_ISLAND_ISLAND_COAST_B | 25,73 | 9 | 2 de 3 |
| REF_INTERNAL_ISLAND_ISLAND_COAST_A | 8,95 | 4 | 1 de 3 |
| REF_INTERNAL_ISLAND_ISLAND_COAST_B | 12,10 | 8 | 2 de 3 |
| REF_INTERNAL_ISLAND_STRICT_A | 8,95 | 4 | 1 de 3 |
| REF_INTERNAL_ISLAND_STRICT_B | 12,10 | 8 | 2 de 3 |
| REF_INTERNAL_SOUTH_STRICT_A | 8,17 | 16 | 588 de 758 |
| REF_INTERNAL_SOUTH_STRICT_B | 8,17 | 16 | 721 de 758 |
| REF_INTERNAL_SOUTH_STRICT_PRIMARY | 8,14 | 15 | 504 de 758 |

As duas alternativas externas são da variante costeira de KaNyaka. A cobertura urbana absoluta é de uma a duas células, pelo que o número de datas emparelhadas sozinho não demonstra representatividade da ilha. O contraste interno em KaTembe tem suporte mais amplo e responde a uma pergunta intra-municipal.

O Norte e KaTembe continuam sem uma alternativa externa nesta triagem. Esse resultado motivou a prospecção complementar de 2 a 50 km.

[Distribuição das alternativas](rural_reference_alternative_sets.csv) · [Concordância ASTER/Landsat](aster_landsat_gap_agreement.csv) · [Mapa de lacunas](aster_emissivity_gap_map.png) · [Mapa de candidatos](rural_reference_redesign_map.png).

## Prospecção complementar de 2 a 50 km

O rastreio encontrou 114 047 células distintas, equivalentes a 1 140,47 km² na união dos sectores e cenários.
As áreas da tabela podem sobrepor-se entre sectores e cenários.

| Sector | Principal (km²) | A (km²) | B (km²) |
|---|---:|---:|---:|
| Maputo continental norte | 1130,28 | 1137,75 | 1140,38 |
| KaTembe | 1133,15 | 1139,29 | 1140,47 |
| KaNyaka | 0,00 | 877,74 | 916,48 |

A correcção local ajustou a unidade da tolerância do buffer à projecção. A análise agrupou as cenas de 18 passagens com linhas WRS adicionais na área expandida, sem duplicar a contagem de passagens. As máscaras QA continuam a usar os limiares publicados.

As células são candidatas preliminares do piloto fresco de 2025. A validação histórica e a correspondência ambiental na nova grelha continuam pendentes. As máscaras continuam sem aprovação.

[Inventário expandido](expansion/expanded_candidate_inventory.csv) · [Pegadas GeoJSON](expansion/expanded_external_candidates.geojson) · [Manifesto de passagens](expansion/expanded_manifest.json).
