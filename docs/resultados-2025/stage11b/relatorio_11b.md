# Etapa 11B · Há referências rurais comparáveis para Maputo?

**GEOLÍTHICA Urban Climate Intelligence · GEO-RDI-2027-001 · 13 de Dezembro de 2026**

**Parecer — manter Maputo e suspender a estimativa sectorial de SUHI com estas referências externas.** Em KaTembe, 2 514 das 2 995 células urbanas tiveram três datas simultâneas com o conjunto rural em Junho–Agosto de 2024. Ao exigir dois parceiros rurais ambientalmente próximos e separados entre si em cada passagem, restaram **596 células (19,90%)**. O protocolo exigia 1 498. As zonas próximas da baía ficaram sub-representadas. No norte continental e em KaNyaka faltou um conjunto rural fixo antes de consultar a qualidade térmica.

O resultado limita a população que podemos estudar. Não mede a intensidade da ilha de calor, o efeito causal da urbanização, nem a temperatura do ar.

[Protocolo](../../matching-protocol.md) · [Desenho fixado antes do teste](https://github.com/heltrakinho07/geolithica-urban-climate-intelligence-/commit/d15ada0cf392382f1c8b82aabb0bd60484fa275a) · [108 combinações](feasibility.csv) · [Dados por passagem](passages.csv) · [Manifesto](manifest.json)

![Mapa dos três sectores e cobertura em KaTembe nas duas épocas](feasibility.png)

As duas primeiras barras de parceiros avaliam a geografia sem considerar as aquisições. As quatro últimas avaliam o suporte observado. As barras não formam uma única sequência cumulativa.

## 1. O que mudou desde 10B e 11A

A [etapa 10B](../stage10b/relatorio_referencias_externas.md) identificou sete blocos em KaTembe. A [auditoria 11A](../stage11a/parecer_cientifico.md) confirmou 81,24% de cobertura simultânea simples na época fresca de 2025 e detectou diferenças ambientais. Em 11B reabriu-se a procura em toda a faixa externa de 2–50 km da construção LEGACY, sem usar disponibilidade térmica na selecção. A comparação directa de 81,24% com 19,90% confundiria ano, máscara rural e exigência de correspondência. **A comparação controlada em 2024 é de 83,94% para 19,90%**, com a mesma máscara, época e qualidade.

O alvo fixo DW2025_10 inclui células de 100 m com pelo menos 10% de fracção classificada como construída e suporte suficiente. Uma célula pode conter vegetação. A reserva de 2024 abrangeu os dados térmicos. A estabilidade óptica retrospectiva usa também 2024 e anos posteriores. O teste não é uma previsão independente.

| Sector | Alvo urbano | Candidatas com par ambiental | Após radar | Estáveis | Núcleo fixo | Urbanas com ≥3 datas em Jun–Ago¹ |
|---|---:|---:|---:|---:|---:|---:|
| Continental norte | 12 377 | 46 | 46 | 24 | 0 | 8 631 |
| KaTembe | 2 995 | 4 227 | 4 205 | 1 970 | 778 | 2 624 |
| KaNyaka | 132 | 0 | 0 | 0 | 0 | 112 |

¹ Cenário principal, considerando apenas a qualidade no alvo urbano. [Selecção](design/selection.csv) · [Máscaras](design/fixed_masks.npz) · [Inventário LCZ](design/lcz_inventory.csv)

Das 1 334 499 células da faixa, 147 902 passaram a triagem terrestre, 133 266 o afastamento e o relevo, e 133 045 a restrição de classes LCZ. A cada candidata atribuiu-se o sector terrestre mais próximo, excluindo empates. O par tinha de concordar quanto ao lado da baía ou oceano e satisfazer simultaneamente as margens de distância às águas largas e canais (2 km cada), rios (4 km), declive (4°) e elevação (10 m em cada modelo). Os núcleos exigiam pelo menos 25 células estáveis e metade das candidatas estáveis num raio de 500 m. Os 7,78 km² de KaTembe representam área da grelha.

**Diagnóstico posterior por sector.** Repetiu-se a triagem até à correspondência ambiental, omitindo uma condição de cada vez. No norte, retirar apenas a distinção baía/oceano elevaria a contagem de 46 para 3 044. Em KaNyaka, omitir apenas a distância à rede fluvial levaria de zero a 4 217. A distância mediana do alvo insular aos rios mapeados é 16,26 km. Em KaTembe, retirar apenas a proximidade às águas largas passaria de 4 227 para 17 017. Estes totais anteriores ao radar não demonstram estabilidade ou cobertura térmica. A divisão costeira é aproximada e a pertinência da rede fluvial continental para a ilha merece avaliação local. Nenhum destes exercícios alterou o desenho. [Contagens](sector_attrition.csv) · [Distribuições](environment.csv)

## 2. Teste reservado de KaTembe em 2024

Foram agrupadas 21 passagens em Janeiro–Março e 22 em Junho–Agosto no rectângulo de estudo. Linhas WRS do mesmo sensor, trajectória e dia UTC contam uma vez. Cada passagem exigiu 389 das 778 células rurais e pelo menos 5% do alvo urbano. A cada célula urbana exigiram-se dois possíveis parceiros rurais válidos **na mesma passagem**, separados entre si por ≥2 km, em pelo menos três dias distintos. Podem variar de dia para dia e ser reutilizados. A distância não assegura independência estatística.

| Época | QA e distância a nuvens | Datas admitidas | ≥3 datas simultâneas | Com ≥1 parceiro | Com ≥2 separados | Cobertura final |
|---|---|---:|---:|---:|---:|---:|
| Jan–Mar | Principal · 3 K / 1 km | 1 | 0 | 0 | 0 | 0,00% |
| Jan–Mar | A · 5 K / 1 km | 3 | 2 481 | 1 463 | 607 | 20,27% |
| Jan–Mar | B · 5 K / 0,5 km | 3 | 2 793 | 1 463 | 607 | 20,27% |
| Jun–Ago | Principal · 3 K / 1 km | 10 | 2 514 | 1 413 | 596 | 19,90% |
| Jun–Ago | A · 5 K / 1 km | 10 | 2 747 | 1 447 | 607 | 20,27% |
| Jun–Ago | B · 5 K / 0,5 km | 10 | 2 945 | 1 463 | 607 | 20,27% |

- Em Janeiro–Março só 19 de Março cumpriu o cenário principal. Em A e B, perder qualquer das três datas anula o suporte. Em Junho–Agosto, retirar uma data de cada vez mantém a contagem de 596 no principal. Exigir 50% urbano por passagem mantém os resultados da tabela.
- Reduzir a tolerância de proximidade às águas largas e canais para 1 km deixa 126 células (4,21%) na época fresca principal. Sem filtro de densidade, o mínimo rural passa a 985 das 1 970. A melhor passagem entre todas as configurações chega a 844.
- Nenhuma das 108 combinações atingiu os mínimos de 100 células urbanas e 50% do alvo. São cenários dependentes. A contagem não representa 108 replicações independentes.

## 3. Porque aumentar a tolerância às nuvens não resolve o problema

Antes de aplicar qualidade térmica, 2 519 células urbanas admitem um parceiro e 1 957 admitem dois separados. Num **diagnóstico posterior**, contou-se a presença das bandas originais em qualquer passagem da época. Usou-se a união das datas, dispensando até a simultaneidade, para calcular um limite superior deliberadamente optimista. Os valores nunca foram usados para escolher referências.

| Época | Rurais com cobertura L2SP | Com ST_B10 | Sem ST_B10 | Máximo urbano com 1 parceiro | Máximo com 2 separados |
|---|---:|---:|---:|---:|---:|
| Jan–Mar | 778 | 429 | 349 | 1 463 (48,85%) | 607 (20,27%) |
| Jun–Ago | 778 | 435 | 343 | 1 487 (49,65%) | 668 (22,30%) |

Em Junho–Agosto, todas as 343 células sem ST_B10 também ficaram sem ST_EMIS e sem suporte conjunto das bandas 13 e 14 de ASTER GED nos centros amostrados. Das 349 sem suporte ASTER, seis tiveram ST_B10. A coincidência é compatível com o mecanismo documentado para [Landsat 8](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC08_C02_T1_L2) e [Landsat 9](https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2). Não permite atribuição causal célula a célula. A presença de uma banda não garante qualidade. O limite vale para estas máscaras, grelha, produtos e épocas de 2024. [Disponibilidade nativa](native_availability.csv) · [Limites e composição](support_ceiling.csv)

**Representatividade.** A distância mediana às águas largas passou de 2,52 km em todo o alvo para 4,32 km nas 596 células com suporte. As classes LCZ construídas 1–10 abrangem 2 052/2 995 do alvo e 308/596 do subconjunto, contando 27 células sem classificação no denominador do alvo. A LCZ retrata cerca de 2018 e não valida o alvo de 2025. As medianas urbana e rural de altitude foram 29 e 31 m em SRTM e 26,12 e 29,20 m em Copernicus. A proximidade das medianas não corrige a selecção espacial. Não se deve extrapolar destas 596 células para toda KaTembe.

## 4. Decisão proposta

1. **Manter Maputo.** A época fresca oferece observações urbanas em todos os sectores. Recomenda-se um piloto sobre como a temperatura diurna da superfície varia com a fracção construída, vegetação e proximidade à água dentro do município, sob céu suficientemente limpo. A [triagem interna 10A](../stage10a/urban_reference_support.csv) de KaTembe ultrapassou 50% na época fresca em quatro dos seis anos para REF_INTERNAL_SOUTH_STRICT_PRIMARY e DW2025_10. Em 2015 e 2021 atingiu apenas 36,29% e 40,20%. A selecção já usava 2025. Estes números só justificam avaliar viabilidade.
2. Antes de estimar diferenças, fixar o alvo e os estratos de exposição, verificar a classificação urbana com amostras independentes, mapear perdas por estrato e data e definir a validação por blocos espaciais e datas. Separar efeitos de composição e diferenças dentro de cada estrato. Evitar inferência causal e extrapolação anual. Manter 3 K, 1 km e três datas como configuração principal experimental.
3. Se a pergunta exigir necessariamente SUHI com referência rural externa, comparar a viabilidade de outros locais com critérios equivalentes antes de escolher outra província. Avaliar também hidrografia e drenagem locais. A sensibilidade de KaNyaka e do norte a uma única condição merece essa revisão. Não escolher um local pela intensidade térmica observada.

Nenhuma referência foi aprovada. O piloto SUHI, a série térmica integral e a mudança de região ficam pendentes de decisão científica.

## 5. Reprodução e limites da verificação

O [manifesto de selecção](design/design.json) regista grelha, parâmetros, catálogos e hashes dos dados de trabalho. O [manifesto de avaliação](manifest.json) vincula o desenho às aquisições e resultados. As máscaras são matrizes booleanas. Os [índices](supported_indices.npz) são posições lineares de base zero, por linha, na grelha do desenho. O relatório e o diagnóstico suplementar por sector foram acrescentados depois do manifesto. O [notebook de revisão](../../../notebooks/11b_environmental_matching.ipynb) lê os ficheiros publicados sem autenticação.

Na raiz do projecto, usar o ambiente Python e os dados de trabalho originais das etapas 03–05, 09 e 10A. Uma reprodução completa exige a API Python do Earth Engine autenticada e acesso ao activo administrativo. Numa nova pasta de resultados com essas dependências, executar pela ordem abaixo.

```powershell
python -m pipeline.matching_sources
python -m pipeline.matching_optical
python -m pipeline.matching_freeze
python -m pipeline.matching_holdout
python -m pipeline.matching_evaluation
python -m pipeline.check_matching
python -m pipeline.matching_attrition
python -m pytest -q
```

Na execução original, o diagnóstico de bandas foi também invocado directamente por `python -m pipeline.matching_ceiling`. A avaliação reutiliza a consulta ou executa-a se necessário. Para repetir só a avaliação com o desenho local preservado usar `--folder stage11b_repeticao`. A verificação exaustiva lê a pasta original. Não substituir os arquivos originais. Os hashes locais dependem dos bytes dos ficheiros, incluindo terminações de linha, e os catálogos podem mudar.

A recontagem por matrizes densas comparou todas as combinações de centros urbanos e rurais fixos de KaTembe e as distâncias entre possíveis parceiros, sem a árvore espacial do algoritmo original. Reproduziu as seis linhas da tabela, os dois limites por época e os índices exactos das células no cenário principal. Partilha as máscaras, campos ambientais e observações de entrada. Verifica o cálculo, sem substituir observações de campo. Os testes no GitHub usam os produtos publicados e não requerem credenciais.

A estabilidade refere-se às janelas ópticas disponíveis de Junho–Agosto para Landsat 8 e Dynamic World em 2015–2026, complementadas por Sentinel-2 SR em 2025 e 2026. Dynamic World não teve imagens locais nessa janela de 2015. O radar de 2023 assinalou 22 candidatas em KaTembe por retorno baixo repetido. Não identifica sozinho inundação, drenagem ou humidade. Não se preencheram lacunas térmicas.

### Fontes complementares

- [LCZ global de Demuzere et al. (2022)](https://doi.org/10.5194/essd-14-3835-2022) e [dados LCZ](https://doi.org/10.5281/zenodo.6364593), classes filtradas para triagem e descrição.
- [Sentinel-1](https://developers.google.com/earth-engine/guides/sentinel1) e [Sentinel-2](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_S2_SR_HARMONIZED). Contains modified Copernicus Sentinel data (2023, 2025, 2026).
- [Copernicus DEM GLO-30](https://developers.google.com/earth-engine/datasets/catalog/COPERNICUS_DEM_GLO30_2024_1). “produced using Copernicus WorldDEM-30 © DLR e.V. 2010-2014 and © Airbus Defence and Space GmbH 2014-2018 provided under COPERNICUS by the European Union and ESA; all rights reserved”.
- [HydroSHEDS](https://developers.google.com/earth-engine/datasets/catalog/WWF_HydroSHEDS_v1_FreeFlowingRivers), [WorldCover 2021](https://developers.google.com/earth-engine/datasets/catalog/ESA_WorldCover_v200), [JRC](https://developers.google.com/earth-engine/datasets/catalog/JRC_GSW1_4_GlobalSurfaceWater), [SRTM](https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003) e [métodos anteriores](../../validation-methods.md).
