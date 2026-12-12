# Etapa 09 — revisão da referência rural

Execute o notebook 09 após as etapas 03, 05, 06 e 07 no ambiente autenticado.
Alternativamente: `python -m pipeline.reference_redesign --root .`.
Os caches de passagens anteriores são reutilizados. Todos os resultados novos ficam em
`results/stage09/`, sem substituir os produtos da etapa 06–08.

## Desenho
ASTER GED AG100_003, bandas 13/14 × 0,001, máscara de presença separada do intervalo
exploratório de plausibilidade 0,6–1. Comparação cruzada com disponibilidade ST_B10/ST_EMIS
por passagem e ausência de cobertura L2SP; não é uma reprodução da cadeia USGS.
Fonte: https://developers.google.com/earth-engine/datasets/catalog/NASA_ASTER_GED_AG100_003
e https://www.usgs.gov/landsat-missions/landsat-collection-2-surface-temperature-data-gaps-due-missing-aster-ged

A revisão usa os 125 blocos e as células municipais da grelha anterior. Exige presença
nativa em >=4 dos seis anos amostrados e >=3 passagens válidas no piloto fresco 2025
com cobertura >=5% do benchmark construído do sector. São regras experimentais novas,
não garantias de representatividade. Selecciona por presença e QA, nunca pelo valor LST.
Mantém os calipers ambientais e a proximidade sectorial da etapa 06. Para KaNyaka,
a variante ISLAND_COAST omite a distância fluvial, sem alterar os restantes critérios.
A referência interna é limitada às superfícies estáveis de KaTembe e KaNyaka afastadas
>=300 m da construção mapeada; representa contraste intra-municipal. A estabilidade
óptica e a disponibilidade das bandas têm limitações distintas. Avaliar ainda a
sensibilidade aos limiares 4/6 anos e área mínima de núcleo. A grelha fixa por variante
é testada em todos os períodos e cenários. Reportam-se datas, passagens, cobertura urbana,
área e blocos. >=100 células e >=50% da máscara rural por passagem continuam obrigatórios.
Não usar cobertura como único critério de selecção.

## Expansão
`python -m pipeline.reference_expansion --root .` (opcional, consultas intensivas).
Faixas 2–5, 5–15, 15–30 e 30–50 km desde as células construídas municipais, não
desde a fronteira administrativa. A triagem usa estabilidade WorldCover 2020/2021,
exclusão de água, afastamento da construção e disponibilidade simultânea no piloto fresco.
É somente um inventário preliminar: falta repetir a evidência óptica histórica e a
correspondência ambiental na grelha expandida. Não utilizar as pegadas como referência final.

## Aprovação
Nenhum ficheiro de aprovação é criado. Os novos identificadores e a grelha expandida
não são consumidos automaticamente pelo notebook 08. Após revisão científica, será
necessário adaptar o contrato de aprovação e o cálculo SUHI ao conjunto e sector
aprovados, preservando a distinção entre contraste interno e externo.
Não iniciar a série integral nem preencher lacunas. LCZ e exposição marítima detalhada
continuam como investigações complementares. A [edição publicada da etapa 09](resultados-2025/stage09/relatorio_reformulacao_rural.md) reúne o relatório e os resultados derivados.
