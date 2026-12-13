# Validação histórica e ambiental da expansão rural

GEO-RDI-2027-001 · Maputo · Etapa 10B

A pergunta é se há núcleos externos com cobertura aparentemente estável, ambiente comparável e observações simultâneas suficientes para uma futura análise da SUHI. As regras de qualidade mantêm-se nas duas áreas. A etapa não calcula diferenças térmicas nem emite uma aprovação.

## Execução

São necessárias as matrizes locais das etapas 03, 05, 06, 07, 09 com expansão e 10A, os arquivos das passagens da etapa 07 e o ZIP da costa Natural Earth usado na etapa 06. Os produtos públicos sozinhos não contêm esses dados de trabalho. Usar a API Python do Earth Engine com o projecto geoprocessamento-426809 e os limites configurados em pipeline/study.py. A [proveniência administrativa](../data/metadata/maputo-boundaries.md) permanece em revisão.

Na raiz do repositório, com o ambiente virtual activo, executar os comandos pela ordem indicada.

```powershell
python -m pytest -q
python -m pipeline.expanded_evidence
python -m pipeline.expanded_native
python -m pipeline.expanded_support
python -m pipeline.expanded_validation
python -m pipeline.expanded_review
```

O módulo expanded_review confere os hashes, os denominadores e a auditoria entre grelhas. Os primeiros três módulos consultam a API e guardam os dados intermédios em `results/stage10b_cache`. A leitura por janelas preserva a origem e o passo da grelha. Os processos usam sessões separadas. Os lotes completos são reutilizados. Se um pedido falhar, repetir o módulo após verificar a causa. Uma nova consulta integral ao catálogo requer um directório de cache novo. Conservar os anteriores com os respectivos manifestos. O módulo expanded_validation trabalha localmente e só instala o conjunto completo numa pasta nova. Para repetir sem substituir a execução anterior, usar `--folder stage10b_repeticao`. Rever o resultado em [10b_expanded_reference_validation.ipynb](../notebooks/10b_expanded_reference_validation.ipynb).

## Unidade de análise e decisões

1. A união das 36 máscaras da etapa 09 elimina a contagem repetida de células entre cenários e sectores. Verificam-se os totais de cada estrato, a ausência de sobreposição municipal, o alinhamento e a correspondência com o inventário urbano. A grelha EPSG:32736 tem células de 100 m, cada uma com 0,01 km². A distância das faixas é medida à célula construída mais próxima do alvo original da etapa 09.
2. A estabilidade segue a [etapa 06](validation-methods.md). Reaplicam-se a concordância de classe WorldCover 2020/2021 no centro, a exclusão de água histórica JRC, a disponibilidade de SRTM e os controlos de Landsat 8, Dynamic World e Sentinel-2. As janelas ópticas são Junho–Agosto de 2015 a 2026, com Sentinel-2 SR apenas em 2025 e 2026. A ausência de uma observação não vale como prova de estabilidade. Mantêm-se as contagens de imagens ópticas da etapa 06, que podem incluir cenas sobrepostas. As contagens térmicas são independentes dessa regra. A etapa 10B exclui ainda toda a célula se, numa composição anual com suporte suficiente, NDVI ou NDMI for não finito ou sair de [−1, 1]. Não se substituem nem se truncam os valores. Este controlo adicional foi introduzido depois de detectar valores anómalos nos dados de 2015. Os resultados anteriores não foram recalculados.
3. Considera-se disponível um ano experimental com pelo menos uma cena L2SP sem preenchimento no pixel e com ST_EMIS e ST_B10 presentes na mesma cena, em Janeiro–Março ou Junho–Agosto. Exigem-se pelo menos quatro dos seis anos. A análise de sensibilidade repete a classificação com cinco e seis anos. A presença nativa é distinta da qualidade atmosférica.
4. Os blocos são quadrículas UTM de 1 km. O identificador é a coordenada este inteira em km somada a 10 000 vezes a coordenada norte inteira em km. A distância mediana de todas as células iniciais do bloco ao centro terrestre mais próximo de cada sector define a atribuição. Empates são excluídos. O núcleo precisa de 25 células e de 50% das células iniciais desse bloco na união. A fragmentação interna deve ser revista visualmente.
5. Comparam-se as medianas do núcleo ao perfil vegetado da etapa 06 no sector mais próximo. O intervalo P05–P95 é alargado por 30 m de altitude, 4° de declive, 3 km à costa, 4 km aos rios e 0,10 de NDMI. A distância de variação total entre as proporções das classes 10, 20, 30 e 40 deve ser ≤0,65. Os limites também se aplicam à ilha. Não se procura outro sector quando o mais próximo falha. A temperatura não entra na classificação.
6. A máscara de cada sector permanece fixa entre épocas, anos, configurações e alvos urbanos. O ensaio de proximidade retira núcleos inteiros que toquem a faixa de 30–50 km. Não se escolhe uma nova subárea em função das passagens válidas. As máscaras da etapa 09 condicionam a amostra à época fresca de 2025. Esse período mede suporte dentro da amostra.

## Simultaneidade e controlo

Só se avaliam 2015, 2018, 2021, 2023, 2025 e 2026. Aplicam-se os cenários principal (3 K, 1 km), A (5 K, 1 km) e B (5 K, 0,5 km). O sensor, a data UTC e a trajectória WRS identificam cada passagem. As linhas WRS adicionais são admitidas no mosaico expandido, exigindo a presença dos produtos urbanos originais. A admissão rural exige 100 células e 50% do conjunto. Pelo menos 5% do alvo urbano deve ser válido na mesma passagem. A seguir contam-se datas UTC distintas por célula. Duas passagens diferentes no mesmo dia não podem substituir a simultaneidade.

A [triagem urbana da etapa 10A](urban-benchmark-audit.md) exige pelo menos três datas, 100 células suportadas, 50% do alvo urbano e dois blocos rurais no conjunto. Contam-se blocos da máscara fixa, sem pressupor independência estatística. O inventário retém as dez variantes urbanas. DW2025_10 aparece no quadro de leitura para permitir comparação com a etapa 10A. A classificação histórica do uso urbano e a exactidão dos limites não são demonstradas por este exercício.

A auditoria cruza os centros comuns com as etapas 06 e 07. Compara campos ambientais e níveis QA por passagem, com tolerância numérica absoluta de 10⁻⁶ e relativa de 10⁻⁵. Investigar divergências antes de recomendar uma referência. Verifica-se também se todas as células admitidas na etapa 09 continuam a ter pelo menos três passagens emparelháveis nesse piloto e se os totais de suporte respeitam a inclusão do cenário principal em A e de A em B.

## Produtos em results/stage10b

| Ficheiro | Leitura |
|---|---|
| expanded_block_review.csv | Uma linha por bloco, critérios ambientais, motivos de exclusão e núcleo antes da decisão |
| expanded_strata.csv | Sobreposição com os 36 estratos originais, sem somar áreas sobrepostas |
| native_year_sensitivity.csv | Sensibilidade ao mínimo de anos com bandas presentes |
| expanded_paired_support.csv | Datas, cobertura e triagem por sector, época, ano, alvo urbano e QA |
| paired_support_under_30km.csv | Mesmo ensaio excluindo núcleos que alcançam a faixa exterior |
| cluster_support_2025.csv | Peso de cada grupo de blocos contíguos por passagem e datas disponíveis sem esse grupo no piloto fresco, cenário principal, DW2025_10 |
| cross_grid_audit.csv | Comparações e divergências por campo e período |
| expanded_fixed_cores.npz | Uma matriz booleana por sector, incluindo sectores vazios |
| expanded_review.geojson | Geometrias provisórias não vazias para revisão independente |
| expanded_review_map.png | Comparação da estabilidade óptica com a correspondência ambiental |
| expanded_validation_manifest.json | Grelha, parâmetros, versões, imagens e hashes dos ficheiros locais |
| relatorio_referencias_externas.md | Síntese para decisão científica |

A etapa 08 usa outro contrato de aprovação. Nenhum destes produtos o substitui. Antes de usar uma máscara, rever a exposição marítima, a cobertura agrícola, a distância, a dependência espacial e a sensibilidade a alvos construídos diferentes. A série térmica completa continua condicionada à decisão científica.
