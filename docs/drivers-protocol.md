# Etapa 12B · Factores ambientais em Maputo

GEO-RDI-2027-001 · Plano exploratório de 13 de Dezembro de 2026

O resultado de [12A](resultados-2025/stage12a/relatorio_12a.md) motivou a escolha de KaTembe e das épocas frescas de 2023, 2025 e 2026. Esses anos já foram explorados. Fixam-se os critérios abaixo antes de calcular os novos contrastes ou ajustar modelos. Não há ano de confirmação independente.

## Observações e validação cartográfica

- Grelha terrestre municipal, passagens Landsat de Junho–Agosto, ST_QA ≤3 K, ST_CDIST ≥1 km, ≥3 dias UTC. Não preencher temperaturas. Não produzir SUHI ou uma série histórica completa.
- Com Sentinel-2 SR harmonizado, usar SCL 4 e 5 e agregar B8, B4 e B2 por média ao suporte nativo de 20 m de B11. Calcular NDVI, NDMI, NDBI e BSI nas mesmas observações e verificar que NDMI + NDBI = 0. Mediana das observações diárias e média espacial em 100 m, com ≥3 dias por subcélula e ≥90% de suporte por célula. Excluir NDBI dos preditores. NDMI e BSI são indicadores espectrais, não medições directas de humidade ou solo exposto. Recalcular a fracção construída Dynamic World por ano com a definição de 12A.
- Verificar a amostra aleatória de 270 células de 12A por sector com Open Buildings a 0,75 e 0,90, ponderando pela probabilidade de inclusão. Comparar estimativas amostrais e totais do detector. Manter a amostra cega sem rótulos e não tratar o detector como verdade de campo. Avaliar a concordância espacial por quadrículas de 2 km.

## Há suporte ambiental para comparar os extremos de NDVI?

Teste principal em 2025 sobre as classes originais de 12A. Dentro do mesmo sector, bloco de 2 km, intervalo de altitude de 20 m e faixa de distância à água, emparelhar NDVI baixo com alto na mesma passagem. Sem reposição dentro de cada passagem e sem usar LST para escolher pares. Maximizar o número de pares e depois minimizar a soma das diferenças normalizadas. Usar os mesmos centros elegíveis para as variantes.

1. Apenas estratos de 12A como referência metodológica do emparelhamento.
2. Acrescentar LCZ igual e conhecida, diferença na fracção construída ≤0,10 e distâncias às águas largas, canais e rios com diferenças ≤1 km para cada variável.
3. Acrescentar, em separado, diferença de NDMI ≤0,05 ou BSI ≤0,05. Testar também a intersecção completa.

Usar mediana das diferenças de pares por estrato com pelo menos cinco pares, depois medianas por passagem, dia e bloco com ≥3 dias, e mediana dos blocos. Exigir ≥10 blocos, ≥3 regiões de 5 km e ≥5 datas para discutir um contraste com suporte espacial. Mostrar perdas mesmo quando não há contraste. Os controlos espectrais podem ser colineares com NDVI. Não estimar efeitos causais.

## Ensaio de viabilidade GeoAI

Apenas KaTembe. Avaliar variação espacial da temperatura relativa, condicionada a observações da mesma data fora da área de teste. Subtrair por passagem a mediana da zona de treino com ≥30% de cobertura terrestre, antes da mediana dos dias por célula. Exigir três dias. Não usar LST de teste para essa mediana. É um exercício retrospectivo, não uma previsão meteorológica.

- Treinar com 2023 e 2025 e avaliar em 2026. Quatro partições por blocos UTM de 5 km segundo (índice este + 2 × índice norte) módulo 4. Excluir do treino os blocos de teste em todos os anos e centros a menos de 1 km dos centros desses blocos. Sensibilidade com 2 km. Manter o mesmo suporte de avaliação dentro de cada partição para todos os modelos.
- Comparar zero, Random Forest e XGBoost. Três conjuntos de variáveis em cada algoritmo. Primeiro relevo, hidrografia, LCZ e fracção construída. Depois acrescentar NDMI e BSI. Por último acrescentar NDVI. Sem coordenadas, identificadores, temperaturas, datas ou contagens de observações como preditores. Sem optimização pelo teste.
- Fixar semente 12027, 120 árvores, profundidade máxima 6, folha mínima 10 no Random Forest. XGBoost com taxa 0,05 e peso mínimo 10. Reportar MAE, RMSE, viés, R², perdas por bloco, pelo menos 100 exemplos de teste por partição e direcção do ganho em cada partição. Para recomendar investigação adicional, exigir redução do MAE face a zero em todas as partições e face ao primeiro conjunto em pelo menos três, nas duas distâncias. Testar a soma das contribuições TreeSHAP no XGBoost completo. Não interpretar importância como causa.
- As classes de LCZ e as variáveis ópticas podem representar fenómenos semelhantes. A validação do classificador urbano no terreno continua pendente. Não publicar modelos operacionais ou predições para locais sem observação.
