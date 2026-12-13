# Etapa 12D · Morfologia, ambiente e dependência espacial

GEO-RDI-2027-001 · 13 de Dezembro de 2026

## Pergunta e separação dos dados

A informação da vizinhança reduz o erro de temperatura relativa e a sua concentração espacial quando se transfere o modelo de KaTembe para o norte continental? Este plano antecede a extracção da LST de 2024 para o novo ajuste. A etapa 11B já examinou a disponibilidade térmica de 2024 e as análises anteriores usaram informação óptica. É uma avaliação retrospectiva adicional entre anos de treino, sem independência integral.

- Junho–Agosto. Ajustar com 2023 e 2025 e aplicar os mesmos coeficientes a 2022 e 2026 (reprodução e estabilidade) e 2024 (teste principal). Sem mudar o período se o suporte falhar. KaNyaka permanece excluída pelas limitações de 12A.
- Reutilizar a grelha, a resposta por passagem e a referência da [etapa 12C](transfer-protocol.md). ST_QA ≤3 K, ST_CDIST ≥1 km e três dias válidos. Treinar só com KaTembe. Não usar temperaturas de teste, nem no cálculo de vizinhanças. Preservar os dados antigos e as lacunas. Não calcular SUHI ou treinar um modelo operacional.
- Quatro partições em KaTembe com blocos de 5 km e separação de 2 km, mais transferência de todo o norte continental com separação de 2 km. Testar também blocos de 3 e 8 km em KaTembe com a mesma separação. Se algum desenho não deixar área de treino suficiente, publicar a perda de suporte. Reamostrar quadrículas de 5 e 10 km na avaliação. O norte é sempre uma área externa inteira.

## Variáveis e modelos

Referência linear por mínimos quadrados de 12C com NDMI mais relevo, hidrografia, fracção construída e LCZ. Distinguir a contribuição da regularização e das novas variáveis. Usar regressão ridge sobre preditores padronizados apenas no treino, penalização 0,01 vezes o tamanho do treino e intercepto livre. Omitir constantes e LCZ modal. Não ajustar parâmetros nos testes.

1. Ridge de referência. Acrescentar, em separado, altura média GHSL de 2018 e logaritmo de um mais o número de centróides Open Buildings v3 com confiança ≥0,75 por hectare (morfologia local).
2. **Candidato principal** — regressão espacial SLX com morfologia local e médias dos preditores de vizinhos até 500 m, excluindo o próprio centro. Usar NDMI, fracção construída, densidade e altura, mais dispersão de altura. Exigir ≥5 vizinhos terrestres do sector com dados e ≥80% do conjunto terrestre disponível. Sensibilidade a 1 km. A vizinhança usa apenas covariáveis observáveis, incluindo do destino. Não usar a LST vizinha. Comparar modelos em células idênticas. Separar cobertura bruta de suporte comum.
3. Extensões exploratórias separadas do SLX de 500 m. Albedo de onda curta de céu negro MODIS MCD43A3, qualidade obrigatória zero, mediana de ≥3 datas centrais da época. ET do MOD16A2 regular, controlo de qualidade principal, média por dia de ≥3 intervalos completos de oito dias dentro da época. Conservar a escala de suporte MODIS. Não misturar versões com preenchimento de lacunas.
4. ERA5-Land horário. Para cada passagem, humidade superficial nos três dias precedentes às 06 UTC. Projecção do vento de 10 m às 07 UTC sobre a direcção da água larga mais próxima para terra e variação desde a 01 UTC. Verificar o horário das cenas. Agregar por mediana sobre ≥3 dias térmicos válidos da célula. São indicadores regionais, não detecções de brisa ou medições locais. Testar humidade e vento em separado, verificando quantas células nativas sustentam cada extensão.

Os produtos estáticos têm datas distintas. Os índices e os dados ambientais da própria época destinam-se à reconstrução. Cada extensão é comparada com o SLX reajustado ao mesmo suporte. Não preencher entradas ausentes. Se um produto não cobrir o domínio, manter a limitação explícita. Exigir pelo menos 100 células no treino de cada ano e no teste de cada partição para classificar a comparação como completa. Relatar resultados parciais separadamente.

## Decisão

Reportar MAE, RMSE, viés, R², cobertura, resíduos, I de Moran com pesos binários entre vizinhos de lado, semivariograma e ganho de MAE por bootstrap pareado de 2 000 repetições por blocos. Usar semente 12027. Ganho positivo favorece o candidato. Mapear o erro apenas em centros observados. Examinar a faixa a menos de 1 km da água e locais persistentemente mal estimados em 12C.

Para recomendar substituir a referência, exigir nos dois sectores em 2024 pelo menos 50% de cobertura terrestre, dez quadrículas de 5 km com ≥30 células, ganho ≥0,05 °C, limite inferior do intervalo de 95% do ganho acima de zero nas duas escalas, R² positivo e redução do I de Moran. Exigir também ganho positivo em 2022 e 2026. Estes limiares são experimentais. Não escolher uma alternativa vencedora depois de observar os dados. A incerteza é condicional à amostra e ao ajuste.
