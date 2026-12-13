# Etapa 12C · Transferência espacial e estabilidade temporal

GEO-RDI-2027-001 · 13 de Dezembro de 2026

Plano fixado depois de examinar a [etapa 12B](resultados-2025/stage12b/relatorio_12b.md), antes de consultar as temperaturas do período adicional. A pergunta principal é se um modelo ajustado em KaTembe funciona no norte continental sem usar temperatura do norte na estimação.

## Desenho

- Treinar em Junho–Agosto de 2023 e 2025. Reavaliar 2026, já explorado, e reservar Junho–Agosto de 2022, ausente dos arquivos térmicos anteriores. É uma reconstrução retrospectiva. A reserva refere-se à resposta térmica, pois já se usaram dados ópticos históricos e uma máscara terrestre fixa. Não escolher outro período se houver falha. Manter KaNyaka fora da modelação por insuficiência de suporte anterior.
- Aplicar a mesma construção anual de variáveis Sentinel-2 e Dynamic World, a mesma grelha municipal de 100 m e os mesmos critérios Landsat de 12B (3 K, 1 km, pelo menos três datas UTC). Referência por passagem com pelo menos 30% da área terrestre de treino observada. Não estimar fora do suporte medido.
- Sul interno. Reproduzir as quatro partições espaciais de 5 km de 12B e excluir centros a menos de 2 km de qualquer centro terrestre da partição de teste em todos os anos. Verificar a reprodução dos resultados completos de 2026.
- Transferência norte. Usar só KaTembe no treino e no cálculo da referência contemporânea. Remover da zona de treino centros situados a menos de 2 km de qualquer centro terrestre do norte. Avaliar todo o norte elegível sem ajuste ou recentragem no destino. Mostrar por distrito, distância à água, LCZ e presença de classes não vistas no treino.
- Aplicar os mesmos modelos aos dois anos de teste. Comparar desvio zero, regressão linear por mínimos quadrados, Random Forest e XGBoost. Conjunto principal completo de 12B e sensibilidade com a base mais NDMI. Para a regressão, retirar constantes e utilizar a LCZ modal do treino como referência, também para classes não vistas. Manter parâmetros e semente 12027 de 12B. Não optimizar hiperparâmetros no teste. Random Forest completo é o candidato principal fixado com base em 12B.

## Avaliação

O alvo principal é a mediana sazonal das diferenças de LST face à mediana da zona fonte na mesma passagem, agrupando por dia UTC. O sinal do erro é estimado menos observado. Nos mapas absolutos, somar o desvio estimado à referência de cada passagem observada nessa célula e aplicar as medianas por dia e época. Comparar com a mediana da LST observada nos mesmos dias. A diferença de medianas pode diferir da mediana de diferenças. Não interpretar os mapas como previsão autónoma, temperatura do ar ou SUHI.

Reportar MAE, RMSE, viés e R² sobre as mesmas células por ano e domínio. Reamostrar 2 000 vezes quadrículas UTM de 5 km com reposição, mantendo os pares de erros dos modelos. Intervalos percentis de 95% para métricas e ganho de MAE face ao desvio zero. Repetir a 10 km como sensibilidade. Os intervalos são condicionais ao ajuste e às datas observadas. Como diagnóstico de incerteza por local, transportar os quantis 5 e 95 dos erros relativos do sul de 2026 para os outros testes, medir cobertura empírica e não prometer cobertura nominal.

Calcular I global de Moran dos erros relativos, com pesos binários simétricos de vizinhos com lado comum, sem ilhas e com centragem nos centros ligados. Fazer 999 permutações com teste unilateral de agrupamento positivo e corrigir por Holm os quatro casos principais. Calcular semivariograma empírico isotrópico até 10 km com todas as duplas únicas de centros observados e contagens por classe. Inspeccionar também autocorrelação dos erros do sul dentro das partições para diagnosticar fronteiras artificiais.

## Decisão experimental

Exigir, em cada domínio e ano, pelo menos 50% da terra com suporte, 100 células, dez quadrículas de 5 km com pelo menos 30 células cada, R² positivo e limite inferior positivo para o ganho de MAE face a zero no bootstrap de 5 km. Exigir satisfação em ambos os anos para recomendar continuação nesse domínio. Identificar dependência residual e extrapolação mesmo se houver ganho. A triagem não aprova utilização operacional nem uma série térmica completa.
