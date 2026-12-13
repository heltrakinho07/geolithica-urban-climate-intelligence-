# Etapa 12A · Protocolo exploratório de Maputo

GEO-RDI-2027-001 · 13 de Dezembro de 2026

**Pergunta.** Em que sectores há dados para estudar diferenças locais da temperatura diurna de superfície entre zonas de maior e menor fracção construída ou vegetação? Este plano foi definido depois de conhecer a disponibilidade térmica global das etapas anteriores, antes de calcular os contrastes 12A. Os limiares seguintes são escolhas experimentais para a triagem. Não há amostra confirmatória independente.

## População e indicadores

- Todas as células terrestres municipais da grelha de 100 m nas etapas 06–07. Os sectores permanecem separados. Analisar a LCZ filtrada de cerca de 2018 e a distância ao centro mais próximo de água larga ligada ao mar da etapa 11B, incluindo a baía. Reportar [0,1), [1,3), [3,6) e ≥6 km. Manter classes sem informação visíveis.
- Fixar a superfície óptica de Junho–Agosto de 2025 e agrupar por dia UTC. Usar a regra da etapa 10A para Dynamic World, com pelo menos três datas por ponto de 10 m e cobertura de pelo menos 90% da célula. Classificar como construída uma subcélula com classe 6 e probabilidade ≥0,60 em pelo menos 30% das suas datas observadas. Fracções classificadas em [0,10%), [10,50%) e ≥50%. Quantificar divergências face à máscara original, que contava cenas.
- Sentinel-2 SR harmonizado, SCL 4 ou 5 e NDVI mediano por subcélula em pelo menos três datas, depois média sobre o suporte disponível de pelo menos 90%. Classes abaixo de 0,30, de 0,30 a menos de 0,50 e de 0,50 em diante. Os dois indicadores usam Sentinel-2 e são correlacionados.
- Verificação externa com Google Open Buildings v3. Contar centróides de detecções com confiança ≥0,75 e ≥0,90 por célula. Comparar a frequência de pelo menos uma detecção e as contagens por classe, incluindo as discordâncias. Ausência de detecção não prova ausência de construção. Uma estrada pode ser urbana sem conter um edifício. Sem rótulos contemporâneos independentes não estimar exactidão de classificação.

## Suporte e contrastes

1. Usar os arquivos Landsat 8/9 de 2015, 2018, 2021, 2023, 2025 e 2026 e as duas épocas de 07. Contar datas UTC válidas distintas. Reportar a fracção com ≥3 datas em cada estrato com denominador fixo, incluindo distritos e cruzamentos com distância. Principal de 3 K e 1 km. Sensibilidades A de 5 K e 1 km e B de 5 K e 0,5 km. Verificar as células comuns aos seis anos. Não inferir uso do solo histórico a partir de 2025.
2. Piloto principal em Junho–Agosto de 2025. Examinar Janeiro–Março e repetir nas mesmas localizações em 2023 e 2026 para avaliar estabilidade descritiva. Cada braço exige ≥3 datas por célula na época. Comparar ≥50% com <10% de construção e, separadamente, NDVI <0,30 com ≥0,50. Não juntar os dois contrastes nem os interpretar como efeitos ajustados.
3. Comparar medianas de LST na mesma passagem, sector, faixa de distância à água, faixa de altitude SRTM de 20 m e quadrícula UTM de 2 km. Exigir ≥5 células por braço em cada comparação. Resumir pela mediana dos estratos por bloco e dia, depois pela mediana dos dias por bloco (≥3 dias), finalmente pela mediana dos blocos. Contar um dia uma vez. Apresentar dispersão entre blocos, retiradas de um dia e de um bloco, e deslocamento de 1 km nos dois eixos. Não interpretar estes intervalos como intervalos de confiança. Não preencher lacunas.
4. Triagem preliminar de viabilidade para um futuro estudo GeoAI por sector e contraste. Exigir no cenário principal ≥50% de cobertura e ≥100 células suportadas em cada braço, ≥10 blocos com ≥3 dias de comparação, ≥5 datas no conjunto e ≥3 quadrículas distintas de 5 km pelos centros dos blocos. Verificar sensibilidade à origem da grelha. Estes mínimos não asseguram independência espacial, capacidade preditiva ou validação de um modelo. Não treinar modelos nesta etapa.

A análise é intramunicipal e descritiva. Não aprova referências rurais, não calcula SUHI, não altera a região e não inicia a série térmica integral.
