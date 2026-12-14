# 12E · Protocolo do Artigo 06

GEOLÍTHICA · GEO-RDI-2027-001 · 14 de Dezembro de 2026

## Pergunta e âmbito

Em células vizinhas de Maputo com fracção construída e contexto físico semelhantes, as superfícies com maior NDVI têm menor LST diurna na mesma passagem? Em que tipos de ocupação se consegue medir esse contraste? Há parques com dimensão e cobertura suficientes para medir uma diferença interior–envolvente?

Plano fixado antes dos novos contrastes. A investigação é retrospectiva. Conhecemos os resultados de 12A–D, incluindo a diferença por classes fixas de NDVI e as lacunas costeiras. Teste principal em Junho–Agosto de 2025, replicações descritivas na mesma época de 2022, 2023, 2024 e 2026. Nada se infere sobre o Verão, noites, temperatura do ar, exposição humana ou efeito de plantar árvores. Sem SUHI, série integral ou imputação.

## Integração e elegibilidade

* GeoMoz 0.1.4, distritos de 2017, códigos compostos de província e distrito. Medir acordo com o asset de 07 por centro de célula de 100 m em UTM 36S, manter a intersecção concordante e listar desacordos. Diagnosticar os sete distritos. Restringir comparações ao norte continental e KaTembe, separadamente, como em 12D.
* Preservar terra e QA de 07. Excluir adicionalmente água, zonas húmidas e manguezais de WorldCover 2021. Usar composições anuais de Sentinel-2 e Dynamic World de 12B–D, ≥90% de cobertura por produto. Em 2025 recolher também EVI e indicadores de vegetação e de árvores a 10 m. Não interpretar NDVI como inventário de árvores.
* Auditar perdas por sector e distância à água larga (<1 km, ≥1 km), emissividade, disponibilidade térmica, QA e suporte óptico. Identificar datas UTC distintas e padrões persistentes de exclusão. Não deduzir causas específicas de processos costeiros sem medições.

## Comparação principal e sensibilidades

Seleccionar pares sem consultar magnitudes ou disponibilidade de LST. Dentro de cada distrito e bloco de 2 km, emparelhar NDVI <0,30 com ≥0,50. Exigir separação de 200–1 000 m, mesma faixa de distância à água larga (0–1, 1–3, 3–6, ≥6 km), diferença de distância ≤500 m, altitude ≤10 m, declive ≤3 graus, fracção construída com diferença ≤0,05 e mesma classe (<0,10, 0,10–<0,50 ou ≥0,50). Ordenar ligações por soma das diferenças normalizadas, incluindo distância entre centros, resolver empates por índice da grelha, sem reutilização. Avaliar o equilíbrio e a perda de suporte. Não ajustar limiares em função dos resultados.

Comparar LST baixa vegetação menos alta vegetação na mesma passagem, QA principal ≤3 K e distância à nuvem ≥1 km. Mediana por dia, ≥3 dias comuns por par, mediana por par, por bloco e entre blocos com pesos iguais. Reportar também por classe construída. Para um resultado com suporte espacial mínimo exigir ≥10 blocos, ≥5 quadrículas de 5 km e ≥30 pares. Para avaliar repetibilidade usar bootstrap por quadrículas de 5 km e por datas em separado, 2 000 repetições cada, e retirar uma data ou bloco de cada vez. Manter a limitação de poucos conglomerados explícita. Exigir limites inferiores positivos nos dois intervalos e sinal estável nas exclusões para falar em sinal positivo consistente. Não escolher o melhor subgrupo.

Sensibilidades de 2025 pré-especificadas, uma de cada vez. QA A e B da etapa 07, origem deslocada 1 km, exclusão de culturas mapeadas, restrição de diferença de NDMI ≤0,10, construção ≥10% com relato por classe, e segunda definição de exposição por EVI (<0,20 e ≥0,35). Analisar a robustez à densidade e altura edificada. Relatar células ou análises sem suporte. O NDMI pode fazer parte do mecanismo. A sua restrição muda a pergunta.

## Parques e aplicação

Inventariar parques e jardins OpenStreetMap, assinalar pontos sem área, polígonos incompletos ou ambíguos, ano e ausência de validação de campo. Preferir corte no fim de Agosto de 2025. Núcleo com centros a ≥75 m do limite, pelo menos três células elegíveis, NDVI mediano ≥0,50. Anéis exteriores de 0–100, 100–200, 200–300, 300–500 e 500–1 000 m, excluindo outros parques, água e locais sem suporte. Requerer em cada passagem ≥3 células de núcleo e ≥5 exteriores e pelo menos metade dos centros elegíveis de cada lado, com ≥3 datas comuns. PCI exploratório = mediana exterior menos mediana do núcleo. Examinar perfis e composição. Não declarar um raio de arrefecimento a partir destes anéis isoladamente.

Mapear evidência, lacunas e locais para verificação de campo. A triagem de intervenção exige dados adicionais sobre pessoas, acesso, viabilidade e validação local. Reservar as conclusões do artigo à escala e aos locais efectivamente observados.
