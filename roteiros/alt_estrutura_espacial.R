#' ---
#' title: "Alternativa: estrutura genética com modelos espaciais"
#' subtitle: "Genômica da paisagem com *Kentropyx calcarata*"
#' author: "Josué Azevedo"
#' date: "`r format(Sys.Date(), '%d/%m/%Y')`"
#' lang: pt-BR
#' output:
#'   html_document:
#'     css: estilo.css
#' ---
#'
#' ::: {.em-construcao}
#' **Página em construção.** O conteúdo abaixo é o plano do que ela vai cobrir.
#' :::
#'
#' No roteiro 1, a estrutura genética foi estimada com o sNMF, que olha só para os genótipos. Esta página vai repetir a análise, com os mesmos dados, usando dois métodos que incluem a posição geográfica dos indivíduos.
#'
#' O que está previsto:
#'
#' - TESS3 (pacote tess3r): mesma ideia do sNMF, com a restrição de que indivíduos próximos tendem a ter ancestralidades parecidas.
#' - conStruct: separa o que é grupo discreto do que é isolamento por distância dentro de cada grupo.
#' - Comparação dos três resultados, lado a lado, nos gráficos de barras e no mapa.
#'
#' [Voltar ao roteiro 1](01_estrutura_genetica.html)
