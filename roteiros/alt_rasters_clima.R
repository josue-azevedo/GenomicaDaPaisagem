#' ---
#' title: "Alternativa: preparar os rasters de clima"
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
#' No roteiro 2, o arquivo de clima já chega pronto: 19 variáveis bioclimáticas, recortadas para a área da espécie, na projeção de Behrmann e em células de cerca de 16,7 km. Esta página vai mostrar como montar esse arquivo desde o início, para a sua espécie e a sua área.
#'
#' O que está previsto:
#'
#' - O que é um raster: células, resolução, extensão e sistema de coordenadas.
#' - De onde baixar: CHELSA e WorldClim, o que muda entre os dois e quando escolher cada um.
#' - As 19 variáveis bioclimáticas, uma a uma.
#' - Baixar pelo R, recortar para a área de estudo e guardar só o recorte.
#' - Mudar a projeção para uma de área igual e agregar as células para a resolução da análise.
#' - Definir as populações: indivíduos na mesma célula do raster.
#' - O mesmo procedimento para os cenários de clima futuro, que entram nos roteiros seguintes.
#'
#' [Voltar ao roteiro 2](02_associacao_genoma_ambiente.html)
