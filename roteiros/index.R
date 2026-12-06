#' ---
#' title: "Genômica da paisagem com *Kentropyx calcarata*"
#' subtitle: "Um tutorial passo a passo, da estrutura genética à associação entre genoma e ambiente"
#' author: "Josué Azevedo"
#' date: "`r format(Sys.Date(), '%d/%m/%Y')`"
#' lang: pt-BR
#' output:
#'   html_document:
#'     css: estilo.css
#' ---
#'
#' Este tutorial refaz, passo a passo, as análises de genômica da paisagem de [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860) com o lagarto *Kentropyx calcarata*. Cada roteiro é um script de R comentado. As páginas abaixo mostram o mesmo script com o texto completo, as figuras e os resultados.
#'
#' ![](figuras/introducao_amostragem.png)
#'
#' # Roteiros
#'
#' 1. [Estrutura genética](01_estrutura_genetica.html): dos SNPs aos grupos genéticos, com sNMF e PCA.
#' 2. [Associação genoma-ambiente](02_associacao_genoma_ambiente.html): variáveis climáticas, RDA, LFMM e SNPs candidatos.
#'
#' Os próximos roteiros (paisagem adaptativa, desajuste genômico, dispersão e resgate evolutivo) estão em preparação.
#'
#' # Alternativas
#'
#' Os roteiros seguem os métodos do artigo. Estas páginas mostram outros caminhos para alguns passos. Várias ainda estão em construção.
#'
#' - [Um mapa mais elaborado](alt_mapa_base.html)
#' - [O LFMM com as variáveis originais](alt_lfmm.html)
#' - [Preparar os rasters de clima](alt_rasters_clima.html)
#' - [O parâmetro alfa do sNMF](alt_snmf_alfa.html)
#' - [Estrutura genética com modelos espaciais](alt_estrutura_espacial.html)
#' - [Genomas de referência e ressequenciamento](alt_genomas_completos.html)
#'
#' # Como usar
#'
#' Os scripts, os dados e as instruções estão no repositório. Baixe a pasta inteira, abra um roteiro no RStudio, ajuste a linha `base_dir` para o seu computador e rode bloco a bloco.
