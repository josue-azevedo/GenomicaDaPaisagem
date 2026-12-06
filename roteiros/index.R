#' ---
#' title: "Genômica da paisagem com *Kentropyx calcarata*"
#' subtitle: "Um tutorial passo a passo, da estrutura genética à associação entre genoma e ambiente"
#' author: "Josué Azevedo"
#' date: "`r format(Sys.Date(), '%d/%m/%Y')`"
#' lang: pt-BR
#' output:
#'   html_document:
#'     toc: true
#'     toc_float: true
#'     toc_depth: 2
#'     css: estilo.css
#' ---
#'
#' # Apresentação
#'
#' Este tutorial refaz, passo a passo, as análises de genômica da paisagem de [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860) com o lagarto *Kentropyx calcarata*. Cada roteiro é um script de R comentado. As páginas mostram o mesmo script com o texto completo, as figuras e os resultados. Os scripts e os dados estão no [repositório](https://github.com/josue-azevedo/GenomicaDaPaisagem).
#'
#' ![](figuras/introducao_amostragem.png)
#'
#' # O passo a passo
#'
#' A partir da tabela de SNPs, o tutorial segue esta sequência. Os dois primeiros passos já têm roteiro; os outros estão em preparação.
#'
#' ![](figuras/fluxo_geral.svg)
#'
#' Um resumo de cada roteiro. Cada item leva direto à parte correspondente da página.
#'
#' ## [Roteiro 1. Estrutura genética](01_estrutura_genetica.html)
#'
#' Dos SNPs aos grupos genéticos. É a base de tudo o que vem depois: os grupos e os eixos de variação genética daqui entram como controle nas análises com o clima.
#'
#' 1. [Os arquivos](01_estrutura_genetica.html#os-arquivos): o que há na pasta de dados e de onde vem a matriz de SNPs (iPyrad, VCF, VCFtools).
#' 2. [Ler a tabela de SNPs](01_estrutura_genetica.html#ler-a-tabela-de-snps): a matriz 012, com indivíduos nas linhas e SNPs nas colunas.
#' 3. [Dados faltantes](01_estrutura_genetica.html#dados-faltantes): quanto falta por indivíduo e por SNP, e o filtro aplicado.
#' 4. [Coordenadas dos indivíduos](01_estrutura_genetica.html#coordenadas-dos-indivíduos): ligar cada amostra ao lugar onde foi coletada.
#' 5. [Estrutura genética com o sNMF](01_estrutura_genetica.html#estrutura-genética-com-o-snmf): quantos grupos genéticos existem e quanto de cada grupo há em cada indivíduo.
#' 6. [A estrutura genética no mapa](01_estrutura_genetica.html#a-estrutura-genética-no-mapa): gráficos de pizza por localidade e por indivíduo.
#' 7. [Outra forma de ver a estrutura: PCA](01_estrutura_genetica.html#outra-forma-de-ver-a-estrutura-pca): os eixos principais da variação genética, no gráfico e no mapa.
#'
#' ## [Roteiro 2. Associação genoma-ambiente](02_associacao_genoma_ambiente.html)
#'
#' Quais SNPs variam junto com o clima, depois de descontada a estrutura neutra. Dois métodos, a RDA e o LFMM, e só o que os dois apontam segue adiante.
#'
#' 1. [Preencher os dados faltantes](02_associacao_genoma_ambiente.html#preencher-os-dados-faltantes): imputação com base nos grupos do sNMF.
#' 2. [Das amostras às populações](02_associacao_genoma_ambiente.html#das-amostras-às-populações): frequência dos alelos por localidade e filtro de alelos raros.
#' 3. [O clima](02_associacao_genoma_ambiente.html#o-clima): o que é um raster, de onde vêm os dados e como extrair o clima de cada população.
#' 4. [Quais variáveis usar](02_associacao_genoma_ambiente.html#quais-variáveis-usar): correlação, VIF e os critérios biológicos da escolha.
#' 5. [A estrutura neutra como covariável](02_associacao_genoma_ambiente.html#a-estrutura-neutra-como-covariável): os eixos da PCA que entram como controle.
#' 6. [O que o clima explica sozinho](02_associacao_genoma_ambiente.html#o-que-o-clima-explica-sozinho): seleção passo a passo das variáveis e partição da variância.
#' 7. [RDA](02_associacao_genoma_ambiente.html#o-modelo-final): o modelo final e os SNPs candidatos.
#' 8. [LFMM](02_associacao_genoma_ambiente.html#lfmm): fatores latentes, fator de inflação genômica e SNPs candidatos.
#' 9. [Os candidatos dos dois métodos](02_associacao_genoma_ambiente.html#os-candidatos-dos-dois-métodos): a interseção, no gráfico de Manhattan e no espaço da RDA.
#' 10. [Como é um SNP candidato no mapa](02_associacao_genoma_ambiente.html#como-é-um-snp-candidato-no-mapa): a frequência de alguns candidatos em cada localidade.
#'
#' Os próximos roteiros (paisagem adaptativa, desajuste genômico, dispersão e resgate evolutivo) estão em preparação.
#'
#' Dentro de cada roteiro há links discretos para páginas de alternativa, que mostram outros caminhos para alguns passos (outro método, outra forma de fazer o mapa, outra forma de preparar os dados). Elas ficam nos pontos do roteiro em que fazem sentido, e várias ainda estão em construção.
#'
#' # Como usar
#'
#' Baixe o [repositório](https://github.com/josue-azevedo/GenomicaDaPaisagem) inteiro (botão verde "Code", depois "Download ZIP"), abra um roteiro da pasta `roteiros` no RStudio, ajuste a linha `base_dir` para o seu computador e rode bloco a bloco, na ordem dos roteiros.
