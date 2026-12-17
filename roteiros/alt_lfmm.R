#' ---
#' title: "Alternativa: o LFMM com as variáveis originais"
#' subtitle: "Genômica da paisagem em organismos terrestres"
#' author: "Josué A. R. Azevedo"
#' date: "`r format(Sys.Date(), '%d/%m/%Y')`"
#' lang: pt-BR
#' output:
#'   html_document:
#'     css: estilo.css
#' ---
#'
#' ::: {.em-construcao}
#' **Página em revisão.** O texto desta página ainda precisa ser conferido por completo pelo autor.
#' :::
#'
#' No roteiro 2, o LFMM testa cada SNP contra os eixos de uma PCA do clima, como no artigo. Uma pergunta natural é: por que não testar cada variável climática diretamente? Esta página faz isso, com os mesmos dados, e compara o resultado com o da rota principal.
#'
#' Ela usa o que o roteiro 2 gravou. Rode o roteiro 2 antes.
#'
#' # Antes de começar

library(LEA)       # LFMM

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

#' # O que vem do roteiro 2

# Lista com os objetos gravados no fim do roteiro 2.
resultados_GEA <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))

names(resultados_GEA)

# Frequências dos alelos: populações (localidades) nas linhas, SNPs nas colunas.
AllFreq <- resultados_GEA$AllFreq

dim(AllFreq)

# As quatro variáveis climáticas de cada população, já padronizadas (média 0, desvio padrão 1).
Env <- resultados_GEA$Env

head(round(Env, 2))

# Candidatos da rota principal: da RDA, do LFMM com os eixos da PCA, e dos dois.
outliers_RDA <- resultados_GEA$outliers_RDA

cand_lfmm <- resultados_GEA$cand_lfmm

cand_snp_lfmm_rda <- resultados_GEA$cand_snp_lfmm_rda

# O mesmo K do roteiro 1.
bestK <- 6

#' # Um exemplo com uma variável
#'
#' O modelo é o mesmo do roteiro 2. Só muda o que entra em `env`: uma coluna da tabela de clima, em vez de um eixo da PCA.

mod_exemplo <- lfmm2(input = AllFreq, env = Env[, "bio_18"], K = bestK)

teste_exemplo <- lfmm2.test(object = mod_exemplo, input = AllFreq, env = Env[, "bio_18"], full = FALSE, genomic.control = TRUE)

# Fator de inflação genômica desse teste.
round(teste_exemplo$gif, 2)

#+ fig.width=7, fig.height=4
hist(teste_exemplo$pvalues, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "LFMM, bio_18: valores de p")

#' # As quatro variáveis, com três valores de K
#'
#' Como no roteiro 2, rodamos com *K* - 1, *K* e *K* + 1 e, para cada variável, ficamos com o valor que dá o fator de inflação mais perto de 1.

Ks <- c(bestK - 1, bestK, bestK + 1)

# Tabela para guardar o fator de inflação de cada combinação de K e variável.
gif_direto <- matrix(NA, nrow = length(Ks), ncol = ncol(Env), dimnames = list(paste0("K", Ks), colnames(Env)))

# Lista para guardar os valores de p de cada combinação.
p_direto <- list()

for (k in Ks) {
  for (v in colnames(Env)) {
    modelo <- lfmm2(input = AllFreq, env = Env[, v], K = k)
    teste <- lfmm2.test(object = modelo, input = AllFreq, env = Env[, v], full = FALSE, genomic.control = TRUE)
    gif_direto[paste0("K", k), v] <- teste$gif
    p_direto[[paste0("K", k, "_", v)]] <- as.vector(teste$pvalues)
  }
}

round(gif_direto, 2)

# Para cada variável (cada coluna da tabela), o K cujo fator de inflação fica mais perto de 1.
K_por_variavel <- Ks[apply(abs(gif_direto - 1), 2, which.min)]

names(K_por_variavel) <- colnames(Env)

K_por_variavel

#' Os fatores de inflação ficam entre `r round(min(gif_direto), 2)` e `r round(max(gif_direto), 2)`. Só a sazonalidade da temperatura (bio_4) fica perto de 1. Nas outras três variáveis o fator continua bem acima de 1 com qualquer *K*: um pouco menos do que no primeiro eixo da PCA do roteiro 2, mas longe de um teste bem calibrado. Testar as variáveis diretamente, portanto, não resolve a inflação. Ela vem de o clima e a estrutura das populações variarem juntos no espaço, e isso não muda com a forma de apresentar o clima ao modelo.
#'
#' # SNPs candidatos

# Mesmo limite do roteiro 2: 0,01 dividido pelo número de SNPs.
thres_lfmm <- 0.01 / ncol(AllFreq)

# Candidatos de cada variável, com o K escolhido para ela.
cand_direto_variaveis <- list()

for (v in colnames(Env)) {
  p_v <- p_direto[[paste0("K", K_por_variavel[v], "_", v)]]
  cand_direto_variaveis[[v]] <- colnames(AllFreq)[p_v < thres_lfmm]
}

# Quantos em cada variável.
sapply(cand_direto_variaveis, length)

# Um SNP é candidato se foi apontado em pelo menos uma das quatro variáveis.
cand_direto <- unique(unlist(cand_direto_variaveis))

length(cand_direto)

#' A vantagem desta versão aparece aqui: cada candidato vem ligado a uma variável com nome e unidade, e não a um eixo que mistura as quatro.
#'
#' # Comparação com a rota principal

# Quantos candidatos cada versão do LFMM aponta, quantos coincidem com a RDA e quantos as duas versões têm em comum.
comparacao <- data.frame(versao = c("Eixos da PCA (roteiro 2)", "Variáveis originais (esta página)"), candidatos_LFMM = c(length(cand_lfmm), length(cand_direto)), em_comum_com_RDA = c(length(cand_snp_lfmm_rda), length(intersect(cand_direto, outliers_RDA))))

comparacao

# Candidatos apontados pelas duas versões do LFMM.
length(intersect(cand_lfmm, cand_direto))

# SNPs apontados pela RDA e pelas duas versões do LFMM.
intersect(intersect(cand_direto, outliers_RDA), cand_snp_lfmm_rda)

#' Com as variáveis originais, o LFMM aponta `r length(cand_direto)` SNPs, contra `r length(cand_lfmm)` com os eixos da PCA, e `r length(intersect(cand_direto, outliers_RDA))` deles coincidem com a RDA, contra `r length(cand_snp_lfmm_rda)`. As duas versões do LFMM têm `r length(intersect(cand_lfmm, cand_direto))` candidatos em comum.
#'
#' As duas versões chegam a resultados parecidos: a maior parte dos candidatos é a mesma, e a coincidência com a RDA é quase igual. O que a versão direta acrescenta é a leitura, porque cada candidato fica ligado a uma variável. O que ela não faz é melhorar o controle da estrutura neutra. A rota principal fica com os eixos da PCA porque é o que foi feito no artigo, e esta página mostra que a conclusão não depende dessa escolha.
#'
#' ::: {.em-construcao}
#' **Ainda previsto para esta página:** o que são os fatores latentes e como eles absorvem a estrutura neutra, e a comparação entre o controle por Bonferroni e o controle da taxa de falsas descobertas.
#' :::
#'
#' [Voltar ao roteiro 2](02_associacao_genoma_ambiente.html)
