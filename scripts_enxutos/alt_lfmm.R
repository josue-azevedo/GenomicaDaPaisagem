# Alternativa: o LFMM com as variáveis originais
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

library(LEA)       # LFMM

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# -----------------------------------------------------------------------
# O que vem do roteiro 2
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# Um exemplo com uma variável
# -----------------------------------------------------------------------

mod_exemplo <- lfmm2(input = AllFreq, env = Env[, "bio_18"], K = bestK)

teste_exemplo <- lfmm2.test(object = mod_exemplo, input = AllFreq, env = Env[, "bio_18"], full = FALSE, genomic.control = TRUE)

# Fator de inflação genômica desse teste.
round(teste_exemplo$gif, 2)

hist(teste_exemplo$pvalues, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "LFMM, bio_18: valores de p")

# -----------------------------------------------------------------------
# As quatro variáveis, com três valores de K
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# SNPs candidatos
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# Comparação com a rota principal
# -----------------------------------------------------------------------

# Quantos candidatos cada versão do LFMM aponta, quantos coincidem com a RDA e quantos as duas versões têm em comum.
comparacao <- data.frame(versao = c("Eixos da PCA (roteiro 2)", "Variáveis originais (esta página)"), candidatos_LFMM = c(length(cand_lfmm), length(cand_direto)), em_comum_com_RDA = c(length(cand_snp_lfmm_rda), length(intersect(cand_direto, outliers_RDA))))

comparacao

# Candidatos apontados pelas duas versões do LFMM.
length(intersect(cand_lfmm, cand_direto))

# SNPs apontados pela RDA e pelas duas versões do LFMM.
intersect(intersect(cand_direto, outliers_RDA), cand_snp_lfmm_rda)
