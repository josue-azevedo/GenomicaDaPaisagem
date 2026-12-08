# 2. Associação genoma-ambiente
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages(c("terra", "vegan", "robust")); BiocManager::install("qvalue")
library(LEA)       # imputação e LFMM
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(terra)     # rasters
library(vegan)     # RDA e PCA
library(robust)    # distância de Mahalanobis robusta
library(qvalue)    # correção para testes múltiplos
library(ggplot2)   # figuras

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta de resultados do roteiro 1 (de onde lemos) e deste roteiro (onde gravamos).
dir_roteiro1 <- file.path("outputs", "01_estrutura_genetica")

out_dir <- file.path("outputs", "02_associacao_genoma_ambiente")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem do roteiro 1
# -----------------------------------------------------------------------

# Matriz de genótipos filtrada: indivíduos nas linhas, SNPs nas colunas, NA nos dados faltantes.
genotipes_t <- readRDS(file.path(dir_roteiro1, "genotipes_t.rds"))

dim(genotipes_t)

genotipes_t[1:6, 1:5]

# Projeto do sNMF, com todas as rodadas.
project.snmf <- load.snmfProject(file.path(dir_roteiro1, "Ken_calcarata_genotypes.snmfProject"))

# O mesmo K e a mesma repetição escolhidos no roteiro 1.
bestK <- 6

bestrun <- which.min(cross.entropy(project.snmf, K = bestK))

bestrun

# Coordenadas, na ordem das linhas da matriz de genótipos.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

# -----------------------------------------------------------------------
# Preencher os dados faltantes: imputação de dados {#preencher-os-dados-faltantes}
# -----------------------------------------------------------------------

# O LEA grava a matriz imputada ao lado do arquivo de entrada. Para ela ficar na pasta deste roteiro, copiamos o arquivo .lfmm para cá.
arquivo_lfmm <- file.path(out_dir, "Ken_calcarata_genotypes.lfmm")

file.copy(file.path(dir_roteiro1, "Ken_calcarata_genotypes.lfmm"), arquivo_lfmm, overwrite = TRUE)

# method = "mode" dá a cada célula vazia o genótipo mais provável segundo o modelo do sNMF.
impute(project.snmf, arquivo_lfmm, method = "mode", K = bestK, run = bestrun)

# Ler a matriz imputada e devolver os nomes das linhas e das colunas.
genotipes_imp <- read.lfmm(file.path(out_dir, "Ken_calcarata_genotypes.lfmm_imputed.lfmm"))

rownames(genotipes_imp) <- rownames(genotipes_t)

colnames(genotipes_imp) <- colnames(genotipes_t)

# O mesmo canto da matriz antes (com NA) e depois da imputação.
genotipes_t[1:6, 1:8]

genotipes_imp[1:6, 1:8]

# Não pode sobrar nenhum 9, que é o código de dado faltante do LEA.
sum(genotipes_imp == 9)

# -----------------------------------------------------------------------
# Das amostras às populações
# -----------------------------------------------------------------------

loc_id <- kentropyx_RAD_coor$loc_id

# Número de populações (localidades).
length(unique(loc_id))

# Quantas populações têm 1, 2, 3 ou 4 indivíduos.
table(table(loc_id))

# rowsum() soma os genótipos dos indivíduos de cada população.
soma_pop <- rowsum(genotipes_imp, group = loc_id)

# Número de indivíduos de cada população, na ordem das linhas de soma_pop.
n_ind_pop <- table(loc_id)[rownames(soma_pop)]

# Cada indivíduo tem duas cópias do genoma. Dividindo a soma por 2 vezes o número de indivíduos, temos a frequência do alelo, de 0 a 1.
AllFreq <- soma_pop / (2 * as.vector(n_ind_pop))

AllFreq[1:6, 1:6]

dim(AllFreq)

# -----------------------------------------------------------------------
# Filtro de frequência entre populações
# -----------------------------------------------------------------------

freq_mean <- colMeans(AllFreq)

hist(freq_mean, breaks = 50, col = "grey60", border = "white", xlab = "Frequência média do alelo entre populações", ylab = "Número de SNPs", main = "Frequência alélica média")

abline(v = c(0.05, 0.95), col = "red", lty = 2)

# round() evita que diferenças de arredondamento na décima casa decimal decidam o destino de um SNP que está exatamente em 0,05.
manter <- round(freq_mean, 10) > 0.05 & round(freq_mean, 10) < 0.95

AllFreq <- AllFreq[, manter]

dim(AllFreq)

# Os três tamanhos da tabela de SNPs ao longo do caminho.
data.frame(etapa = c("Matriz do VCFtools", "Até 20% de dados faltantes por SNP (roteiro 1)", "Frequência média entre populações de 0,05 a 0,95"), SNPs = c(33409, ncol(genotipes_t), ncol(AllFreq)))

# Coordenadas das populações: a média das coordenadas dos indivíduos de cada uma, em metros (long, lat) e em graus (long_wgs, lat_wgs).
Coordinates <- aggregate(kentropyx_RAD_coor[, c("long", "lat", "long_wgs", "lat_wgs")], by = list(loc_id = loc_id), FUN = mean)

# Colocar na ordem das linhas da tabela de frequências.
Coordinates <- Coordinates[match(rownames(AllFreq), Coordinates$loc_id), ]

# Tem que dar TRUE.
all(Coordinates$loc_id == rownames(AllFreq))

head(Coordinates)

# -----------------------------------------------------------------------
# O clima
# -----------------------------------------------------------------------

clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

clima

names(clima)

# Os contornos dos países, na mesma projeção do raster, para os mapas.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

paises <- st_transform(paises, crs(clima))

# Conferir: uma variável no mapa, com as populações por cima. As coordenadas estão em metros, como o raster.
plot(clima[["bio_5"]], axes = FALSE, main = "bio_5: temperatura máxima do mês mais quente (°C)")

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 1.1)

# Valor de cada variável em cada população. extract() lê o raster nos pontos dados.
# Os pontos das populações, na mesma projeção do raster (coordenadas em metros).
pontos <- vect(Coordinates, geom = c("long", "lat"), crs = crs(clima))

Env_bruto <- extract(clima, pontos, ID = FALSE)

rownames(Env_bruto) <- Coordinates$loc_id

head(round(Env_bruto[, 1:8], 2))

# Não pode haver população sem valor de clima.
sum(is.na(Env_bruto))

# -----------------------------------------------------------------------
# Quais variáveis usar
# -----------------------------------------------------------------------

candidatas <- paste0("bio_", c(3, 4, 5, 9, 10, 14, 15, 17, 18))

# O quanto cada candidata varia entre as populações: mínimo, mediana e máximo.
round(apply(Env_bruto[, candidatas], 2, quantile, probs = c(0, 0.5, 1)), 1)

# Correlação entre as candidatas, nas populações.
round(cor(Env_bruto[, candidatas]), 2)

# Função que calcula o VIF de cada coluna de uma tabela.
calcular_vif <- function(tabela) {
  vif <- rep(NA, ncol(tabela))
  names(vif) <- colnames(tabela)
  for (v in colnames(tabela)) {
    # Regressão da variável v contra todas as outras.
    modelo <- lm(tabela[, v] ~ ., data = tabela[, setdiff(colnames(tabela), v), drop = FALSE])
    vif[v] <- 1 / (1 - summary(modelo)$r.squared)
  }
  vif
}

# VIF das nove candidatas juntas.
round(calcular_vif(Env_bruto[, candidatas]), 1)

restantes <- candidatas

while (max(calcular_vif(Env_bruto[, restantes])) >= 5) {
  vif_atual <- calcular_vif(Env_bruto[, restantes])
  cat("Sai ", names(which.max(vif_atual)), ", com VIF de ", round(max(vif_atual), 1), "\n", sep = "")
  restantes <- setdiff(restantes, names(which.max(vif_atual)))
}

# As que sobraram, e o VIF de cada uma.
restantes

round(calcular_vif(Env_bruto[, restantes]), 1)

selected_bio_var <- c("bio_4", "bio_5", "bio_15", "bio_18")

# VIF das quatro escolhidas.
round(calcular_vif(Env_bruto[, selected_bio_var]), 2)

# As quatro variáveis no mapa, com as populações.
plot(clima[[selected_bio_var]], axes = FALSE, fun = function() {
  plot(st_geometry(paises), border = "grey30", add = TRUE)
  points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.8)
})

# A distribuição de cada variável nas populações.
par(mfrow = c(1, 4), mar = c(4.5, 4, 2, 1))

for (v in selected_bio_var) {
  hist(Env_bruto[, v], col = "grey60", border = "white", main = v, xlab = "Valor na população", ylab = "Número de populações")
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

Env <- scale(Env_bruto[, selected_bio_var], center = TRUE, scale = TRUE)

# Guardar a média e o desvio de cada variável: serão necessários para aplicar a mesma escala a outros mapas de clima, no próximo roteiro.
center_env <- attr(Env, "scaled:center")

scale_env <- attr(Env, "scaled:scale")

Env <- as.data.frame(Env)

head(round(Env, 2))

# -----------------------------------------------------------------------
# A estrutura neutra como covariável
# -----------------------------------------------------------------------

pca <- rda(AllFreq, scale = TRUE)

screeplot(pca, type = "barplot", npcs = 10, main = "PCA das frequências alélicas")

# Proporção da variação em cada um dos dez primeiros eixos.
round(summary(pca)$cont$importance[, 1:10], 3)

# Posição de cada população nos três primeiros eixos.
PCs <- scores(pca, choices = 1:3, display = "sites", scaling = 0)

# Uma tabela só, com tudo o que entra nos modelos: coordenadas, eixos da PCA e clima.
Variables <- data.frame(Coordinates, PCs, Env)

head(Variables)

# -----------------------------------------------------------------------
# O que o clima explica sozinho
# -----------------------------------------------------------------------

# Modelo vazio (sem nenhuma variável) e modelo cheio (com as quatro), sem descontar a estrutura neutra.
RDA0 <- rda(AllFreq ~ 1, data = Variables)

RDAfull <- rda(as.formula(paste("AllFreq ~", paste(selected_bio_var, collapse = " + "))), data = Variables)

# O teste de cada variável é feito por permutação, que envolve sorteio. A semente fixa o sorteio, para o resultado ser o mesmo a cada rodada.
set.seed(123)

# Seleção passo a passo: uma variável só entra se o valor de p for menor que 0,01.
mod <- ordiR2step(RDA0, RDAfull, Pin = 0.01, R2permutations = 1000, R2scope = TRUE, trace = FALSE)

mod$anova

termos_clima <- paste(selected_bio_var, collapse = " + ")

# Modelo completo: clima, estrutura neutra (eixos da PCA) e geografia (coordenadas).
pRDAfull <- rda(as.formula(paste("AllFreq ~", termos_clima, "+ PC1 + PC2 + PC3 + long + lat")), data = Variables)

# Só o clima, descontadas a estrutura e a geografia.
pRDAclim <- rda(as.formula(paste("AllFreq ~", termos_clima, "+ Condition(PC1 + PC2 + PC3 + long + lat)")), data = Variables)

# Só a estrutura neutra, descontados o clima e a geografia.
pRDAstruct <- rda(as.formula(paste("AllFreq ~ PC1 + PC2 + PC3 + Condition(", termos_clima, "+ long + lat)")), data = Variables)

# Só a geografia, descontados o clima e a estrutura.
pRDAgeog <- rda(as.formula(paste("AllFreq ~ long + lat + Condition(", termos_clima, "+ PC1 + PC2 + PC3)")), data = Variables)

particao <- data.frame(modelo = c("Completo", "Só clima", "Só estrutura neutra", "Só geografia"), R2_ajustado = c(RsquareAdj(pRDAfull)$adj.r.squared, RsquareAdj(pRDAclim)$adj.r.squared, RsquareAdj(pRDAstruct)$adj.r.squared, RsquareAdj(pRDAgeog)$adj.r.squared))

particao$R2_ajustado <- round(particao$R2_ajustado, 3)

particao

# -----------------------------------------------------------------------
# O modelo final
# -----------------------------------------------------------------------

# Fórmula do modelo: frequências explicadas pelas variáveis climáticas, descontados os três eixos da PCA.
formula_rda <- as.formula(paste("AllFreq ~", paste(selected_bio_var, collapse = " + "), "+ Condition(PC1 + PC2 + PC3)"))

formula_rda

RDA_env <- rda(formula_rda, data = Variables)

RDA_env

# Quanto da variação genética o clima explica, já descontando a estrutura neutra.
RsquareAdj(RDA_env)

# Para comparar: o modelo cheio ajustado acima, sem descontar a estrutura neutra.
RsquareAdj(RDAfull)

screeplot(RDA_env, main = "Eixos da RDA")

# Proporção da variação explicada pelo clima que cabe a cada eixo.
importancia <- summary(RDA_env)$concont$importance

round(importancia, 3)

# Número de eixos necessários para somar pelo menos 80% (terceira linha da tabela: proporção acumulada).
K_rda <- which(importancia[3, ] >= 0.8)[1]

K_rda

# -----------------------------------------------------------------------
# SNPs candidatos pela RDA
# -----------------------------------------------------------------------

rdadapt <- function(rda, K) {
  # Posição de cada SNP nos K primeiros eixos, padronizada.
  zscores <- apply(rda$CCA$v[, 1:K], 2, scale)
  # Distância robusta de cada SNP ao centro da nuvem.
  distancia <- covRob(zscores, distance = TRUE, na.action = na.omit, estim = "pairwiseGK")$dist
  # Fator de inflação genômica: quanto as distâncias estão infladas em relação ao esperado por acaso.
  gif <- median(distancia) / qchisq(0.5, df = K)
  # Valor de p de cada SNP, depois de corrigir a inflação.
  p.values <- pchisq(distancia / gif, df = K, lower.tail = FALSE)
  list(gif = gif, resultado = data.frame(p.values = p.values, q.values = qvalue(p.values)$qvalues))
}

rdadapt_env <- rdadapt(RDA_env, K_rda)

# Fator de inflação genômica.
round(rdadapt_env$gif, 2)

head(rdadapt_env$resultado)

hist(rdadapt_env$resultado$p.values, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "RDA: distribuição dos valores de p")

# São dezenas de milhares de testes. Com a correção de Bonferroni, o limite de 0,01 é dividido pelo número de SNPs.
thres_env <- 0.01 / nrow(rdadapt_env$resultado)

thres_env

# Nomes dos SNPs abaixo do limite.
outliers_RDA <- colnames(AllFreq)[rdadapt_env$resultado$p.values < thres_env]

length(outliers_RDA)

head(outliers_RDA)

# Gráfico de Manhattan: um ponto por SNP, e quanto mais alto, menor o valor de p. Em laranja, os candidatos.
plot(-log10(rdadapt_env$resultado$p.values), pch = 19, cex = 0.4, col = ifelse(colnames(AllFreq) %in% outliers_RDA, "darkorange", "grey70"), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p)", main = "RDA: SNPs candidatos")

abline(h = -log10(thres_env), col = "red", lty = 2)

# Posição dos SNPs e das variáveis climáticas nos dois primeiros eixos da RDA.
TAB_loci <- as.data.frame(scores(RDA_env, choices = 1:2, display = "species", scaling = "none"))

TAB_loci$tipo <- ifelse(rownames(TAB_loci) %in% outliers_RDA, "Candidato", "Neutro")

TAB_var <- as.data.frame(scores(RDA_env, choices = 1:2, display = "bp"))

TAB_var

# Os SNPs neutros são desenhados primeiro, para os candidatos ficarem por cima. As setas das variáveis são encurtadas para caber na nuvem de pontos.
escala_setas <- 0.9 * max(abs(TAB_loci[, 1:2])) / max(abs(TAB_var))

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_loci[TAB_loci$tipo == "Neutro", ], aes(x = RDA1, y = RDA2), colour = "grey85", size = 1) +
  geom_point(data = TAB_loci[TAB_loci$tipo == "Candidato", ], aes(x = RDA1, y = RDA2), colour = "darkorange", size = 1.8) +
  geom_segment(data = TAB_var * escala_setas, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var * escala_setas * 1.12, aes(x = RDA1, y = RDA2, label = rownames(TAB_var)), size = 4) +
  labs(x = "RDA 1", y = "RDA 2", title = "RDA: SNPs e variáveis climáticas", caption = "Cinza: SNPs neutros. Laranja: SNPs candidatos. Setas: variáveis climáticas.") +
  theme_classic()

# -----------------------------------------------------------------------
# LFMM
# -----------------------------------------------------------------------

pred.pca <- rda(Env, scale = TRUE)

# Proporção da variação do clima em cada eixo.
round(summary(pred.pca)$cont$importance, 3)

# Quanto cada variável pesa em cada eixo.
round(scores(pred.pca, choices = 1:3, display = "species", scaling = 0), 2)

# Posição das populações nos três primeiros eixos do clima.
pred.PCs <- scores(pred.pca, choices = 1:3, display = "sites", scaling = 0)

head(round(pred.PCs, 2))

r2_clima_estrutura <- rep(NA, 3)

names(r2_clima_estrutura) <- colnames(pred.PCs)

for (eixo in colnames(pred.PCs)) {
  r2_clima_estrutura[eixo] <- summary(lm(pred.PCs[, eixo] ~ Variables$PC1 + Variables$PC2 + Variables$PC3))$r.squared
}

round(r2_clima_estrutura, 2)

# Ajustar o modelo: frequências dos SNPs contra o primeiro eixo do clima, com K = 6 fatores latentes.
mod_exemplo <- lfmm2(input = AllFreq, env = pred.PCs[, 1], K = bestK)

# Testar cada SNP. genomic.control = TRUE corrige os valores de p pelo fator de inflação genômica.
teste_exemplo <- lfmm2.test(object = mod_exemplo, input = AllFreq, env = pred.PCs[, 1], full = FALSE, genomic.control = TRUE)

# Fator de inflação genômica e os primeiros valores de p.
round(teste_exemplo$gif, 2)

head(as.vector(teste_exemplo$pvalues))

hist(teste_exemplo$pvalues, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "LFMM, eixo 1 do clima: valores de p")

Ks <- c(bestK - 1, bestK, bestK + 1)

# Tabela para guardar o fator de inflação de cada combinação de K e eixo do clima.
gif_lfmm <- matrix(NA, nrow = length(Ks), ncol = 3, dimnames = list(paste0("K", Ks), colnames(pred.PCs)))

# Lista para guardar os valores de p de cada combinação.
p_lfmm <- list()

for (k in Ks) {
  for (eixo in colnames(pred.PCs)) {
    modelo <- lfmm2(input = AllFreq, env = pred.PCs[, eixo], K = k)
    teste <- lfmm2.test(object = modelo, input = AllFreq, env = pred.PCs[, eixo], full = FALSE, genomic.control = TRUE)
    gif_lfmm[paste0("K", k), eixo] <- teste$gif
    p_lfmm[[paste0("K", k, "_", eixo)]] <- as.vector(teste$pvalues)
  }
}

round(gif_lfmm, 2)

# Para cada eixo do clima (cada coluna da tabela), o K cujo fator de inflação fica mais perto de 1.
K_por_eixo <- Ks[apply(abs(gif_lfmm - 1), 2, which.min)]

names(K_por_eixo) <- colnames(pred.PCs)

K_por_eixo

# -----------------------------------------------------------------------
# SNPs candidatos pelo LFMM
# -----------------------------------------------------------------------

# Mesmo limite da RDA: 0,01 dividido pelo número de SNPs.
thres_lfmm <- 0.01 / ncol(AllFreq)

# Valores de p de cada eixo do clima, com o K escolhido para ele: uma coluna por eixo.
p_escolhido <- matrix(NA, nrow = ncol(AllFreq), ncol = 3, dimnames = list(colnames(AllFreq), colnames(pred.PCs)))

for (eixo in colnames(pred.PCs)) {
  p_escolhido[, eixo] <- p_lfmm[[paste0("K", K_por_eixo[eixo], "_", eixo)]]
}

head(signif(p_escolhido, 2))

# Candidatos em cada eixo: os SNPs com valor de p abaixo do limite.
cand_lfmm_eixos <- list()

for (eixo in colnames(pred.PCs)) {
  cand_lfmm_eixos[[eixo]] <- rownames(p_escolhido)[p_escolhido[, eixo] < thres_lfmm]
}

# Quantos em cada eixo.
sapply(cand_lfmm_eixos, length)

# Um SNP é candidato do LFMM se foi apontado em pelo menos um dos três eixos.
cand_lfmm <- unique(unlist(cand_lfmm_eixos))

length(cand_lfmm)

# Gráfico de Manhattan do LFMM: para cada SNP, o menor valor de p entre os três eixos.
p_minimo <- apply(p_escolhido, 1, min)

plot(-log10(p_minimo), pch = 19, cex = 0.4, col = ifelse(colnames(AllFreq) %in% cand_lfmm, "steelblue3", "grey70"), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p)", main = "LFMM: SNPs candidatos")

abline(h = -log10(thres_lfmm), col = "red", lty = 2)

# -----------------------------------------------------------------------
# Os candidatos dos dois métodos
# -----------------------------------------------------------------------

# SNPs apontados pelos dois métodos.
cand_snp_lfmm_rda <- intersect(outliers_RDA, cand_lfmm)

# Quantos SNPs cada método apontou, quantos os dois apontaram e quantos pelo menos um apontou.
data.frame(conjunto = c("Só RDA", "Só LFMM", "RDA e LFMM", "RDA ou LFMM"), SNPs = c(length(setdiff(outliers_RDA, cand_lfmm)), length(setdiff(cand_lfmm, outliers_RDA)), length(cand_snp_lfmm_rda), length(union(outliers_RDA, cand_lfmm))))

cand_snp_lfmm_rda

# Classificar cada SNP: apontado só pela RDA, só pelo LFMM, pelos dois ou por nenhum.
categoria <- rep("Nenhum", ncol(AllFreq))

names(categoria) <- colnames(AllFreq)

categoria[outliers_RDA] <- "Só RDA"

categoria[cand_lfmm] <- "Só LFMM"

categoria[cand_snp_lfmm_rda] <- "RDA e LFMM"

table(categoria)

cores_categoria <- c("Nenhum" = "grey82", "Só RDA" = "darkorange", "Só LFMM" = "steelblue3", "RDA e LFMM" = "red3")

# O gráfico de Manhattan da RDA de novo, agora com a cor mostrando quem apontou cada SNP.
# O limite do eixo vertical fica um pouco acima do maior valor, para a legenda não cobrir nenhum ponto.
logp_rda <- -log10(rdadapt_env$resultado$p.values)

plot(logp_rda, pch = 19, cex = ifelse(categoria == "Nenhum", 0.4, 0.8), col = cores_categoria[categoria], ylim = c(0, max(logp_rda) * 1.2), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p) na RDA", main = "SNPs candidatos por método")

abline(h = -log10(thres_env), col = "red", lty = 2)

legend("top", legend = names(cores_categoria)[-1], col = cores_categoria[-1], pch = 19, bty = "n", cex = 0.85, horiz = TRUE)

# O mesmo no espaço da RDA.
TAB_loci$categoria <- categoria[rownames(TAB_loci)]

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Nenhum", ], aes(x = RDA1, y = RDA2), colour = "grey85", size = 1) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Só LFMM", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.6) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Só RDA", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.8) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "RDA e LFMM", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.8) +
  scale_colour_manual(values = cores_categoria, name = "Apontado por") +
  geom_segment(data = TAB_var * escala_setas, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var * escala_setas * 1.12, aes(x = RDA1, y = RDA2, label = rownames(TAB_var)), size = 4) +
  labs(x = "RDA 1", y = "RDA 2", title = "SNPs candidatos no espaço da RDA") +
  theme_classic()

# -----------------------------------------------------------------------
# Como é um SNP candidato no mapa
# -----------------------------------------------------------------------

# Valor de p da RDA de cada SNP, com o nome do SNP.
p_rda <- rdadapt_env$resultado$p.values

names(p_rda) <- colnames(AllFreq)

# Os quatro SNPs da interseção com o menor valor de p.
exemplos <- head(names(sort(p_rda[cand_snp_lfmm_rda])), 4)

exemplos

# Frequência desses SNPs nas primeiras populações.
round(AllFreq[1:6, exemplos], 2)

# Tabela comprida, com uma linha por população e por SNP, que é o formato que o ggplot pede.
freq_exemplos <- data.frame()

for (snp in exemplos) {
  freq_exemplos <- rbind(freq_exemplos, data.frame(Coordinates[, c("long_wgs", "lat_wgs")], SNP = snp, frequencia = AllFreq[, snp]))
}

head(freq_exemplos)

# Contornos dos países em graus, para este mapa.
paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = freq_exemplos, aes(x = long_wgs, y = lat_wgs, fill = frequencia), shape = 21, size = 3, colour = "grey20") +
  scale_fill_viridis_c(name = "Frequência\ndo alelo", limits = c(0, 1)) +
  facet_wrap(~SNP) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Frequência de quatro SNPs candidatos em cada população") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

# -----------------------------------------------------------------------
# O que foi gravado e o que vem depois
# -----------------------------------------------------------------------

# Tudo o que o próximo roteiro precisa, num arquivo só: frequências, coordenadas, clima, escalas e as listas de candidatos.
saveRDS(list(AllFreq = AllFreq, Coordinates = Coordinates, Env = Env, center_env = center_env, scale_env = scale_env, selected_bio_var = selected_bio_var, outliers_RDA = outliers_RDA, cand_lfmm = cand_lfmm, cand_snp_lfmm_rda = cand_snp_lfmm_rda), file.path(out_dir, "resultados_GEA.rds"))

cat("Salvo em: ", file.path(out_dir, "resultados_GEA.rds"), "\n", sep = "")

# A lista dos candidatos também em tabela, para abrir fora do R.
write.csv(data.frame(SNP = union(outliers_RDA, cand_lfmm), RDA = union(outliers_RDA, cand_lfmm) %in% outliers_RDA, LFMM = union(outliers_RDA, cand_lfmm) %in% cand_lfmm), file.path(out_dir, "SNPs_candidatos.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "SNPs_candidatos.csv"), "\n", sep = "")
