# 4. Desajuste genômico sob o clima futuro
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages(c("extendedForest", "gradientForest"), repos = "http://R-Forge.R-project.org")
library(vegan)            # RDA
library(terra)            # rasters
library(sf)               # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)          # figuras
library(LEA)              # genetic gap
library(gradientForest)   # Gradient Forest

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pastas de resultados dos roteiros 2 e 3 (de onde lemos) e deste roteiro (onde gravamos).
dir_roteiro2 <- file.path("outputs", "02_associacao_genoma_ambiente")

dir_roteiro3 <- file.path("outputs", "03_genotipos_adaptados_ao_clima")

out_dir <- file.path("outputs", "04_desajuste_genomico")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem dos roteiros 2 e 3
# -----------------------------------------------------------------------

resultados_GEA <- readRDS(file.path(dir_roteiro2, "resultados_GEA.rds"))

AllFreq <- resultados_GEA$AllFreq

Coordinates <- resultados_GEA$Coordinates

selected_bio_var <- resultados_GEA$selected_bio_var

Env <- resultados_GEA$Env

center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

resultados_genotipos <- readRDS(file.path(dir_roteiro3, "resultados_genotipos.rds"))

RDA_outliers <- resultados_genotipos$RDA_outliers

snp_cand <- resultados_genotipos$snp_cand

AllFreq_cand <- resultados_genotipos$AllFreq_cand

classified_ind <- resultados_genotipos$classified_ind

# Conferir o que foi lido: populações e SNPs, variáveis do clima, número de candidatos.
dim(AllFreq)

selected_bio_var

length(snp_cand)

head(classified_ind[, c("loc_id", "long_wgs", "lat_wgs", "kmeans_2", "kmeans_3")])

# -----------------------------------------------------------------------
# O clima do futuro
# -----------------------------------------------------------------------

# Clima de hoje, só com as quatro variáveis do modelo.
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))[[selected_bio_var]]

clima

# Clima do futuro: uma lista com um raster por cenário.
cenarios <- c("ssp370", "ssp585")

nomes_cenarios <- c(ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5")

clima_futuro <- list()

for (cenario in cenarios) {
  clima_futuro[[cenario]] <- rast(file.path("dados", "clima", paste0("bioclim_2071_2100_", cenario, ".tif")))[[selected_bio_var]]
}

clima_futuro[["ssp585"]]

# Os rasters do futuro têm de ter a mesma grade do presente: mesma projeção, mesma extensão, mesmas células.
compareGeom(clima, clima_futuro[["ssp370"]])

compareGeom(clima, clima_futuro[["ssp585"]])

# Quanto cada variável muda, em média, nos lugares das 35 populações.
pontos <- vect(Coordinates, geom = c("long", "lat"), crs = crs(clima))

clima_pop <- extract(clima, pontos, ID = FALSE)

mudanca_media <- rbind(presente = colMeans(clima_pop), ssp370 = colMeans(extract(clima_futuro[["ssp370"]], pontos, ID = FALSE)), ssp585 = colMeans(extract(clima_futuro[["ssp585"]], pontos, ID = FALSE)))

round(mudanca_media, 1)

# As divisas dos países, as cores dos dois genótipos adaptados ao clima do roteiro 3 e uma função que põe as duas coisas em cima de qualquer mapa. Ela vai ser usada em todos os mapas do roteiro.
paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

cores_grupos <- c("#377eb8", "#4daf4a")

contexto <- function() {
  plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)
  points(pontos, pch = 21, bg = cores_grupos[classified_ind$kmeans_2], cex = 1.2, lwd = 0.6)
}

# Mapa da mudança de cada variável no cenário mais extremo: futuro menos presente. O mapa fica limitado à região das populações, com 500 km de margem.
regiao <- ext(pontos) + 500000

mudanca <- crop(clima_futuro[["ssp585"]] - clima, regiao)

titulos <- c(bio_4 = "bio_4: sazonalidade da temperatura", bio_5 = "bio_5: máxima do mês mais quente (°C)", bio_15 = "bio_15: sazonalidade da precipitação", bio_18 = "bio_18: chuva do trimestre mais quente (mm)")

par(mfrow = c(2, 2))

for (v in selected_bio_var) {

  # A escala de cores é centrada no zero: vermelho para aumento, azul para diminuição. O limite da escala é o valor abaixo do qual estão 99% das mudanças (sem o sinal); as poucas células além dele, quase todas nos Andes, ficam com a cor do limite. Sem isso, elas esticariam a escala e apagariam o resto do mapa.
  limite <- quantile(abs(values(mudanca[[v]])), 0.99, na.rm = TRUE)

  plot(clamp(mudanca[[v]], lower = -limite, upper = limite), col = hcl.colors(100, "RdBu", rev = TRUE), range = c(-limite, limite) * 1.001, main = paste0("Mudança de hoje para 2071-2100 (SSP5-8.5)\n", titulos[v]), cex.main = 0.9, axes = FALSE, mar = c(1, 1, 3.6, 4))

  contexto()
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# A ideia do desajuste genômico, em um desenho
# -----------------------------------------------------------------------

# O clima da primeira população, hoje e no futuro (SSP5-8.5), nas unidades originais.
exemplo <- 1

clima_hoje <- unlist(clima_pop[exemplo, ])

clima_depois <- unlist(extract(clima_futuro[["ssp585"]], pontos[exemplo, ], ID = FALSE))

round(rbind(hoje = clima_hoje, futuro = clima_depois), 1)

# Padronizar os dois com a média e o desvio padrão das populações, os mesmos do roteiro 2.
clima_hoje_pad <- (clima_hoje - center_env[selected_bio_var]) / scale_env[selected_bio_var]

clima_depois_pad <- (clima_depois - center_env[selected_bio_var]) / scale_env[selected_bio_var]

round(rbind(hoje = clima_hoje_pad, futuro = clima_depois_pad), 2)

# O peso de cada variável nos dois primeiros eixos da RDA dos candidatos.
pesos <- RDA_outliers$CCA$biplot[selected_bio_var, 1:2]

round(pesos, 2)

# Posição prevista nos dois eixos, hoje e no futuro: a soma das variáveis padronizadas, cada uma vezes o seu peso.
posicao_hoje <- colSums(clima_hoje_pad * pesos)

posicao_depois <- colSums(clima_depois_pad * pesos)

round(rbind(hoje = posicao_hoje, futuro = posicao_depois), 2)

# O desajuste é a distância entre as duas posições. Na versão de Capblancq & Forester, cada eixo entra com um peso: a parte da variação explicada pelo clima que cabe a ele.
weights <- (RDA_outliers$CCA$eig / sum(RDA_outliers$CCA$eig))[1:2]

round(weights, 3)

sqrt(sum(((posicao_depois - posicao_hoje) * weights)^2))

# A posição de hoje de todas as populações, pela mesma conta, e a tabela com a seta do exemplo.
posicao <- function(valores) {
  padronizado <- sweep(sweep(as.matrix(valores[, selected_bio_var]), 2, center_env[selected_bio_var], "-"), 2, scale_env[selected_bio_var], "/")
  padronizado %*% pesos
}

TAB_hoje <- as.data.frame(posicao(clima_pop))

seta_exemplo <- data.frame(RDA1_hoje = posicao_hoje[1], RDA2_hoje = posicao_hoje[2], RDA1_futuro = posicao_depois[1], RDA2_futuro = posicao_depois[2])

# O título de cada eixo leva a parte da variação associada ao clima que cabe a ele, a mesma que entra como peso na conta.
titulo_eixos <- paste0("RDA ", 1:2, " (", round(100 * weights), "%)")

# As variáveis do clima, como setas a partir da origem. O fator 2 só estica as setas para ficarem visíveis.
TAB_var <- as.data.frame(pesos * 2)

TAB_var$variavel <- rownames(TAB_var)

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = TAB_var, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), colour = "grey60", linewidth = 0.3, arrow = arrow(length = unit(0.15, "cm"))) +
  geom_text(data = TAB_var, aes(x = 1.15 * RDA1, y = 1.15 * RDA2, label = variavel), colour = "grey45", size = 3.2) +
  geom_point(data = TAB_hoje, aes(x = RDA1, y = RDA2), shape = 21, fill = "grey80", colour = "grey40", size = 2.3) +
  geom_segment(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje, xend = RDA1_futuro, yend = RDA2_futuro), linewidth = 1, arrow = arrow(length = unit(0.25, "cm"))) +
  geom_point(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje), shape = 21, fill = "black", size = 3) +
  annotate("text", x = seta_exemplo$RDA1_hoje, y = seta_exemplo$RDA2_hoje + 0.12, label = "hoje", size = 3.6) +
  annotate("text", x = seta_exemplo$RDA1_futuro, y = seta_exemplo$RDA2_futuro - 0.12, label = "2071-2100", size = 3.6) +
  annotate("text", x = (seta_exemplo$RDA1_hoje + seta_exemplo$RDA1_futuro) / 2, y = (seta_exemplo$RDA2_hoje + seta_exemplo$RDA2_futuro) / 2 + 0.16, label = "desajuste", fontface = "italic", size = 3.6) +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "O desajuste de uma população, no espaço da RDA", subtitle = "Pontos cinza: as 35 populações, com o clima de hoje.\nPonto preto e seta: a população do exemplo, de hoje a 2071-2100.") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), plot.subtitle = element_text(size = 9, colour = "grey30"))

periodos <- c("2011_2040", "2041_2070", "2071_2100")

trajetoria <- data.frame(cenario = nomes_cenarios[cenarios], periodo = "hoje", RDA1 = posicao_hoje[1], RDA2 = posicao_hoje[2])

for (cenario in cenarios) {
  for (periodo in periodos) {
    clima_periodo <- rast(file.path("dados", "clima", paste0("bioclim_", periodo, "_", cenario, ".tif")))[[selected_bio_var]]
    onde <- posicao(extract(clima_periodo, pontos[exemplo, ], ID = FALSE))
    trajetoria <- rbind(trajetoria, data.frame(cenario = nomes_cenarios[cenario], periodo = gsub("_", "-", periodo), RDA1 = onde[1, 1], RDA2 = onde[1, 2]))
  }
}

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_point(data = TAB_hoje, aes(x = RDA1, y = RDA2), shape = 21, fill = "grey80", colour = "grey40", size = 2.3) +
  geom_path(data = trajetoria, aes(x = RDA1, y = RDA2, colour = cenario), linewidth = 0.9, arrow = arrow(length = unit(0.22, "cm"))) +
  geom_point(data = trajetoria[trajetoria$periodo != "hoje", ], aes(x = RDA1, y = RDA2, colour = cenario), size = 2.2) +
  geom_text(data = trajetoria[trajetoria$periodo != "hoje", ], aes(x = RDA1, y = RDA2, label = periodo, colour = cenario, vjust = ifelse(cenario == "SSP3-7.0", -1.1, 2)), size = 2.7, show.legend = FALSE) +
  geom_point(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje), shape = 21, fill = "black", size = 3) +
  annotate("text", x = seta_exemplo$RDA1_hoje, y = seta_exemplo$RDA2_hoje + 0.12, label = "hoje", size = 3.6) +
  scale_colour_manual(values = c("SSP3-7.0" = "#e08214", "SSP5-8.5" = "#b2182b"), name = "Cenário") +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "A mesma população, período a período, nos dois cenários", subtitle = "Pontos cinza: as 35 populações, com o clima de hoje.") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), plot.subtitle = element_text(size = 9, colour = "grey30"), legend.position = "bottom")

# A mesma conta para as 35 populações, nos dois cenários. Uma tabela com a posição de hoje e a do futuro de cada uma.
setas <- data.frame()

for (cenario in cenarios) {
  hoje <- posicao(clima_pop)
  depois <- posicao(extract(clima_futuro[[cenario]], pontos, ID = FALSE))
  setas <- rbind(setas, data.frame(loc_id = Coordinates$loc_id, grupo = factor(classified_ind$kmeans_2), cenario = nomes_cenarios[cenario], RDA1_hoje = hoje[, 1], RDA2_hoje = hoje[, 2], RDA1_futuro = depois[, 1], RDA2_futuro = depois[, 2]))
}

head(setas)

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = setas, aes(x = RDA1_hoje, y = RDA2_hoje, xend = RDA1_futuro, yend = RDA2_futuro, colour = grupo), linewidth = 0.45, arrow = arrow(length = unit(0.16, "cm"))) +
  geom_point(data = setas, aes(x = RDA1_hoje, y = RDA2_hoje, fill = grupo), shape = 21, size = 2.5) +
  scale_colour_manual(values = c("1" = cores_grupos[1], "2" = cores_grupos[2]), guide = "none") +
  scale_fill_manual(values = c("1" = cores_grupos[1], "2" = cores_grupos[2]), name = "Grupo (k-means,\nroteiro 3)") +
  facet_wrap(~cenario) +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "De onde cada população sai e para onde o clima futuro a leva") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

# -----------------------------------------------------------------------
# Desajuste com a RDA
# -----------------------------------------------------------------------

# A mesma função do roteiro 3: a posição prevista de cada célula nos K primeiros eixos da RDA.
adaptive_index <- function(RDA, K, env_pres, scale_env, center_env) {

  pesos <- RDA$CCA$biplot

  variaveis <- rownames(pesos)

  Proj_pres <- list()

  for (i in 1:K) {

    indice <- env_pres[[variaveis[1]]] * 0

    for (v in variaveis) {
      indice <- indice + (env_pres[[v]] - center_env[v]) / scale_env[v] * pesos[v, i]
    }

    names(indice) <- paste0("RDA", i)

    Proj_pres[[i]] <- indice
  }

  rast(Proj_pres)
}

genomic_offset <- function(RDA, K, env_pres, env_fut, scale_env, center_env) {

  # Posição prevista de cada célula, hoje e no futuro.
  Proj_pres <- adaptive_index(RDA, K, env_pres, scale_env, center_env)

  Proj_fut <- adaptive_index(RDA, K, env_fut, scale_env, center_env)

  # Peso de cada eixo: a parte da variação explicada pelo clima que cabe a ele.
  weights <- (RDA$CCA$eig / sum(RDA$CCA$eig))[1:K]

  # Distância entre as duas posições: a soma, eixo por eixo, da diferença ao quadrado (já com o peso), e a raiz no final.
  soma <- Proj_pres[[1]] * 0

  for (i in 1:K) {
    soma <- soma + ((Proj_fut[[i]] - Proj_pres[[i]]) * weights[i])^2
  }

  Proj_offset_global <- sqrt(soma)

  names(Proj_offset_global) <- "Global_offset"

  list(Proj_pres = Proj_pres, Proj_fut = Proj_fut, Proj_offset_global = Proj_offset_global, weights = weights)
}

# Um exemplo com um cenário, usando os dois primeiros eixos, como no roteiro 3.
res_RDA_proj_ssp585 <- genomic_offset(RDA = RDA_outliers, K = 2, env_pres = clima, env_fut = clima_futuro[["ssp585"]], scale_env = scale_env, center_env = center_env)

res_RDA_proj_ssp585$Proj_offset_global

# Conferir: o valor do mapa no lugar da primeira população tem de ser o da conta feita à mão.
extract(res_RDA_proj_ssp585$Proj_offset_global, pontos[exemplo, ], ID = FALSE)

par(mfrow = c(1, 3))

plot(res_RDA_proj_ssp585$Proj_pres[["RDA1"]], col = viridisLite::magma(100), range = c(-12, 12), main = "Índice adaptativo hoje (RDA 1)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

plot(res_RDA_proj_ssp585$Proj_fut[["RDA1"]], col = viridisLite::magma(100), range = c(-12, 12), main = "Índice adaptativo em 2071-2100 (RDA 1)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

plot(res_RDA_proj_ssp585$Proj_offset_global, col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (RDA, SSP5-8.5)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

par(mfrow = c(1, 1))

# Os dois cenários. O resultado de cada um vai para uma lista, que os outros métodos vão completar.
desajuste <- list()

for (cenario in cenarios) {
  desajuste[[cenario]] <- genomic_offset(RDA = RDA_outliers, K = 2, env_pres = clima, env_fut = clima_futuro[[cenario]], scale_env = scale_env, center_env = center_env)$Proj_offset_global
  names(desajuste[[cenario]]) <- "RDA"
}

# -----------------------------------------------------------------------
# Desajuste com o Gradient Forest
# -----------------------------------------------------------------------

# O clima de cada população nas unidades originais (o Gradient Forest não precisa de variáveis padronizadas).
Env_original <- as.data.frame(Env)

for (v in selected_bio_var) {
  Env_original[, v] <- Env[, v] * scale_env[v] + center_env[v]
}

# Uma linha por população: clima e frequências dos candidatos.
dados_gf <- data.frame(Env_original[, selected_bio_var], AllFreq_cand)

# Profundidade máxima das árvores, pela regra sugerida pelos autores do pacote para amostras pequenas.
maxLevel <- floor(log2(0.368 * nrow(dados_gf) / 2))

# As florestas têm sorteio. A semente fixa o resultado.
set.seed(123)

gf <- gradientForest(data = dados_gf, predictor.vars = selected_bio_var, response.vars = snp_cand, ntree = 500, maxLevel = maxLevel, trace = FALSE, corr.threshold = 0.5)

# Importância de cada variável.
round(importance(gf), 3)

# Tabela com o clima de hoje de cada célula. A coluna cell é o número da célula no raster.
valores_pres <- as.data.frame(clima, cells = TRUE, na.rm = TRUE)

head(valores_pres)

# Um exemplo com um cenário: o clima do futuro das mesmas células.
valores_fut <- as.data.frame(clima_futuro[["ssp585"]], cells = TRUE, na.rm = TRUE)

all(valores_pres$cell == valores_fut$cell)

# Passar os dois pelas curvas do Gradient Forest.
transformado_pres <- predict(gf, valores_pres[, selected_bio_var])

transformado_fut <- predict(gf, valores_fut[, selected_bio_var])

head(round(transformado_pres, 3))

head(round(transformado_fut, 3))

# O desajuste de cada célula: distância entre a linha do presente e a linha do futuro.
offset_gf <- sqrt(rowSums((transformado_fut - transformado_pres)^2))

summary(offset_gf)

# Os dois cenários, cada um de volta num raster: começa vazio e recebe os valores nas células certas.
for (cenario in cenarios) {

  valores_fut <- as.data.frame(clima_futuro[[cenario]], cells = TRUE, na.rm = TRUE)

  transformado_fut <- predict(gf, valores_fut[, selected_bio_var])

  camada <- rast(clima[[1]], vals = NA)

  camada[valores_pres$cell] <- sqrt(rowSums((transformado_fut - transformado_pres)^2))

  names(camada) <- "GF"

  desajuste[[cenario]] <- c(desajuste[[cenario]], camada)
}

desajuste[["ssp585"]]

plot(desajuste[["ssp585"]][["GF"]], col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (Gradient Forest, SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

# -----------------------------------------------------------------------
# Climas que nenhuma população amostrada conhece
# -----------------------------------------------------------------------

# Para cada variável: a fração das células em que o valor do futuro (SSP5-8.5) fica fora do intervalo das populações de hoje.
valores_fut <- as.data.frame(clima_futuro[["ssp585"]], cells = TRUE, na.rm = TRUE)

fora <- c()

for (v in selected_bio_var) {
  fora[v] <- mean(valores_fut[, v] < min(Env_original[, v]) | valores_fut[, v] > max(Env_original[, v]))
}

round(100 * fora)

# -----------------------------------------------------------------------
# Desajuste com o genetic gap
# -----------------------------------------------------------------------

# A função pede o clima padronizado das populações (o Env do roteiro 2) e, para o mapa, o clima de hoje e o do futuro de cada célula, padronizados do mesmo jeito.
padronizar <- function(valores) {
  sweep(sweep(as.matrix(valores[, selected_bio_var]), 2, center_env[selected_bio_var], "-"), 2, scale_env[selected_bio_var], "/")
}

X_pres <- padronizar(valores_pres)

X_fut <- padronizar(valores_fut)

head(round(X_pres, 2))

# Em que colunas da tabela de frequências estão os candidatos.
colunas_cand <- which(colnames(AllFreq) %in% snp_cand)

length(colunas_cand)

# Um exemplo com um cenário. K = 6 é o número de fatores latentes, o mesmo do LFMM do roteiro 2.
gap_ssp585 <- genetic.gap(input = AllFreq, env = Env[, selected_bio_var], new.env = X_pres, pred.env = X_fut, K = 6, candidate.loci = colunas_cand)

names(gap_ssp585)

summary(gap_ssp585$offset)

# Os dois cenários, cada um de volta num raster.
for (cenario in cenarios) {

  X_fut <- padronizar(as.data.frame(clima_futuro[[cenario]], cells = TRUE, na.rm = TRUE))

  gap <- genetic.gap(input = AllFreq, env = Env[, selected_bio_var], new.env = X_pres, pred.env = X_fut, K = 6, candidate.loci = colunas_cand)

  camada <- rast(clima[[1]], vals = NA)

  camada[valores_pres$cell] <- gap$offset

  names(camada) <- "LEA"

  desajuste[[cenario]] <- c(desajuste[[cenario]], camada)
}

desajuste[["ssp585"]]

plot(desajuste[["ssp585"]][["LEA"]], col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (genetic gap, SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

# Importância relativa de cada eixo dessa decomposição, e o peso de cada variável no primeiro eixo.
round(gap_ssp585$eigenvalues / sum(gap_ssp585$eigenvalues), 3)

round(setNames(gap_ssp585$vectors[, 1], selected_bio_var), 2)

# -----------------------------------------------------------------------
# Os três métodos lado a lado
# -----------------------------------------------------------------------

# A área de ocorrência desenhada e gravada no roteiro 3: o contorno dos registros conhecidos, com 100 km de margem, na Amazônia e na Mata Atlântica.
area_ocorrencia <- vect(file.path(dir_roteiro3, "area_ocorrencia.gpkg"))

area_ocorrencia

for (cenario in cenarios) {
  desajuste[[cenario]] <- mask(crop(desajuste[[cenario]], area_ocorrencia), area_ocorrencia)
}

nomes_metodos <- c(RDA = "RDA", GF = "Gradient Forest", LEA = "Genetic gap (LEA)")

# Uma linha por cenário, uma coluna por método. Dentro de cada método, a escala de cores é a mesma nos dois cenários.
par(mfrow = c(2, 3))

for (cenario in cenarios) {
  for (metodo in names(nomes_metodos)) {
    plot(desajuste[[cenario]][[metodo]], col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(minmax(desajuste[["ssp585"]][[metodo]]))), main = paste0(nomes_metodos[metodo], ", ", nomes_cenarios[cenario]), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
    contexto()
  }
}

par(mfrow = c(1, 1))

# Correlação de postos (Spearman) entre os métodos, célula a célula, em cada cenário.
for (cenario in cenarios) {
  cat(nomes_cenarios[cenario], "\n")
  print(round(cor(as.data.frame(desajuste[[cenario]], na.rm = TRUE), method = "spearman"), 2))
}

# Correlação entre os dois cenários, para cada método.
for (metodo in names(nomes_metodos)) {
  cat(nomes_metodos[metodo], ": ", round(cor(values(desajuste[["ssp370"]][[metodo]]), values(desajuste[["ssp585"]][[metodo]]), use = "complete.obs", method = "spearman"), 2), "\n", sep = "")
}

# -----------------------------------------------------------------------
# Onde os três concordam
# -----------------------------------------------------------------------

# Função que troca os valores de um raster pela posição de cada célula, de 0 a 1.
em_postos <- function(camada) {
  v <- values(camada)[, 1]
  v[!is.na(v)] <- rank(v[!is.na(v)]) / sum(!is.na(v))
  values(camada) <- v
  camada
}

# Para cada cenário: a média das três posições (onde o desajuste é alto segundo os três) e o desvio padrão entre elas (onde os três discordam).
consenso <- list()

discordancia <- list()

for (cenario in cenarios) {

  postos <- c(em_postos(desajuste[[cenario]][["RDA"]]), em_postos(desajuste[[cenario]][["GF"]]), em_postos(desajuste[[cenario]][["LEA"]]))

  consenso[[cenario]] <- mean(postos)

  discordancia[[cenario]] <- stdev(postos)
}

par(mfrow = c(2, 2))

for (cenario in cenarios) {
  plot(consenso[[cenario]], col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, 1), main = paste0("Média dos três métodos (", nomes_cenarios[cenario], ")"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
  contexto()
}

for (cenario in cenarios) {
  plot(discordancia[[cenario]], col = hcl.colors(100, "viridis"), range = c(0, max(minmax(discordancia[["ssp370"]]), minmax(discordancia[["ssp585"]]))), main = paste0("Desvio padrão entre os métodos (", nomes_cenarios[cenario], ")"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
  contexto()
}

par(mfrow = c(1, 1))

# Quanto os métodos discordam, em resumo: o desvio padrão mediano e o máximo, em cada cenário.
for (cenario in cenarios) {
  cat(nomes_cenarios[cenario], ": mediana ", round(global(discordancia[[cenario]], median, na.rm = TRUE)[1, 1], 3), ", máximo ", round(global(discordancia[[cenario]], "max", na.rm = TRUE)[1, 1], 3), "\n", sep = "")
}

# -----------------------------------------------------------------------
# O desajuste das populações amostradas
# -----------------------------------------------------------------------

# Uma tabela com uma linha por população, cenário e método.
TAB_pop <- data.frame()

for (cenario in cenarios) {
  valores <- extract(desajuste[[cenario]], pontos, ID = FALSE)
  for (metodo in names(nomes_metodos)) {
    TAB_pop <- rbind(TAB_pop, data.frame(loc_id = Coordinates$loc_id, grupo = factor(classified_ind$kmeans_2), cenario = nomes_cenarios[cenario], metodo = nomes_metodos[metodo], desajuste = valores[, metodo]))
  }
}

TAB_pop$metodo <- factor(TAB_pop$metodo, levels = nomes_metodos)

head(TAB_pop)

# Mediana por grupo, cenário e método.
aggregate(desajuste ~ grupo + cenario + metodo, data = TAB_pop, FUN = function(x) round(median(x), 3))

ggplot(TAB_pop, aes(x = grupo, y = desajuste, fill = grupo)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, shape = 21, size = 1.8) +
  scale_fill_manual(values = c("1" = "#377eb8", "2" = "#4daf4a"), guide = "none") +
  facet_grid(metodo ~ cenario, scales = "free_y") +
  labs(x = "Grupo (k-means, roteiro 3)", y = "Desajuste (na unidade de cada método)", title = "Desajuste no lugar de cada população, por genótipo adaptado ao clima") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), strip.background = element_rect(fill = "grey92", colour = "grey40"))

# -----------------------------------------------------------------------
# E por grupo genético neutro?
# -----------------------------------------------------------------------

# A matriz Q do sNMF, gravada pelo roteiro 1, e a localidade de cada indivíduo.
qmatrix <- read.csv(file.path("outputs", "01_estrutura_genetica", "qmatrix_Ken_calcarata.csv"), row.names = 1)

kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(qmatrix), kentropyx_RAD_coor$Sample_ID_full), ]

# As cores e os nomes dos grupos, pela mesma regra do roteiro 1: o grupo mais ao norte em cinza, e os outros de oeste para leste.
centro <- data.frame(cluster = colnames(qmatrix), long = NA, lat = NA)

for (i in 1:6) {
  centro$long[i] <- weighted.mean(kentropyx_RAD_coor$long_wgs, qmatrix[, i])
  centro$lat[i] <- weighted.mean(kentropyx_RAD_coor$lat_wgs, qmatrix[, i])
}

norte <- which.max(centro$lat)

oeste_para_leste <- order(centro$long)

oeste_para_leste <- oeste_para_leste[oeste_para_leste != norte]

my.colors <- rep(NA, 6)

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

nomes_grupos <- rep(NA, 6)

nomes_grupos[norte] <- "Norte do Amazonas"

nomes_grupos[oeste_para_leste] <- c("Madeira-Tapajós", "Tapajós-Xingu", "Tocantins-Araguaia", "Leste do Tocantins", "Mata Atlântica")

names(my.colors) <- nomes_grupos

# A ancestralidade média de cada população, na ordem das populações deste roteiro, e o grupo que domina em cada uma.
q_pop <- aggregate(qmatrix, by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

q_pop <- q_pop[match(Coordinates$loc_id, q_pop$loc_id), ]

grupo_neutro <- nomes_grupos[apply(q_pop[, colnames(qmatrix)], 1, which.max)]

# Os grupos neutros (linhas) contra os dois genótipos adaptados ao clima (colunas).
table(grupo_neutro, genotipo = classified_ind$kmeans_2)

# O desajuste da RDA em cada população, com o grupo neutro dela. Os grupos ficam na ordem de oeste para leste, com o do norte no fim.
TAB_neutro <- TAB_pop[TAB_pop$metodo == "RDA", ]

TAB_neutro$grupo_neutro <- factor(grupo_neutro[match(TAB_neutro$loc_id, Coordinates$loc_id)], levels = nomes_grupos[c(oeste_para_leste, norte)])

par(mar = c(1, 1, 3, 1))

plot(st_geometry(paises), border = "grey50", col = "grey96", xlim = range(Coordinates$long) + c(-3e5, 8e5), ylim = range(Coordinates$lat) + c(-3e5, 3e5), main = "Grupo genético neutro que domina em cada população", cex.main = 0.95)

points(pontos, pch = 21, bg = my.colors[grupo_neutro], cex = 1.4)

# xpd = NA deixa a legenda passar da borda do mapa, se for preciso, sem ser cortada.
legend("topright", legend = levels(TAB_neutro$grupo_neutro), pt.bg = my.colors[levels(TAB_neutro$grupo_neutro)], pch = 21, pt.cex = 1.3, cex = 0.8, bg = "white", box.col = "grey70", inset = 0.02, xpd = NA)

par(mar = c(5, 4, 4, 2) + 0.1)

ggplot(TAB_neutro, aes(x = grupo_neutro, y = desajuste, fill = grupo_neutro)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, shape = 21, size = 1.8) +
  scale_fill_manual(values = my.colors, guide = "none") +
  facet_wrap(~cenario) +
  labs(x = NULL, y = "Desajuste (RDA)", title = "Desajuste no lugar de cada população, por grupo genético neutro") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), strip.background = element_rect(fill = "grey92", colour = "grey40"), axis.text.x = element_text(angle = 30, hjust = 1))

# -----------------------------------------------------------------------
# Para onde ir? Desajuste local, para a frente e reverso
# -----------------------------------------------------------------------

# A posição de cada célula da área de ocorrência no espaço da RDA, hoje e em 2071-2100, com as coordenadas da célula.
posicoes <- c(res_RDA_proj_ssp585$Proj_pres, res_RDA_proj_ssp585$Proj_fut)

posicoes <- mask(crop(posicoes, area_ocorrencia), area_ocorrencia)

celulas <- as.data.frame(posicoes, xy = TRUE, cells = TRUE, na.rm = TRUE)

names(celulas) <- c("cell", "x", "y", "RDA1_hoje", "RDA2_hoje", "RDA1_futuro", "RDA2_futuro")

dim(celulas)

head(celulas)

# As duas posições de cada célula, já com o peso de cada eixo, para a distância sair pronta.
hoje <- cbind(celulas$RDA1_hoje * weights[1], celulas$RDA2_hoje * weights[2])

futuro <- cbind(celulas$RDA1_futuro * weights[1], celulas$RDA2_futuro * weights[2])

# As coordenadas das células em graus, e uma função para a distância em km entre um ponto e vários outros (fórmula de haversine).
lonlat <- crds(project(vect(celulas, geom = c("x", "y"), crs = crs(clima)), "EPSG:4326"))

distancia_km <- function(lon1, lat1, lon2, lat2) {
  rad <- pi / 180
  a <- sin((lat2 - lat1) * rad / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
  2 * 6371 * asin(sqrt(pmin(1, a)))
}

# -----------------------------------------------------------------------
# Um exemplo com uma população
# -----------------------------------------------------------------------

# A população de maior desajuste local (RDA, SSP5-8.5) e a célula da tabela em que ela está.
exemplo_frente <- which.max(extract(desajuste[["ssp585"]][["RDA"]], pontos, ID = FALSE)[, 1])

Coordinates[exemplo_frente, ]

i <- which.min((celulas$x - Coordinates$long[exemplo_frente])^2 + (celulas$y - Coordinates$lat[exemplo_frente])^2)

# Distância, no espaço da RDA, entre a composição de hoje dessa população e a composição esperada no futuro em cada célula da área.
d_futuro <- sqrt((futuro[, 1] - hoje[i, 1])^2 + (futuro[, 2] - hoje[i, 2])^2)

# O desajuste local é essa distância na própria célula. O desajuste para a frente é a menor distância de todas.
d_futuro[i]

min(d_futuro)

# Onde fica o melhor lugar, e a que distância em linha reta.
melhor <- which.min(d_futuro)

distancia_km(lonlat[i, 1], lonlat[i, 2], lonlat[melhor, 1], lonlat[melhor, 2])

# O mapa dessa distância: para a população do exemplo, quanto o futuro de cada lugar difere da composição que ela tem hoje.
camada <- rast(posicoes[[1]], vals = NA)

camada[celulas$cell] <- d_futuro

plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "O futuro de cada lugar, visto pela população do exemplo", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

arrows(celulas$x[i], celulas$y[i], celulas$x[melhor], celulas$y[melhor], length = 0.1, lwd = 2)

points(celulas$x[i], celulas$y[i], pch = 21, bg = cores_grupos[classified_ind$kmeans_2[exemplo_frente]], cex = 1.6)

# -----------------------------------------------------------------------
# Todas as células
# -----------------------------------------------------------------------

limite_km <- 100

# Para ver o efeito do limite, guardamos também os desajustes para a frente e reverso com três limites de distância.
limites_km <- c(100, 500, 1000)

n_celulas <- nrow(celulas)

desajuste_local <- rep(NA, n_celulas)

desajuste_frente <- rep(NA, n_celulas)

desajuste_frente_limite <- rep(NA, n_celulas)

desajuste_reverso <- rep(NA, n_celulas)

frente_por_limite <- matrix(NA, n_celulas, length(limites_km))

reverso_por_limite <- matrix(NA, n_celulas, length(limites_km))

onde_frente <- rep(NA, n_celulas)

km_frente <- rep(NA, n_celulas)

# O laço passa por todas as células. Leva cerca de um minuto.
for (i in 1:n_celulas) {

  # Da composição de hoje da célula i para o futuro de todas as células.
  d_futuro <- sqrt((futuro[, 1] - hoje[i, 1])^2 + (futuro[, 2] - hoje[i, 2])^2)

  # Do futuro da célula i para a composição de hoje de todas as células.
  d_hoje <- sqrt((hoje[, 1] - futuro[i, 1])^2 + (hoje[, 2] - futuro[i, 2])^2)

  km <- distancia_km(lonlat[i, 1], lonlat[i, 2], lonlat[, 1], lonlat[, 2])

  desajuste_local[i] <- d_futuro[i]

  desajuste_frente[i] <- min(d_futuro)

  desajuste_frente_limite[i] <- min(d_futuro[km <= limite_km])

  desajuste_reverso[i] <- min(d_hoje)

  for (l in 1:length(limites_km)) {
    frente_por_limite[i, l] <- min(d_futuro[km <= limites_km[l]])
    reverso_por_limite[i, l] <- min(d_hoje[km <= limites_km[l]])
  }

  onde_frente[i] <- which.min(d_futuro)

  km_frente[i] <- km[onde_frente[i]]
}

# Resumo das quatro medidas e da distância até o melhor lugar.
summary(data.frame(local = desajuste_local, frente = desajuste_frente, frente_ate_100_km = desajuste_frente_limite, reverso = desajuste_reverso, km_ate_o_melhor_lugar = km_frente))

# De volta para o mapa. O desajuste para a frente sem limite de distância fica perto de zero em quase toda a área, e um mapa dele seria quase todo de uma cor só; por isso vão para o mapa as outras três medidas.
medidas <- list("Local" = desajuste_local, "Para a frente, até 100 km" = desajuste_frente_limite, "Reverso" = desajuste_reverso)

par(mfrow = c(1, 3))

for (medida in names(medidas)) {

  camada <- rast(posicoes[[1]], vals = NA)

  camada[celulas$cell] <- medidas[[medida]]

  # A mesma escala de cores nos três mapas, a do desajuste local.
  plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(desajuste_local)), main = medida, cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

  contexto()
}

par(mfrow = c(1, 1))

par(mfrow = c(2, 3))

for (medida in c("Para a frente", "Reverso")) {
  for (l in 1:length(limites_km)) {
    camada <- rast(posicoes[[1]], vals = NA)
    if (medida == "Para a frente") camada[celulas$cell] <- frente_por_limite[, l]
    if (medida == "Reverso") camada[celulas$cell] <- reverso_por_limite[, l]
    # A mesma escala de cores do painel anterior, a do desajuste local.
    plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(desajuste_local)), main = paste0(medida, ", até ", format(limites_km[l], big.mark = "."), " km"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
    contexto()
  }
}

par(mfrow = c(1, 1))

# Mediana de cada medida em cada limite de distância.
medianas_por_limite <- rbind(frente = apply(frente_por_limite, 2, median), reverso = apply(reverso_por_limite, 2, median))

colnames(medianas_por_limite) <- paste0("ate_", limites_km, "_km")

round(medianas_por_limite, 2)

# -----------------------------------------------------------------------
# As quatro medidas nas populações amostradas
# -----------------------------------------------------------------------

# Para cada população: a célula em que ela está, as quatro medidas e a distância até o melhor lugar no futuro.
celula_pop <- rep(NA, nrow(Coordinates))

for (p in 1:nrow(Coordinates)) {
  celula_pop[p] <- which.min((celulas$x - Coordinates$long[p])^2 + (celulas$y - Coordinates$lat[p])^2)
}

TAB_frente <- data.frame(loc_id = Coordinates$loc_id, grupo = classified_ind$kmeans_2, local = desajuste_local[celula_pop], frente = desajuste_frente[celula_pop], frente_ate_100_km = desajuste_frente_limite[celula_pop], reverso = desajuste_reverso[celula_pop], km = km_frente[celula_pop])

head(TAB_frente)

# Mediana de cada medida por genótipo adaptado ao clima.
aggregate(cbind(local, frente, frente_ate_100_km, reverso, km) ~ grupo, data = TAB_frente, FUN = function(x) round(median(x), 2))

# -----------------------------------------------------------------------
# O que foi gravado e o que vem depois
# -----------------------------------------------------------------------

# Os mapas de desajuste, um arquivo por cenário, com uma camada por método.
for (cenario in cenarios) {
  arquivo <- file.path(out_dir, paste0("desajuste_genomico_", cenario, ".tif"))
  writeRaster(desajuste[[cenario]], arquivo, overwrite = TRUE)
  cat("Salvo em: ", arquivo, "\n", sep = "")
}

# O desajuste no lugar de cada população, em tabela, para abrir fora do R.
write.csv(TAB_pop, file.path(out_dir, "desajuste_populacoes.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "desajuste_populacoes.csv"), "\n", sep = "")

