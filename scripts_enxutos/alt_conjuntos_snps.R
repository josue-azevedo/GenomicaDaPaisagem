# Alternativa: o índice adaptativo com outros conjuntos de SNPs
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

library(vegan)     # RDA
library(terra)     # rasters
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)   # figuras

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta de resultados desta página.
out_dir <- file.path("outputs", "alt_conjuntos_snps")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem do roteiro 2
# -----------------------------------------------------------------------

# Lista com os objetos gravados no fim do roteiro 2.
resultados_GEA <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))

# Frequências dos alelos, clima padronizado das populações, e a média e o desvio padrão usados na padronização.
AllFreq <- resultados_GEA$AllFreq

Env <- resultados_GEA$Env

selected_bio_var <- resultados_GEA$selected_bio_var

center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

Coordinates <- resultados_GEA$Coordinates

dim(AllFreq)

# Os quatro conjuntos de SNPs candidatos, numa lista.
conjuntos <- list("RDA" = resultados_GEA$outliers_RDA, "LFMM" = resultados_GEA$cand_lfmm, "Interseção" = resultados_GEA$cand_snp_lfmm_rda, "União" = union(resultados_GEA$outliers_RDA, resultados_GEA$cand_lfmm))

# Quantos SNPs em cada conjunto.
sapply(conjuntos, length)

# -----------------------------------------------------------------------
# Um conjunto de cada vez
# -----------------------------------------------------------------------

# A RDA com os SNPs apontados pela RDA do roteiro 2.
AllFreq_cand <- AllFreq[, conjuntos[["RDA"]]]

RDA_outliers <- rda(as.formula(paste("AllFreq_cand ~", paste(selected_bio_var, collapse = " + "))), data = Env)

RsquareAdj(RDA_outliers)$adj.r.squared

# Peso de cada variável no primeiro eixo.
round(RDA_outliers$CCA$biplot[, "RDA1"], 2)

clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

adaptive_index <- function(RDA, K, env_pres, scale_env, center_env) {

  # Variáveis do modelo, com o peso de cada uma em cada eixo.
  pesos <- RDA$CCA$biplot

  variaveis <- rownames(pesos)

  Proj_pres <- list()

  for (i in 1:K) {

    # Começa com um raster de zeros e soma uma variável de cada vez.
    indice <- env_pres[[variaveis[1]]] * 0

    for (v in variaveis) {
      # Padronizar a camada com a mesma média e o mesmo desvio padrão das populações, e multiplicar pelo peso.
      indice <- indice + (env_pres[[v]] - center_env[v]) / scale_env[v] * pesos[v, i]
    }

    names(indice) <- paste0("RDA", i)

    Proj_pres[[i]] <- indice
  }

  # Devolve um raster com uma camada por eixo.
  rast(Proj_pres)
}

# Índice adaptativo do primeiro eixo, para esse conjunto.
indice_exemplo <- adaptive_index(RDA = RDA_outliers, K = 1, env_pres = clima, scale_env = scale_env, center_env = center_env)

plot(indice_exemplo, col = viridisLite::magma(100), main = "Índice adaptativo (RDA1), SNPs da RDA", axes = FALSE)

# -----------------------------------------------------------------------
# Os quatro conjuntos
# -----------------------------------------------------------------------

# Tabela para o resumo, lista para os mapas e lista para as posições das populações.
resumo <- data.frame()

indices <- list()

posicoes <- list()

for (nome in names(conjuntos)) {

  # A RDA com os SNPs do conjunto.
  AllFreq_cand <- AllFreq[, conjuntos[[nome]]]
  RDA_outliers <- rda(as.formula(paste("AllFreq_cand ~", paste(selected_bio_var, collapse = " + "))), data = Env)

  # Proporção da variação explicada pelo clima que cabe a cada eixo.
  importancia <- summary(RDA_outliers)$concont$importance

  # Resumo: número de SNPs, R² ajustado, importância do primeiro eixo e peso de cada variável nele.
  resumo <- rbind(resumo, data.frame(conjunto = nome, SNPs = length(conjuntos[[nome]]), R2_ajustado = RsquareAdj(RDA_outliers)$adj.r.squared, RDA1_porcento = 100 * importancia[2, 1], t(RDA_outliers$CCA$biplot[, "RDA1"])))

  # Mapa do índice adaptativo, primeiro eixo.
  indices[[nome]] <- adaptive_index(RDA = RDA_outliers, K = 1, env_pres = clima, scale_env = scale_env, center_env = center_env)

  # Posição das populações nos três primeiros eixos, cada eixo multiplicado pela sua importância, como no roteiro 3.
  x <- scores(RDA_outliers, choices = 1:3, display = "sites")
  for (i in 1:3) {
    x[, i] <- x[, i] * importancia[2, i]
  }
  posicoes[[nome]] <- x
}

# -----------------------------------------------------------------------
# O sinal dos eixos
# -----------------------------------------------------------------------

for (nome in names(conjuntos)) {

  # Correlação entre o mapa deste conjunto e o da interseção, célula a célula.
  correlacao <- cor(values(indices[[nome]]), values(indices[["Interseção"]]), use = "complete.obs")

  # Se for negativa, o eixo saiu invertido: trocar o sinal do mapa, das posições e dos pesos.
  if (correlacao < 0) {
    indices[[nome]] <- indices[[nome]] * -1
    posicoes[[nome]][, "RDA1"] <- posicoes[[nome]][, "RDA1"] * -1
    resumo[resumo$conjunto == nome, selected_bio_var] <- resumo[resumo$conjunto == nome, selected_bio_var] * -1
  }
}

resumo[, -1] <- round(resumo[, -1], 2)

resumo

# -----------------------------------------------------------------------
# Os mapas lado a lado
# -----------------------------------------------------------------------

# Contornos dos países, na projeção do raster.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

paises <- st_transform(paises, crs(clima))

par(mfrow = c(2, 2))

for (nome in names(conjuntos)) {
  plot(indices[[nome]], col = viridisLite::magma(100), main = paste0(nome, " (", length(conjuntos[[nome]]), " SNPs)"), axes = FALSE)
  plot(st_geometry(paises), border = "grey30", add = TRUE)
  points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.7)
}

par(mfrow = c(1, 1))

# Correlação entre os quatro mapas, célula a célula.
valores_mapas <- sapply(indices, function(mapa) values(mapa)[, 1])

round(cor(valores_mapas, use = "complete.obs"), 2)

# -----------------------------------------------------------------------
# Os grupos de populações
# -----------------------------------------------------------------------

# A mesma função do roteiro 3: numera os grupos pela posição média no primeiro eixo, da maior para a menor.
renumerar <- function(grupos, eixo) {

  medias <- sort(tapply(eixo, grupos, mean), decreasing = TRUE)

  match(as.character(grupos), names(medias))
}

# Tabela das populações, com uma coluna de grupo para cada conjunto.
classified_ind <- Coordinates

for (nome in names(conjuntos)) {
  set.seed(123)
  kmeans_2 <- kmeans(posicoes[[nome]], centers = 2, nstart = 50)
  classified_ind[, nome] <- renumerar(kmeans_2$cluster[classified_ind$loc_id], posicoes[[nome]][classified_ind$loc_id, "RDA1"])
}

head(classified_ind)

# Tamanho dos grupos em cada conjunto.
sapply(classified_ind[, names(conjuntos)], table)

# Quantas populações ficam no mesmo grupo que na interseção.
sapply(classified_ind[, names(conjuntos)], function(grupo) sum(grupo == classified_ind[, "Interseção"]))

# Tabela comprida para o mapa: as populações repetidas, uma vez para cada conjunto.
TAB_grupos <- data.frame()

for (nome in names(conjuntos)) {
  TAB_grupos <- rbind(TAB_grupos, data.frame(classified_ind[, c("loc_id", "long_wgs", "lat_wgs")], conjunto = nome, grupo = factor(classified_ind[, nome])))
}

TAB_grupos$conjunto <- factor(TAB_grupos$conjunto, levels = names(conjuntos))

paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

cores_kmeans <- c("1" = "#377eb8", "2" = "#4daf4a")

mapa_grupos <- ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = TAB_grupos, aes(x = long_wgs, y = lat_wgs, fill = grupo), shape = 21, size = 3.4, colour = "grey20") +
  scale_fill_manual(values = cores_kmeans, name = "Grupo (k-means)") +
  facet_wrap(~conjunto) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Dois grupos de populações, com cada conjunto de SNPs") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

mapa_grupos

ggsave(file.path(out_dir, "mapa_grupos_quatro_conjuntos.png"), mapa_grupos, width = 9.5, height = 7.4, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_grupos_quatro_conjuntos.png"), "\n", sep = "")

