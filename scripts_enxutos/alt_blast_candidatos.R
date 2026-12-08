# Alternativa: procurar os SNPs candidatos em genomas de referência
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# O resultado para os candidatos do tutorial
# -----------------------------------------------------------------------

library(vegan)     # RDA (só na última parte da página)
library(terra)     # rasters
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)   # figuras

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# A tabela-resumo: uma linha por loco candidato.
blast <- read.csv(file.path("dados", "kentropyx", "blast_candidatos.csv"))

dim(blast)

names(blast)

# As colunas "acertos_" contam os acertos que passaram no filtro, em cada genoma.
head(blast[, c("SNP", "comprimento_pb", "acertos_A_tigris", "acertos_A_marmoratus", "acertos_A_inornatus", "acertos_S_merianae", "categoria")], 10)

# Quantos loci em cada situação.
table(blast$categoria)

par(mar = c(4, 13, 2, 1))

barplot(sort(table(blast$categoria)), horiz = TRUE, las = 1, col = "grey70", xlab = "Número de loci candidatos", main = "O que o BLAST achou")

par(mar = c(5, 4, 4, 2) + 0.1)

# Os dois loci repetitivos e o número de acertos em cada genoma.
blast[blast$categoria == "repetitivo", c("SNP", "acertos_A_tigris", "acertos_A_marmoratus", "acertos_A_inornatus", "acertos_S_merianae")]

# -----------------------------------------------------------------------
# O mesmo lugar nos três genomas de *Aspidoscelis*?
# -----------------------------------------------------------------------

unicos <- blast[blast$categoria == "acerto único", ]

unicos[, c("SNP", "cromossomo_A_tigris", "cromossomo_A_marmoratus", "cromossomo_A_inornatus", "identidade_pct", "cobertura_pct", "valor_E")]

# A numeração dos cromossomos é a mesma em A. tigris e A. marmoratus?
table(tigris = unicos$cromossomo_A_tigris, marmoratus = unicos$cromossomo_A_marmoratus)

# -----------------------------------------------------------------------
# Dentro de genes ou perto deles
# -----------------------------------------------------------------------

unicos[, c("SNP", "cromossomo_A_tigris", "gene", "descricao_gene", "tipo_gene", "relacao_com_o_gene", "distancia_pb")]

table(unicos$relacao_com_o_gene)

# -----------------------------------------------------------------------
# O que muda se ficarmos só com os loci bem localizados?
# -----------------------------------------------------------------------

resultados_GEA <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))

AllFreq <- resultados_GEA$AllFreq

Env <- resultados_GEA$Env

selected_bio_var <- resultados_GEA$selected_bio_var

center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

Coordinates <- resultados_GEA$Coordinates

# Os três conjuntos, a partir da tabela do BLAST.
conjuntos <- list("Os 20 candidatos" = blast$SNP, "Sem os 2 repetitivos" = blast$SNP[blast$categoria != "repetitivo"], "Só os 11 com lugar único" = blast$SNP[blast$categoria == "acerto único"])

sapply(conjuntos, length)

# O índice adaptativo, com a mesma função do roteiro 3 (de Capblancq & Forester 2021, reescrita para o pacote terra).
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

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

# A mesma função do roteiro 3: numera os grupos pela posição média no primeiro eixo, da maior para a menor.
renumerar <- function(grupos, eixo) {
  medias <- sort(tapply(eixo, grupos, mean), decreasing = TRUE)
  match(as.character(grupos), names(medias))
}

# Para cada conjunto: a RDA, o resumo do modelo, o mapa do índice adaptativo e os dois grupos de populações do k-means.
resumo <- data.frame()

indices <- list()

classified_ind <- Coordinates

for (nome in names(conjuntos)) {

  AllFreq_cand <- AllFreq[, conjuntos[[nome]]]

  RDA_outliers <- rda(as.formula(paste("AllFreq_cand ~", paste(selected_bio_var, collapse = " + "))), data = Env)

  importancia <- summary(RDA_outliers)$concont$importance

  indice <- adaptive_index(RDA = RDA_outliers, K = 1, env_pres = clima, scale_env = scale_env, center_env = center_env)

  # Posição das populações nos três primeiros eixos, cada eixo multiplicado pela sua importância.
  posicoes <- scores(RDA_outliers, choices = 1:3, display = "sites")

  for (i in 1:3) {
    posicoes[, i] <- posicoes[, i] * importancia[2, i]
  }

  # O sinal de um eixo de RDA é arbitrário. Se o primeiro eixo saiu ao contrário do do primeiro conjunto, trocamos o sinal.
  sinal <- 1

  if (length(indices) > 0) {
    if (cor(values(indice), values(indices[[1]]), use = "complete.obs") < 0) {
      sinal <- -1
    }
  }

  indices[[nome]] <- indice * sinal

  posicoes[, "RDA1"] <- posicoes[, "RDA1"] * sinal

  resumo <- rbind(resumo, data.frame(conjunto = nome, SNPs = length(conjuntos[[nome]]), R2_ajustado = RsquareAdj(RDA_outliers)$adj.r.squared, RDA1_porcento = 100 * importancia[2, 1], t(RDA_outliers$CCA$biplot[, "RDA1"] * sinal)))

  set.seed(123)

  kmeans_2 <- kmeans(posicoes, centers = 2, nstart = 50)

  classified_ind[, nome] <- renumerar(kmeans_2$cluster[classified_ind$loc_id], posicoes[classified_ind$loc_id, "RDA1"])
}

resumo[, -1] <- round(resumo[, -1], 2)

resumo

# Correlação entre os três mapas do índice adaptativo, célula a célula.
round(cor(sapply(indices, function(mapa) values(mapa)[, 1]), use = "complete.obs"), 3)

# Tamanho dos dois grupos de populações em cada conjunto, e quantas populações ficam no mesmo grupo que com os 20 candidatos.
sapply(classified_ind[, names(conjuntos)], table)

sapply(classified_ind[, names(conjuntos)], function(grupo) sum(grupo == classified_ind[, "Os 20 candidatos"]))

# Tabela comprida para o mapa: as populações repetidas, uma vez para cada conjunto.
TAB_grupos <- data.frame()

for (nome in names(conjuntos)) {
  TAB_grupos <- rbind(TAB_grupos, data.frame(classified_ind[, c("loc_id", "long_wgs", "lat_wgs")], conjunto = nome, grupo = factor(classified_ind[, nome])))
}

TAB_grupos$conjunto <- factor(TAB_grupos$conjunto, levels = names(conjuntos))

paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = TAB_grupos, aes(x = long_wgs, y = lat_wgs, fill = grupo), shape = 21, size = 3, colour = "grey20") +
  scale_fill_manual(values = c("1" = "#377eb8", "2" = "#4daf4a"), name = "Grupo (k-means)") +
  facet_wrap(~conjunto) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Os dois grupos de populações, com cada conjunto de candidatos") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 11))

