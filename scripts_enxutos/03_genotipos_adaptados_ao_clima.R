# 3. Mapeando genótipos adaptados ao clima
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages("NbClust")
library(vegan)     # RDA
library(terra)     # rasters
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)   # figuras
library(NbClust)   # número de grupos do k-means

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta de resultados do roteiro 2 (de onde lemos) e deste roteiro (onde gravamos).
dir_roteiro2 <- file.path("outputs", "02_associacao_genoma_ambiente")

out_dir <- file.path("outputs", "03_genotipos_adaptados_ao_clima")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem do roteiro 2
# -----------------------------------------------------------------------

# Lista com os objetos gravados no fim do roteiro 2.
resultados_GEA <- readRDS(file.path(dir_roteiro2, "resultados_GEA.rds"))

names(resultados_GEA)

# Frequências dos alelos: populações (localidades) nas linhas, SNPs nas colunas.
AllFreq <- resultados_GEA$AllFreq

dim(AllFreq)

# Coordenadas das populações: em metros (long, lat) e em graus (long_wgs, lat_wgs).
Coordinates <- resultados_GEA$Coordinates

head(Coordinates)

# As quatro variáveis climáticas de cada população, já padronizadas (média 0, desvio padrão 1).
selected_bio_var <- resultados_GEA$selected_bio_var

Env <- resultados_GEA$Env

head(round(Env, 2))

# A média e o desvio padrão usados na padronização. Vamos precisar deles para padronizar o mapa do mesmo jeito.
center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

round(center_env, 1)

round(scale_env, 1)

# Os SNPs candidatos: os apontados pela RDA e pelo LFMM.
snp_cand <- resultados_GEA$cand_snp_lfmm_rda

length(snp_cand)

snp_cand

AllFreq_cand <- AllFreq[, snp_cand]

dim(AllFreq_cand)

round(AllFreq_cand[1:6, 1:5], 2)

# -----------------------------------------------------------------------
# A RDA só com os SNPs candidatos
# -----------------------------------------------------------------------

RDA_outliers <- rda(as.formula(paste("AllFreq_cand ~", paste(selected_bio_var, collapse = " + "))), data = Env)

RDA_outliers

# Quanto da variação dos candidatos o clima explica.
RsquareAdj(RDA_outliers)

R_squareAdj <- round(RsquareAdj(RDA_outliers)$adj.r.squared, 2)

# Teste de significância do modelo, por permutação. A semente fixa o sorteio.
set.seed(123)

test_sig_new <- anova.cca(RDA_outliers, permutations = 999)

test_sig_new

screeplot(RDA_outliers, main = "Eixos da RDA dos candidatos")

# Proporção da variação explicada pelo clima que cabe a cada eixo.
importancia <- summary(RDA_outliers)$concont$importance

round(importancia, 3)

RDA1_varex <- round(100 * importancia[2, 1], 1)

RDA2_varex <- round(100 * importancia[2, 2], 1)

# -----------------------------------------------------------------------
# Os SNPs e as variáveis no espaço da RDA
# -----------------------------------------------------------------------

# Posição de cada SNP candidato nos dois primeiros eixos.
TAB_loci <- as.data.frame(scores(RDA_outliers, choices = 1:2, display = "species", scaling = "none"))

head(round(TAB_loci, 3))

# Direção de cada variável climática nos mesmos eixos.
TAB_var <- as.data.frame(scores(RDA_outliers, choices = 1:2, display = "bp"))

round(TAB_var, 2)

# SNPs e setas estão em escalas diferentes. Este fator estica os SNPs para os dois caberem no mesmo gráfico.
multi_fact <- max(abs(TAB_var$RDA1)) / max(abs(TAB_loci$RDA1))

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_loci, aes(x = RDA1 * multi_fact, y = RDA2 * multi_fact), colour = "#EB8055", size = 3.5, alpha = 0.8) +
  geom_segment(data = TAB_var, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var, aes(x = 1.12 * RDA1, y = 1.12 * RDA2, label = rownames(TAB_var)), size = 4) +
  annotate("text", x = -Inf, y = -Inf, hjust = -0.1, vjust = -1.5, label = paste0("R² ajustado = ", R_squareAdj)) +
  labs(x = paste0("RDA 1 (", RDA1_varex, "%)"), y = paste0("RDA 2 (", RDA2_varex, "%)"), title = "SNPs candidatos e variáveis climáticas") +
  theme_classic()

# -----------------------------------------------------------------------
# Um exemplo com uma população
# -----------------------------------------------------------------------

# Os pesos de cada variável em cada eixo.
round(RDA_outliers$CCA$biplot, 2)

# O clima padronizado da primeira população.
round(Env[1, ], 2)

# Índice adaptativo dessa população no primeiro eixo: cada variável vezes o seu peso, tudo somado.
sum(Env[1, selected_bio_var] * RDA_outliers$CCA$biplot[selected_bio_var, "RDA1"])

# -----------------------------------------------------------------------
# O mesmo cálculo para o mapa inteiro
# -----------------------------------------------------------------------

# Raster de clima do presente, o mesmo do roteiro 2.
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

clima[[selected_bio_var]]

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

# Índice adaptativo do presente, para os dois primeiros eixos.
res_RDA_proj_current <- adaptive_index(RDA = RDA_outliers, K = 2, env_pres = clima, scale_env = scale_env, center_env = center_env)

res_RDA_proj_current

# Conferir: o valor do mapa no lugar da primeira população tem de ser o do exemplo acima.
pontos <- vect(Coordinates, geom = c("long", "lat"), crs = crs(clima))

extract(res_RDA_proj_current, pontos[1, ], ID = FALSE)

# O índice de todas as populações, tirado do mapa, e a posição real de cada uma na RDA, que vem dos genótipos.
indice_populacoes <- extract(res_RDA_proj_current, pontos, ID = FALSE)

posicao_populacoes <- scores(RDA_outliers, choices = 1:2, display = "sites")

# Quanto o índice previsto pelo clima acompanha a posição real, no primeiro eixo.
round(cor(indice_populacoes$RDA1, posicao_populacoes[, "RDA1"]), 2)

plot(indice_populacoes$RDA1, posicao_populacoes[, "RDA1"], pch = 19, col = "grey30", xlab = "Índice adaptativo previsto pelo clima (RDA 1)", ylab = "Posição real da população (RDA 1)", main = "Previsto e observado")

# Um mapa simples dos dois eixos, com as populações. A paleta "magma" vem do pacote viridisLite, que é instalado junto com o ggplot2; é a mesma usada no tutorial de Capblancq & Forester.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

paises <- st_transform(paises, crs(clima))

par(mfrow = c(1, 2))

for (eixo in names(res_RDA_proj_current)) {
  plot(res_RDA_proj_current[[eixo]], col = viridisLite::magma(100), main = paste("Índice adaptativo,", eixo), axes = FALSE)
  plot(st_geometry(paises), border = "grey30", add = TRUE)
  points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.7)
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# A posição de cada população
# -----------------------------------------------------------------------

# Posição das populações nos três primeiros eixos da RDA.
x <- scores(RDA_outliers, choices = 1:3, display = "sites")

head(round(x, 3))

# Os eixos não têm a mesma importância. Multiplicamos cada um pela proporção da variação que ele explica, para o primeiro pesar mais no agrupamento.
round(importancia[2, 1:3], 3)

x[, "RDA1"] <- x[, "RDA1"] * importancia[2, 1]

x[, "RDA2"] <- x[, "RDA2"] * importancia[2, 2]

x[, "RDA3"] <- x[, "RDA3"] * importancia[2, 3]

head(round(x, 3))

# -----------------------------------------------------------------------
# Quantos grupos
# -----------------------------------------------------------------------

# O k-means começa de pontos sorteados. A semente fixa o sorteio.
set.seed(123)

res <- NbClust(x, distance = "euclidean", min.nc = 2, max.nc = 6, method = "kmeans", index = "all")

# Quantos índices preferiram cada número de grupos (a coluna 0 são índices que não indicam um número).
table(res$Best.nc[1, ])

# O número escolhido pela maioria.
k_kmeans <- max(res$Best.partition)

k_kmeans

# O k-means com dois e com três grupos. O nstart repete o sorteio inicial várias vezes e fica com o melhor resultado.
set.seed(123)

kmeans_2 <- kmeans(x, centers = 2, nstart = 50)

set.seed(123)

kmeans_3 <- kmeans(x, centers = 3, nstart = 50)

# O número que o k-means dá a cada grupo depende do sorteio. Esta função renumera os grupos pela posição média no primeiro eixo, da maior para a menor, para a numeração ser sempre a mesma.
renumerar <- function(grupos, eixo) {

  # Média do eixo em cada grupo, da maior para a menor.
  medias <- sort(tapply(eixo, grupos, mean), decreasing = TRUE)

  # O grupo de maior média passa a ser o 1, o seguinte o 2, e assim por diante.
  match(as.character(grupos), names(medias))
}

# Tabela das populações com as duas classificações.
classified_ind <- Coordinates

classified_ind$RDA1 <- x[classified_ind$loc_id, "RDA1"]

classified_ind$RDA2 <- x[classified_ind$loc_id, "RDA2"]

classified_ind$kmeans_2 <- renumerar(kmeans_2$cluster[classified_ind$loc_id], classified_ind$RDA1)

classified_ind$kmeans_3 <- renumerar(kmeans_3$cluster[classified_ind$loc_id], classified_ind$RDA1)

head(classified_ind)

# Quantas populações em cada grupo, nas duas soluções.
table(classified_ind$kmeans_2)

table(classified_ind$kmeans_3)

# Como as populações passam de uma solução para a outra.
table(dois_grupos = classified_ind$kmeans_2, tres_grupos = classified_ind$kmeans_3)

# -----------------------------------------------------------------------
# Os grupos no espaço da RDA
# -----------------------------------------------------------------------

# Para desenhar as duas soluções lado a lado, o ggplot pede uma tabela comprida: as populações repetidas, uma vez para cada solução.
TAB_sites <- rbind(data.frame(classified_ind[, c("loc_id", "long_wgs", "lat_wgs", "RDA1", "RDA2")], solucao = "2 grupos (como no artigo)", cluster_name = classified_ind$kmeans_2), data.frame(classified_ind[, c("loc_id", "long_wgs", "lat_wgs", "RDA1", "RDA2")], solucao = "3 grupos (regra da maioria)", cluster_name = classified_ind$kmeans_3))

TAB_sites$cluster_name <- factor(TAB_sites$cluster_name)

head(TAB_sites)

# Uma cor para cada grupo. O grupo 1 tem a mesma cor nas duas soluções.
cores_kmeans <- c("1" = "#377eb8", "2" = "#4daf4a", "3" = "#e41a1c")

# Fator para as setas das variáveis caberem no mesmo gráfico que as populações.
multi_fact <- max(abs(TAB_sites$RDA1)) / max(abs(TAB_var$RDA1))

# O nome de cada variável numa coluna própria, para escrever ao lado das setas nos dois painéis.
TAB_var$variavel <- rownames(TAB_var)

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_sites, aes(x = RDA1, y = RDA2, fill = cluster_name), shape = 21, size = 4, colour = "grey20") +
  scale_fill_manual(values = cores_kmeans, name = "Grupo (k-means)") +
  geom_segment(data = TAB_var, aes(x = 0, y = 0, xend = RDA1 * multi_fact, yend = RDA2 * multi_fact), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var, aes(x = 1.12 * RDA1 * multi_fact, y = 1.12 * RDA2 * multi_fact, label = variavel), size = 3.6) +
  facet_wrap(~solucao) +
  labs(x = paste0("RDA 1 (", RDA1_varex, "%)"), y = paste0("RDA 2 (", RDA2_varex, "%)"), title = "Populações no espaço da RDA dos candidatos") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "grey40", fill = NA, linewidth = 0.5), panel.spacing = unit(1.4, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

# -----------------------------------------------------------------------
# Os grupos no mapa
# -----------------------------------------------------------------------

# O primeiro eixo do índice adaptativo, passado para graus, e transformado em tabela (uma linha por célula), que é o formato que o ggplot pede.
res_RDA_1_proj_current_t <- project(res_RDA_proj_current[["RDA1"]], "EPSG:4326")

TAB_RDAA <- as.data.frame(res_RDA_1_proj_current_t, xy = TRUE)

colnames(TAB_RDAA)[3] <- "value"

head(TAB_RDAA)

# Contornos dos países em graus, para este mapa.
paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

rda_plot <- ggplot() +
  geom_raster(data = TAB_RDAA, aes(x = x, y = y, fill = value)) +
  scale_fill_viridis_c(name = "Índice adaptativo\n(RDA 1)", option = "magma") +
  geom_sf(data = paises_graus, fill = NA, colour = "grey20", linewidth = 0.2) +
  geom_point(data = TAB_sites, aes(x = long_wgs, y = lat_wgs), colour = "white", size = 4.6) +
  geom_point(data = TAB_sites, aes(x = long_wgs, y = lat_wgs, colour = cluster_name), size = 3.2) +
  scale_colour_manual(values = cores_kmeans, name = "Grupo (k-means)") +
  facet_wrap(~solucao) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Índice adaptativo e genótipos adaptados ao clima") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.4, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

rda_plot

# -----------------------------------------------------------------------
# O índice adaptativo em classes
# -----------------------------------------------------------------------

# Registros conhecidos de Kentropyx calcarata, os mesmos do mapa da introdução do roteiro 1.
registros <- read.csv2(file.path("dados", "kentropyx", "registros_ocorrencia_Kentropyx.csv"))

registros <- registros[grepl("calcarata", registros$Species), ]

nrow(registros)

head(registros)

# Passar os registros para pontos, na projeção do raster.
registros_pts <- vect(registros, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")

registros_pts <- project(registros_pts, crs(clima))

# 1. As manchas. Um círculo de 150 km em volta de cada registro; os círculos que se tocam formam uma mancha. O disagg() separa as manchas em polígonos.
manchas <- disagg(aggregate(buffer(registros_pts, width = 150000)))

manchas$mancha <- 1:nrow(manchas)

# Em que mancha está cada registro, e quantos registros há em cada uma.
registros_pts$mancha <- extract(manchas, registros_pts)$mancha

table(registros_pts$mancha)

# 2. As manchas com pelo menos cinco registros ficam. As outras são registros isolados.
manchas_grandes <- as.numeric(names(which(table(registros_pts$mancha) >= 5)))

isolados <- registros_pts[!registros_pts$mancha %in% manchas_grandes, ]

registros[!registros_pts$mancha %in% manchas_grandes, c("Country", "Longitude", "Latitude")]

# 3. Para cada mancha, o casco côncavo dos registros. O parâmetro vai de 0 (contorno muito recortado) a 1 (casco convexo, sem reentrâncias); 0.3 acompanha as reentrâncias grandes e ignora as pequenas.
cascos <- list()

for (m in manchas_grandes) {
  cascos[[length(cascos) + 1]] <- hull(registros_pts[registros_pts$mancha == m, ], type = "concave_ratio", param = 0.3)
}

# A margem de 100 km em volta dos cascos, tudo junto num objeto só.
area_ocorrencia <- aggregate(buffer(vect(cascos), width = 100000))

# A moldura do mapa: todos os registros, com 300 km de folga.
moldura <- ext(registros_pts) + 300000

plot(area_ocorrencia, col = adjustcolor("#2f6b4c", 0.25), border = "#2f6b4c", lwd = 1.5, xlim = moldura[1:2], ylim = moldura[3:4], axes = FALSE, main = "Área de ocorrência usada no tutorial", cex.main = 0.95)

plot(st_geometry(paises), border = "grey50", add = TRUE)

points(registros_pts, pch = 21, bg = "white", col = "grey10", cex = 0.5, lwd = 0.4)

points(isolados, pch = 4, col = "#d95f02", cex = 1.2, lwd = 2)

# Recortar o índice adaptativo por essa área.
indice_area <- mask(crop(res_RDA_proj_current, area_ocorrencia), area_ocorrencia)

plot(indice_area[["RDA1"]], col = viridisLite::magma(100), main = "Índice adaptativo (RDA1) na área de ocorrência", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

# Os registros conhecidos, em branco com contorno escuro, para aparecerem sobre as cores do mapa.
points(registros_pts, pch = 21, bg = "white", col = "grey10", cex = 0.55, lwd = 0.5)

# Tabela com uma linha por célula da área e uma coluna por eixo. A coluna "cell" guarda o número da célula, para devolver o resultado ao mapa depois.
valores <- as.data.frame(indice_area, cells = TRUE, na.rm = TRUE)

dim(valores)

head(valores)

# Como no agrupamento das populações, cada eixo pesa de acordo com a sua importância.
valores_k <- cbind(RDA1 = valores$RDA1 * importancia[2, 1], RDA2 = valores$RDA2 * importancia[2, 2])

# Um raster vazio com o formato da área, para receber as classes, e uma tabela para juntar as duas soluções.
indice_classes <- indice_area[["RDA1"]]

TAB_classes <- data.frame()

for (k in 2:3) {

  # k-means das células, com k classes.
  set.seed(123)
  kmeans_mapa <- kmeans(valores_k, centers = k, nstart = 20)

  # Mesma regra de numeração das populações: a classe 1 é a de maior índice médio no primeiro eixo.
  classes <- renumerar(kmeans_mapa$cluster, valores$RDA1)

  # Devolver a classe de cada célula para o raster.
  values(indice_classes) <- NA
  indice_classes[valores$cell] <- classes

  # Em que classe do mapa cai cada população.
  classified_ind[, paste0("classe_mapa_", k)] <- extract(indice_classes, vect(classified_ind, geom = c("long", "lat"), crs = crs(clima)), ID = FALSE)[, 1]

  # Passar para graus e para tabela, e juntar à tabela das duas soluções.
  tabela_k <- as.data.frame(project(indice_classes, "EPSG:4326", method = "near"), xy = TRUE)
  colnames(tabela_k)[3] <- "classe"
  tabela_k$solucao <- ifelse(k == 2, "2 grupos (como no artigo)", "3 grupos (regra da maioria)")
  TAB_classes <- rbind(TAB_classes, tabela_k)
}

TAB_classes$classe <- factor(TAB_classes$classe)

head(TAB_classes)

# Com duas classes: em que classe do mapa (linhas) caem as populações de cada grupo (colunas).
table(classe_do_mapa = classified_ind$classe_mapa_2, grupo_da_populacao = classified_ind$kmeans_2)

# Com três classes.
table(classe_do_mapa = classified_ind$classe_mapa_3, grupo_da_populacao = classified_ind$kmeans_3)

# Tons claros das cores dos grupos para as classes do mapa.
cores_classes <- c("1" = "#c6dbef", "2" = "#d5ecd0", "3" = "#f6cfcf")

mapa_classes <- ggplot() +
  geom_sf(data = paises_graus, fill = "white", colour = NA) +
  geom_raster(data = TAB_classes, aes(x = x, y = y, fill = classe)) +
  scale_fill_manual(values = cores_classes, name = "Classe do mapa\n(índice agrupado)") +
  geom_sf(data = paises_graus, fill = NA, colour = "grey20", linewidth = 0.2) +
  geom_point(data = TAB_sites, aes(x = long_wgs, y = lat_wgs), colour = "white", size = 4.6) +
  geom_point(data = TAB_sites, aes(x = long_wgs, y = lat_wgs, colour = cluster_name), size = 3.2) +
  scale_colour_manual(values = cores_kmeans, name = "Grupo da população\n(k-means)") +
  facet_wrap(~solucao) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Índice adaptativo em classes e grupos das populações") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.4, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

mapa_classes

# -----------------------------------------------------------------------
# O clima de cada genótipo
# -----------------------------------------------------------------------

# Voltar as variáveis para as unidades originais, desfazendo a padronização.
Env_original <- as.data.frame(Env)

for (v in selected_bio_var) {
  Env_original[, v] <- Env[, v] * scale_env[v] + center_env[v]
}

# Juntar as duas classificações, conferindo antes que a ordem das populações é a mesma nas duas tabelas.
all(rownames(Env_original) == classified_ind$loc_id)

Env_original$kmeans_2 <- factor(classified_ind$kmeans_2)

Env_original$kmeans_3 <- factor(classified_ind$kmeans_3)

head(Env_original)

par(mfrow = c(2, 4))

for (solucao in c("kmeans_2", "kmeans_3")) {
  for (v in selected_bio_var) {
    boxplot(Env_original[, v] ~ Env_original[, solucao], col = cores_kmeans, xlab = ifelse(solucao == "kmeans_2", "Grupo (2 grupos)", "Grupo (3 grupos)"), ylab = "", main = v)
  }
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# O que foi gravado e o que vem depois
# -----------------------------------------------------------------------

# A RDA dos candidatos, os SNPs e a classificação das populações (com dois e com três grupos), para o próximo roteiro.
saveRDS(list(RDA_outliers = RDA_outliers, snp_cand = snp_cand, AllFreq_cand = AllFreq_cand, classified_ind = classified_ind), file.path(out_dir, "resultados_genotipos.rds"))

cat("Salvo em: ", file.path(out_dir, "resultados_genotipos.rds"), "\n", sep = "")

# O índice adaptativo do presente, como raster.
writeRaster(res_RDA_proj_current, file.path(out_dir, "indice_adaptativo_presente.tif"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "indice_adaptativo_presente.tif"), "\n", sep = "")

# A área de ocorrência, para os próximos roteiros usarem a mesma.
writeVector(area_ocorrencia, file.path(out_dir, "area_ocorrencia.gpkg"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "area_ocorrencia.gpkg"), "\n", sep = "")

# A classificação das populações em tabela, para abrir fora do R. As colunas kmeans_2 e kmeans_3 são as duas soluções.
write.csv(classified_ind, file.path(out_dir, "populacoes_kmeans.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "populacoes_kmeans.csv"), "\n", sep = "")

# Os dois mapas.
ggsave(file.path(out_dir, "mapa_indice_adaptativo_kmeans.png"), rda_plot, width = 11, height = 4.8, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_indice_adaptativo_kmeans.png"), "\n", sep = "")

ggsave(file.path(out_dir, "mapa_indice_em_classes.png"), mapa_classes, width = 11, height = 4.8, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_indice_em_classes.png"), "\n", sep = "")
