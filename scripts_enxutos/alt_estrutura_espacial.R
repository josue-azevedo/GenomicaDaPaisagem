# Alternativa: estrutura genética com modelos espaciais
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages(c("remotes", "fields", "scatterpie")); remotes::install_github("bcm-uga/TESS3_encho_sen")
library(tess3r)    # TESS3
library(fields)    # interpolação
library(terra)     # rasters
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)   # figuras
library(scatterpie)   # gráficos de pizza sobre mapas

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta de resultados do roteiro 1 (de onde lemos) e desta página (onde gravamos).
dir_roteiro1 <- file.path("outputs", "01_estrutura_genetica")

out_dir <- file.path("outputs", "alt_estrutura_espacial")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem do roteiro 1
# -----------------------------------------------------------------------

# A matriz de genótipos filtrada: indivíduos nas linhas, SNPs nas colunas, valores 0, 1, 2 e NA.
genotipes_t <- readRDS(file.path(dir_roteiro1, "genotipes_t.rds"))

dim(genotipes_t)

genotipes_t[1:5, 1:6]

# Coordenadas dos indivíduos, postas na mesma ordem das linhas da matriz de genótipos.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Conferir: tem de dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

head(kentropyx_RAD_coor[, c("Sample_ID_full", "long_wgs", "lat_wgs")])

# A matriz Q do sNMF (K = 6), gravada pelo roteiro 1, para comparar no fim.
qmatrix <- read.csv(file.path(dir_roteiro1, "qmatrix_Ken_calcarata.csv"), row.names = 1)

head(round(qmatrix, 3))

# -----------------------------------------------------------------------
# Rodar o TESS3
# -----------------------------------------------------------------------

# Valores de K, número de repetições e número de núcleos do processador.
Ks <- 1:8

n_rep <- 5

n_cpu <- 4

# O TESS3 leva alguns minutos. Na primeira vez o resultado é gravado; nas seguintes, só é lido. Para rodar do zero, apague o arquivo.
arquivo_tess3 <- file.path(out_dir, "tess3_K1a8.rds")

if (file.exists(arquivo_tess3)) {
  tess3.obj <- readRDS(arquivo_tess3)
} else {
  set.seed(2024)
  tess3.obj <- tess3(X = as.matrix(genotipes_t), coord = as.matrix(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")]), K = Ks, method = "projected.ls", ploidy = 2, rep = n_rep, mask = 0.05, keep = "best", openMP.core.num = n_cpu)
  saveRDS(tess3.obj, arquivo_tess3)
  cat("Salvo em: ", arquivo_tess3, "\n", sep = "")
}

# -----------------------------------------------------------------------
# Quantos grupos
# -----------------------------------------------------------------------

# Erro de validação cruzada de cada repetição, para cada K.
validacao <- data.frame()

for (k in Ks) {
  validacao <- rbind(validacao, data.frame(K = k, erro = tess3.obj[[k]]$crossvalid.rmse))
}

head(validacao)

validacao_media <- aggregate(erro ~ K, data = validacao, FUN = mean)

round(validacao_media, 4)

ggplot(validacao, aes(x = K, y = erro)) +
  geom_point(colour = "grey60", alpha = 0.6) +
  geom_line(data = validacao_media, colour = "navy") +
  geom_point(data = validacao_media, colour = "navy", size = 2.6) +
  scale_x_continuous(breaks = Ks) +
  labs(x = "Número de populações ancestrais (K)", y = "Erro na validação cruzada", title = "TESS3: validação cruzada") +
  theme_classic()

# Quanto o erro cai a cada grupo acrescentado.
queda <- data.frame(de_K = Ks[-length(Ks)], para_K = Ks[-1], queda = -diff(validacao_media$erro))

round(queda, 4)

# -----------------------------------------------------------------------
# As matrizes de ancestralidade
# -----------------------------------------------------------------------

# A matriz Q do TESS3 para K = 6 e para K = 3, passadas para matrizes comuns, com os nomes dos indivíduos nas linhas.
q.matrix_6 <- qmatrix(tess3.obj, K = 6)

q.matrix_6 <- matrix(as.numeric(q.matrix_6), nrow = nrow(q.matrix_6), dimnames = list(rownames(genotipes_t), NULL))

q.matrix_3 <- qmatrix(tess3.obj, K = 3)

q.matrix_3 <- matrix(as.numeric(q.matrix_3), nrow = nrow(q.matrix_3), dimnames = list(rownames(genotipes_t), NULL))

head(round(q.matrix_6, 3))

head(round(q.matrix_3, 3))

# -----------------------------------------------------------------------
# Comparar com o sNMF
# -----------------------------------------------------------------------

alinhar <- function(Q_nova, Q_ref) {

  # Correlação de cada coluna da referência (linhas) com cada coluna da matriz nova (colunas).
  correlacao <- cor(Q_ref, Q_nova)

  ordem <- rep(NA, ncol(Q_ref))

  for (i in 1:ncol(Q_ref)) {

    # O par de colunas mais correlacionado entre os que ainda não foram usados.
    maior <- which(correlacao == max(correlacao), arr.ind = TRUE)[1, ]

    ordem[maior[1]] <- maior[2]

    # Tirar esse par da disputa.
    correlacao[maior[1], ] <- -Inf
    correlacao[, maior[2]] <- -Inf
  }

  # A matriz nova com as colunas na ordem da referência.
  Q_nova[, ordem]
}

q.matrix_6 <- alinhar(q.matrix_6, as.matrix(qmatrix))

colnames(q.matrix_6) <- colnames(qmatrix)

# Correlação entre os grupos do sNMF (linhas) e os do TESS3 com K = 6 (colunas), depois de alinhados.
round(cor(as.matrix(qmatrix), q.matrix_6), 2)

# Com K = 3 não há um par para cada grupo. Cada grupo do TESS3 recebe o nome do grupo do sNMF com que mais se parece, para herdar a cor dele.
round(cor(q.matrix_3, as.matrix(qmatrix)), 2)

colnames(q.matrix_3) <- colnames(qmatrix)[apply(cor(q.matrix_3, as.matrix(qmatrix)), 1, which.max)]

colnames(q.matrix_3)

# As cores dos grupos, pela mesma regra do roteiro 1: posição média de cada grupo do sNMF no mapa.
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

names(my.colors) <- colnames(qmatrix)

# Ordem dos indivíduos nos gráficos: pelo grupo principal no sNMF e, dentro do grupo, do maior para o menor coeficiente.
ordem_ind <- order(apply(qmatrix, 1, which.max), -apply(qmatrix, 1, max))

par(mfrow = c(3, 1), mar = c(1.5, 4, 2.5, 1))

barplot(t(as.matrix(qmatrix)[ordem_ind, ]), col = my.colors, border = "grey20", space = 0, ylab = "Ancestralidade", main = "sNMF (K = 6)", names.arg = rep("", nrow(qmatrix)))

barplot(t(q.matrix_6[ordem_ind, ]), col = my.colors, border = "grey20", space = 0, ylab = "Ancestralidade", main = "TESS3 (K = 6)", names.arg = rep("", nrow(q.matrix_6)))

barplot(t(q.matrix_3[ordem_ind, ]), col = my.colors[colnames(q.matrix_3)], border = "grey20", space = 0, ylab = "Ancestralidade", main = "TESS3 (K = 3)", names.arg = rep("", nrow(q.matrix_3)))

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

# -----------------------------------------------------------------------
# As pizzas no mapa
# -----------------------------------------------------------------------

# Para as três matrizes caberem na mesma tabela, a de K = 3 ganha colunas de zeros para os grupos que ela não tem.
q.matrix_3_completa <- matrix(0, nrow = nrow(q.matrix_3), ncol = 6, dimnames = list(rownames(q.matrix_3), colnames(qmatrix)))

q.matrix_3_completa[, colnames(q.matrix_3)] <- q.matrix_3

resultados <- list("sNMF (K = 6)" = as.matrix(qmatrix), "TESS3 (K = 6)" = q.matrix_6, "TESS3 (K = 3)" = q.matrix_3_completa)

# Coordenadas médias de cada localidade.
coords_pop <- aggregate(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")], by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

# Para cada resultado: a média da matriz Q por localidade, junto com as coordenadas.
pizzas <- data.frame()

for (nome in names(resultados)) {
  q_pop <- aggregate(as.data.frame(resultados[[nome]]), by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)
  pizzas <- rbind(pizzas, data.frame(merge(coords_pop, q_pop, by = "loc_id"), resultado = nome))
}

pizzas$resultado <- factor(pizzas$resultado, levels = names(resultados))

head(pizzas)

paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_scatterpie(data = pizzas, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.9), cols = colnames(qmatrix), colour = "grey20", linewidth = 0.15) +
  scale_fill_manual(values = my.colors, name = "Grupo") +
  facet_wrap(~resultado) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Ancestralidade por localidade, nos três resultados") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12), legend.position = "bottom")

# -----------------------------------------------------------------------
# O mapa interpolado
# -----------------------------------------------------------------------

# Grade de pontos onde a ancestralidade vai ser estimada: células de um quarto de grau.
grade <- rast(ext(-67, -34, -17.5, 7), resolution = 0.25, crs = "EPSG:4326")

grade

# Coordenadas do centro de cada célula da grade, e coordenadas dos indivíduos.
grade_xy <- crds(grade, na.rm = FALSE)

head(grade_xy)

xy <- as.matrix(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")])

# Um exemplo com um grupo: ajustar um modelo de krigagem aos coeficientes dos indivíduos e prever para a grade. O give.warnings = FALSE só evita um aviso técnico sobre o ajuste, que não muda o mapa.
modelo <- Krig(xy, q.matrix_6[, 1], theta = 10, give.warnings = FALSE)

exemplo <- grade

values(exemplo) <- predict(modelo, grade_xy)

plot(exemplo, main = "Ancestralidade interpolada de um grupo")

points(kentropyx_RAD_coor$long_wgs, kentropyx_RAD_coor$lat_wgs, pch = 21, bg = "white", cex = 0.7)

# Área de ocorrência, desenhada como no roteiro 3, que explica cada passo: os registros conhecidos da espécie são separados em manchas (registros a menos de 300 km uns dos outros), as manchas com menos de cinco registros são descartadas, e cada mancha que sobra recebe um contorno que acompanha os registros, com 100 km de margem.
registros <- read.csv2(file.path("dados", "kentropyx", "registros_ocorrencia_Kentropyx.csv"))

registros <- registros[grepl("calcarata", registros$Species), ]

registros_pts <- vect(registros, geom = c("Longitude", "Latitude"), crs = "EPSG:4326")

manchas <- disagg(aggregate(buffer(registros_pts, width = 150000)))

manchas$mancha <- 1:nrow(manchas)

registros_pts$mancha <- extract(manchas, registros_pts)$mancha

manchas_grandes <- as.numeric(names(which(table(registros_pts$mancha) >= 5)))

cascos <- list()

for (m in manchas_grandes) {
  cascos[[length(cascos) + 1]] <- hull(registros_pts[registros_pts$mancha == m, ], type = "concave_ratio", param = 0.3)
}

area_ocorrencia <- aggregate(buffer(vect(cascos), width = 100000))

# Função que repete o exemplo para todos os grupos de uma matriz Q e devolve, para cada célula, o grupo de maior ancestralidade e o valor dela.
interpolar <- function(Q) {

  camadas <- list()

  for (i in 1:ncol(Q)) {
    modelo <- Krig(xy, Q[, i], theta = 10, give.warnings = FALSE)
    camada <- grade
    values(camada) <- predict(modelo, grade_xy)
    names(camada) <- colnames(Q)[i]
    camadas[[i]] <- camada
  }

  # Juntar as camadas e limitar à área de ocorrência.
  camadas <- mask(rast(camadas), area_ocorrencia)

  tabela <- as.data.frame(camadas, xy = TRUE, na.rm = TRUE)

  tabela$grupo <- colnames(Q)[apply(tabela[, colnames(Q)], 1, which.max)]

  # Valores acima de 1, que são sobra da extrapolação, voltam para 1.
  tabela$ancestralidade <- pmin(apply(tabela[, colnames(Q)], 1, max), 1)

  tabela[, c("x", "y", "grupo", "ancestralidade")]
}

# Os dois valores de K, numa tabela só, e o grupo principal de cada indivíduo em cada um, para os pontos.
TAB_mapa <- rbind(data.frame(interpolar(q.matrix_3), resultado = "TESS3 (K = 3)"), data.frame(interpolar(q.matrix_6), resultado = "TESS3 (K = 6)"))

head(TAB_mapa)

pontos <- rbind(data.frame(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")], grupo = colnames(q.matrix_3)[apply(q.matrix_3, 1, which.max)], resultado = "TESS3 (K = 3)"), data.frame(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")], grupo = colnames(q.matrix_6)[apply(q.matrix_6, 1, which.max)], resultado = "TESS3 (K = 6)"))

mapa_tess3 <- ggplot() +
  geom_sf(data = paises_graus, fill = "grey97", colour = NA) +
  geom_raster(data = TAB_mapa, aes(x = x, y = y, fill = grupo, alpha = ancestralidade)) +
  scale_fill_manual(values = my.colors, name = "Grupo de maior\nancestralidade") +
  scale_alpha_continuous(range = c(0.15, 1), name = "Ancestralidade") +
  geom_sf(data = paises_graus, fill = NA, colour = "grey20", linewidth = 0.2) +
  geom_point(data = pontos, aes(x = long_wgs, y = lat_wgs), colour = "white", size = 3) +
  geom_point(data = pontos, aes(x = long_wgs, y = lat_wgs, colour = grupo), size = 1.9, show.legend = FALSE) +
  scale_colour_manual(values = my.colors) +
  facet_wrap(~resultado) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "TESS3: ancestralidade interpolada") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

mapa_tess3

ggsave(file.path(out_dir, "mapa_tess3_interpolado.png"), mapa_tess3, width = 11, height = 5, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_tess3_interpolado.png"), "\n", sep = "")

# -----------------------------------------------------------------------
# O que o resumo traz
# -----------------------------------------------------------------------

construct <- readRDS(file.path("outputs", "alt_estrutura_espacial", "construct", "construct_resumo.rds"))

# Um item para cada modelo: "sp" são os espaciais, "nsp" os não espaciais, e o número é o de camadas.
names(construct$modelos)

# Um exemplo: o modelo espacial com três camadas. "mistura" tem uma linha por localidade e uma coluna por camada, como uma matriz Q.
exemplo_cs <- construct$modelos[["spK3"]]

dim(exemplo_cs$mistura)

round(head(exemplo_cs$mistura), 2)

# "contribuicao" diz quanto da semelhança genética entre as localidades cada camada explica. A soma é 1.
round(exemplo_cs$contribuicao, 3)

# -----------------------------------------------------------------------
# Quantas camadas importam
# -----------------------------------------------------------------------

# Tabela com a contribuição das camadas em todos os modelos. Dentro de cada modelo, da maior para a menor.
contribuicoes <- data.frame()

for (nome in names(construct$modelos)) {
  modelo <- construct$modelos[[nome]]
  contribuicoes <- rbind(contribuicoes, data.frame(modelo = ifelse(modelo$espacial, "Espacial", "Não espacial"), K = modelo$K, camada = 1:modelo$K, contribuicao = sort(modelo$contribuicao, decreasing = TRUE)))
}

head(contribuicoes, 10)

# A mesma tabela em formato largo: uma linha por modelo, uma coluna por camada.
round(xtabs(contribuicao ~ paste(modelo, K) + camada, data = contribuicoes), 2)

ggplot(contribuicoes, aes(x = factor(K), y = contribuicao, fill = factor(camada))) +
  geom_col(colour = "grey20", linewidth = 0.2) +
  scale_fill_brewer(palette = "YlGnBu", direction = -1, name = "Camada (da maior\npara a menor)") +
  facet_wrap(~modelo) +
  labs(x = "Número de camadas (K)", y = "Contribuição", title = "conStruct: quanto cada camada contribui") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

# -----------------------------------------------------------------------
# As camadas no mapa
# -----------------------------------------------------------------------

# As proporções de mistura dos modelos espaciais com duas e com três camadas, com as coordenadas das localidades.
# A numeração das camadas é arbitrária e muda de um modelo para outro. Para os dois mapas ficarem comparáveis, a camada A é sempre a que domina na localidade mais a oeste; as outras vêm em ordem de contribuição.
oeste <- which.min(construct$coords[, "long_wgs"])

pizzas_cs <- data.frame()

for (nome in c("spK2", "spK3")) {

  modelo <- construct$modelos[[nome]]

  camada_oeste <- which.max(modelo$mistura[oeste, ])

  outras <- setdiff(order(modelo$contribuicao, decreasing = TRUE), camada_oeste)

  mistura <- modelo$mistura[, c(camada_oeste, outras)]

  # O modelo com duas camadas ganha uma terceira coluna de zeros, para caber na mesma tabela.
  if (ncol(mistura) == 2) {
    mistura <- cbind(mistura, 0)
  }

  colnames(mistura) <- c("camada_A", "camada_B", "camada_C")

  pizzas_cs <- rbind(pizzas_cs, data.frame(loc_id = rownames(construct$coords), construct$coords, mistura, modelo = paste0("conStruct espacial (K = ", modelo$K, ")")))
}

head(pizzas_cs)

# A menor proporção da camada A entre as localidades, em cada modelo.
aggregate(camada_A ~ modelo, data = pizzas_cs, FUN = function(x) round(min(x), 2))

ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_scatterpie(data = pizzas_cs, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.9), cols = c("camada_A", "camada_B", "camada_C"), colour = "grey20", linewidth = 0.15) +
  scale_fill_manual(values = c(camada_A = "#1b9e77", camada_B = "#d95f02", camada_C = "#7570b3"), labels = c("Camada A", "Camada B", "Camada C"), name = NULL) +
  facet_wrap(~modelo) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "conStruct: mistura das camadas em cada localidade") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12), legend.position = "bottom")

