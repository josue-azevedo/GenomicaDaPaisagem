#' ---
#' title: "Alternativa: um mapa mais elaborado"
#' subtitle: "Genômica da paisagem em organismos terrestres"
#' author: "Josué A. R. Azevedo"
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
#' ::: {.em-construcao}
#' **Página em revisão.** O texto desta página ainda precisa ser conferido por completo pelo autor.
#' :::
#'
#' # Introdução
#'
#' No [roteiro 1](01_estrutura_genetica.html), o mapa da estrutura genética usa poucas camadas, para o código caber no texto. Esta página mostra duas coisas: como baixar e preparar as camadas de fundo usadas em todos os mapas do tutorial, e como montar uma versão mais trabalhada do mesmo mapa, com relevo, biomas, estados e uma pizza por indivíduo.
#'
#' Esta página usa o resultado do roteiro 1 (a matriz Q do sNMF). Rode o roteiro 1 antes.
#'
#' # Antes de começar

# Instalação (rodar só uma vez): install.packages(c("sf", "terra", "ggplot2", "scatterpie", "ggspatial"))
# Só para baixar as camadas pela primeira vez: install.packages(c("rnaturalearth", "geobr", "geodata"))
library(sf)           # dados vetoriais (pontos, linhas, polígonos)
library(terra)        # rasters
library(ggplot2)      # figuras
library(scatterpie)   # gráficos de pizza sobre mapas
library(ggspatial)    # barra de escala e seta de norte

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

# Pasta das camadas de fundo e pasta dos arquivos brutos baixados (que são grandes e podem ser apagados depois).
pasta_mapa <- file.path("dados", "mapa_base")

pasta_downloads <- file.path(pasta_mapa, "downloads")

dir.create(pasta_downloads, recursive = TRUE, showWarnings = FALSE)

# As operações de recorte abaixo funcionam melhor com a geometria plana do sf.
sf_use_s2(FALSE)

#' # Baixar e preparar as camadas
#'
#' Cada camada é baixada uma vez só, recortada para a área de estudo e gravada em `dados/mapa_base/`. Se o arquivo já existe, o bloco é pulado. Os arquivos brutos somam cerca de 160 MB; as camadas recortadas, menos de 20 MB.

# Área de estudo, um pouco maior que a distribuição da espécie: longitude de -80 a -32, latitude de -22 a 13.
area <- st_as_sfc(st_bbox(c(xmin = -80, ymin = -22, xmax = -32, ymax = 13), crs = 4326))

# Função para recortar qualquer camada pela área de estudo: passa para graus (WGS84), corrige geometrias inválidas e recorta.
recortar <- function(camada) {
  camada <- st_make_valid(st_transform(camada, 4326))
  suppressWarnings(st_intersection(camada, area))
}

# Países (Natural Earth, escala 1:10 milhões).
if (!file.exists(file.path(pasta_mapa, "paises.gpkg"))) {
  paises <- rnaturalearth::ne_countries(scale = 10, returnclass = "sf")
  st_write(recortar(paises[, "name_pt"]), file.path(pasta_mapa, "paises.gpkg"), quiet = TRUE)
}

# Estados do Brasil (IBGE, pelo pacote geobr).
if (!file.exists(file.path(pasta_mapa, "estados.gpkg"))) {
  estados <- geobr::read_state(year = 2020, showProgress = FALSE)
  st_write(recortar(estados[, c("abbrev_state", "name_state")]), file.path(pasta_mapa, "estados.gpkg"), quiet = TRUE)
}

# Biomas do Brasil (IBGE 2019, pelo pacote geobr).
if (!file.exists(file.path(pasta_mapa, "biomas.gpkg"))) {
  biomas <- geobr::read_biomes(year = 2019, showProgress = FALSE)
  biomas <- biomas[biomas$name_biome != "Sistema Costeiro", "name_biome"]
  st_write(recortar(biomas), file.path(pasta_mapa, "biomas.gpkg"), quiet = TRUE)
}

# Rios e lagos (Natural Earth, escala 1:10 milhões).
if (!file.exists(file.path(pasta_mapa, "rios.gpkg"))) {
  rios <- rnaturalearth::ne_download(scale = 10, type = "rivers_lake_centerlines", category = "physical", destdir = pasta_downloads, load = TRUE, returnclass = "sf")
  st_write(recortar(rios[, c("name", "scalerank")]), file.path(pasta_mapa, "rios.gpkg"), quiet = TRUE)
}

if (!file.exists(file.path(pasta_mapa, "lagos.gpkg"))) {
  lagos <- rnaturalearth::ne_download(scale = 10, type = "lakes", category = "physical", destdir = pasta_downloads, load = TRUE, returnclass = "sf")
  st_write(recortar(lagos[, "name"]), file.path(pasta_mapa, "lagos.gpkg"), quiet = TRUE)
}

# Formações vegetais: ecorregiões do mundo (RESOLVE 2017), agrupadas pelo tipo de bioma. É o arquivo mais pesado, cerca de 150 MB.
if (!file.exists(file.path(pasta_mapa, "formacoes.gpkg"))) {
  arquivo_zip <- file.path(pasta_downloads, "Ecoregions2017.zip")
  # O download é grande: damos 30 minutos de prazo antes de o R desistir.
  options(timeout = 1800)
  if (!file.exists(arquivo_zip)) download.file("https://storage.googleapis.com/teow2016/Ecoregions2017.zip", arquivo_zip, mode = "wb")
  unzip(arquivo_zip, exdir = file.path(pasta_downloads, "Ecoregions2017"))
  ecorregioes <- st_read(file.path(pasta_downloads, "Ecoregions2017", "Ecoregions2017.shp"), quiet = TRUE)
  ecorregioes <- recortar(ecorregioes[, "BIOME_NAME"])
  # Nomes em português para os tipos de bioma que ocorrem na área.
  traducao <- c("Tropical & Subtropical Moist Broadleaf Forests" = "Floresta úmida", "Tropical & Subtropical Dry Broadleaf Forests" = "Floresta seca", "Tropical & Subtropical Grasslands, Savannas & Shrublands" = "Savana", "Deserts & Xeric Shrublands" = "Vegetação xérica", "Flooded Grasslands & Savannas" = "Campos inundáveis", "Montane Grasslands & Shrublands" = "Campos de altitude", "Mangroves" = "Manguezal")
  ecorregioes$formacao <- unname(traducao[ecorregioes$BIOME_NAME])
  ecorregioes <- ecorregioes[!is.na(ecorregioes$formacao), ]
  # Juntar todas as ecorregiões de cada formação num polígono só e simplificar o contorno.
  formacoes <- aggregate(ecorregioes["formacao"], by = list(formacao = ecorregioes$formacao), FUN = function(x) x[1])[, "formacao"]
  formacoes <- st_simplify(st_make_valid(formacoes), dTolerance = 0.01, preserveTopology = TRUE)
  st_write(formacoes, file.path(pasta_mapa, "formacoes.gpkg"), quiet = TRUE)
}

# Relevo sombreado, calculado a partir da altitude (WorldClim, pelo pacote geodata).
if (!file.exists(file.path(pasta_mapa, "sombreamento.tif"))) {
  altitude <- geodata::elevation_global(res = 2.5, path = pasta_downloads)
  altitude <- crop(altitude, ext(-80, -32, -22, 13))
  # O sombreamento simula a luz do sol vindo de noroeste (315 graus), a 40 graus acima do horizonte.
  declive <- terrain(altitude, "slope", unit = "radians")
  orientacao <- terrain(altitude, "aspect", unit = "radians")
  sombra <- shade(declive, orientacao, angle = 40, direction = 315)
  writeRaster(sombra, file.path(pasta_mapa, "sombreamento.tif"))
}

# As camadas prontas.
list.files(pasta_mapa, pattern = "gpkg$|tif$")

#' # Ler e conferir as camadas

paises <- st_read(file.path(pasta_mapa, "paises.gpkg"), quiet = TRUE)

estados <- st_read(file.path(pasta_mapa, "estados.gpkg"), quiet = TRUE)

biomas <- st_read(file.path(pasta_mapa, "biomas.gpkg"), quiet = TRUE)

rios <- st_read(file.path(pasta_mapa, "rios.gpkg"), quiet = TRUE)

lagos <- st_read(file.path(pasta_mapa, "lagos.gpkg"), quiet = TRUE)

formacoes <- st_read(file.path(pasta_mapa, "formacoes.gpkg"), quiet = TRUE)

sombra <- rast(file.path(pasta_mapa, "sombreamento.tif"))

# O que há em cada camada.
biomas$name_biome

formacoes$formacao

# scalerank dos rios: de 1 (os maiores) a 9 (os menores).
table(rios$scalerank)

sombra

#+ fig.width=8, fig.height=6
# Conferir o relevo sombreado: claro nas encostas viradas para a luz, escuro nas viradas para o outro lado.
plot(sombra, col = grey(seq(0.3, 1, length.out = 50)), legend = FALSE, main = "Relevo sombreado")

plot(st_geometry(paises), border = "grey20", add = TRUE)

#+ fig.width=8, fig.height=6
# Conferir as camadas vetoriais, umas sobre as outras.
plot(st_geometry(formacoes), col = c("#d6d2b8", "#b8d6cf", "#d9cf9a", "#b9d8ab", "#8fbfae", "#f2e3a1", "#ecdcc0"), border = NA, axes = TRUE, main = "Formações, biomas, rios e países")

plot(st_geometry(biomas), border = "#7a5a2e", lwd = 1.2, add = TRUE)

plot(st_geometry(rios[rios$scalerank <= 6, ]), col = "#3f7fb5", add = TRUE)

plot(st_geometry(paises), border = "grey20", add = TRUE)

#' # Preparar as camadas para o mapa
#'
#' O mapa final mostra a mesma janela do mapa do roteiro 1. Antes de desenhar, simplificamos o que é pesado e transformamos o relevo numa imagem em tons de cinza, que entra como fundo.

# Limites do mapa, em graus.
xlim_mapa <- c(-67, -34)

ylim_mapa <- c(-17.5, 7)

# O contorno dos estados vem muito detalhado e deixa o mapa lento. Simplificamos, com tolerância de 0,02 grau (cerca de 2 km).
estados <- suppressWarnings(st_simplify(estados, dTolerance = 0.02, preserveTopology = TRUE))

# Rios maiores com linha mais grossa: a espessura vai de 0,7 (scalerank 1) a 0,15 (scalerank 7).
rios <- rios[rios$scalerank <= 7, ]

rios$espessura <- 0.7 - (rios$scalerank - 1) * (0.55 / 6)

# Floresta de um lado, formações abertas e secas do outro, como no roteiro 1.
floresta <- formacoes[formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

aberto <- formacoes[!formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

# Recortar o relevo para a janela do mapa, com uma folga de 1 grau.
sombra <- crop(sombra, ext(xlim_mapa[1] - 1, xlim_mapa[2] + 1, ylim_mapa[1] - 1, ylim_mapa[2] + 1))

# Transformar o raster numa matriz de números, na mesma disposição do mapa (linhas = latitude, colunas = longitude).
matriz_sombra <- as.matrix(sombra, wide = TRUE)

dim(matriz_sombra)

range(matriz_sombra, na.rm = TRUE)

# Reescalar para ir de 0 (mais escuro) a 1 (mais claro).
matriz_sombra <- (matriz_sombra - min(matriz_sombra, na.rm = TRUE)) / (max(matriz_sombra, na.rm = TRUE) - min(matriz_sombra, na.rm = TRUE))

# Cada número vira um tom de cinza claro (de 0,55 a 1). O mar, que é NA, fica transparente.
imagem_sombra <- matrix(NA_character_, nrow = nrow(matriz_sombra), ncol = ncol(matriz_sombra))

tem_valor <- !is.na(matriz_sombra)

imagem_sombra[tem_valor] <- grey(0.55 + 0.45 * matriz_sombra[tem_valor])

# Limites da imagem, para o ggplot saber onde colocá-la.
limites_sombra <- as.vector(ext(sombra))

limites_sombra

# Nomes dos biomas, com a posição escolhida à mão para não cobrir os pontos.
rotulos_biomas <- data.frame(rotulo = c("AMAZÔNIA", "CERRADO", "CAATINGA", "MATA\nATLÂNTICA"), x = c(-63.5, -46, -40.5, -36.3), y = c(-1.3, -14.5, -9, -13.2))

rotulos_biomas

#' # A ancestralidade de cada indivíduo
#'
#' No roteiro 1 havia uma pizza por localidade, com a média dos indivíduos. Aqui cada indivíduo tem a sua pizza. O problema é que indivíduos coletados no mesmo ponto ficariam um em cima do outro. A solução é afastar cada pizza um pouco do ponto de coleta, em círculo, e ligar a pizza ao lugar verdadeiro com uma linha fina.

# Matriz Q gravada pelo roteiro 1: uma linha por indivíduo, uma coluna por grupo.
qmatrix <- read.csv(file.path("outputs", "01_estrutura_genetica", "qmatrix_Ken_calcarata.csv"), row.names = 1)

head(round(qmatrix, 3))

bestK <- ncol(qmatrix)

# Coordenadas, na mesma ordem das linhas da matriz Q.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(qmatrix), kentropyx_RAD_coor$Sample_ID_full), ]

# Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(qmatrix))

# Cor e nome de cada grupo pela posição no mapa, com a mesma regra do roteiro 1.
centro <- data.frame(cluster = colnames(qmatrix), long = NA, lat = NA)

for (i in 1:bestK) {
  centro$long[i] <- weighted.mean(kentropyx_RAD_coor$long_wgs, qmatrix[, i])
  centro$lat[i] <- weighted.mean(kentropyx_RAD_coor$lat_wgs, qmatrix[, i])
}

norte <- which.max(centro$lat)

oeste_para_leste <- order(centro$long)

oeste_para_leste <- oeste_para_leste[oeste_para_leste != norte]

my.colors <- rep(NA, bestK)

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

names(my.colors) <- colnames(qmatrix)

nomes_grupos <- rep(NA, bestK)

nomes_grupos[norte] <- "Norte do Amazonas"

nomes_grupos[oeste_para_leste] <- c("Madeira-Tapajós", "Tapajós-Xingu", "Tocantins-Araguaia", "Leste do Tocantins", "Mata Atlântica")

names(nomes_grupos) <- colnames(qmatrix)

data.frame(cor = my.colors, grupo = nomes_grupos)

# Tabela com a posição e a ancestralidade de cada indivíduo.
individuos <- data.frame(Sample_ID_full = rownames(qmatrix), long_wgs = kentropyx_RAD_coor$long_wgs, lat_wgs = kentropyx_RAD_coor$lat_wgs, qmatrix)

# Um nome para cada ponto de coleta (a mesma longitude e a mesma latitude).
individuos$ponto <- paste(individuos$long_wgs, individuos$lat_wgs)

# Quantos indivíduos há em cada ponto, e qual é a ordem de cada indivíduo dentro do seu ponto (1, 2, 3...).
individuos$n_no_ponto <- ave(rep(1, nrow(individuos)), individuos$ponto, FUN = sum)

individuos$ordem_no_ponto <- ave(rep(1, nrow(individuos)), individuos$ponto, FUN = cumsum)

table(individuos$n_no_ponto)

# Os indivíduos de um mesmo ponto são distribuídos em círculo: o ângulo divide a volta completa pelo número de indivíduos.
angulo <- 2 * pi * individuos$ordem_no_ponto / individuos$n_no_ponto

# Raio do círculo, em graus. Quem está sozinho no ponto não sai do lugar.
raio <- ifelse(individuos$n_no_ponto > 1, 0.8, 0)

individuos$long_mapa <- individuos$long_wgs + raio * cos(angulo)

individuos$lat_mapa <- individuos$lat_wgs + raio * sin(angulo)

head(individuos[, c("Sample_ID_full", "long_wgs", "lat_wgs", "n_no_ponto", "long_mapa", "lat_mapa")])

#+ fig.width=7, fig.height=5.5
# Conferir o espalhamento: em cinza a posição real, em laranja a posição no mapa.
plot(st_geometry(paises), border = "grey40", xlim = xlim_mapa, ylim = ylim_mapa, axes = TRUE, main = "Posição real e posição no mapa")

points(individuos$long_mapa, individuos$lat_mapa, pch = 21, bg = "darkorange", cex = 0.9)

points(individuos$long_wgs, individuos$lat_wgs, pch = 3, col = "grey20", cex = 0.6)

#' # O mapa
#'
#' As camadas são desenhadas na ordem em que aparecem no código, de baixo para cima: relevo, vegetação (semitransparente, para o relevo aparecer por baixo), limites, água e, por cima de tudo, as pizzas.

#+ fig.width=10, fig.height=7.2
mapa_elaborado <- ggplot() +
  annotation_raster(imagem_sombra, xmin = limites_sombra[1], xmax = limites_sombra[2], ymin = limites_sombra[3], ymax = limites_sombra[4]) +
  geom_sf(data = floresta, fill = "#8dbb7f", colour = NA, alpha = 0.6) +
  geom_sf(data = aberto, fill = "#e9d79c", colour = NA, alpha = 0.6) +
  geom_sf(data = biomas, fill = NA, colour = "#7a5a2e", linewidth = 0.35) +
  geom_sf(data = estados, fill = NA, colour = "white", linewidth = 0.25) +
  geom_sf(data = paises, fill = NA, colour = "grey25", linewidth = 0.35) +
  geom_sf(data = rios, aes(linewidth = espessura), colour = "#3f7fb5", lineend = "round") +
  scale_linewidth_identity() +
  geom_sf(data = lagos, fill = "#cfe0ea", colour = "#3f7fb5", linewidth = 0.15) +
  geom_text(data = rotulos_biomas, aes(x = x, y = y, label = rotulo), colour = "#5c4522", size = 3, fontface = "bold", lineheight = 0.9) +
  geom_segment(data = individuos[individuos$n_no_ponto > 1, ], aes(x = long_wgs, y = lat_wgs, xend = long_mapa, yend = lat_mapa), colour = "grey15", linewidth = 0.25) +
  geom_point(data = individuos[individuos$n_no_ponto > 1, ], aes(x = long_wgs, y = lat_wgs), colour = "grey15", size = 0.6) +
  geom_scatterpie(data = individuos, aes(x = long_mapa, y = lat_mapa, group = Sample_ID_full, r = 0.38), cols = colnames(qmatrix), colour = "grey15", linewidth = 0.15) +
  scale_fill_manual(values = my.colors, labels = nomes_grupos, name = "Grupo genético") +
  annotation_scale(location = "br", width_hint = 0.2) +
  annotation_north_arrow(location = "tr", height = unit(1, "cm"), width = unit(0.8, "cm"), style = north_arrow_minimal()) +
  coord_sf(xlim = xlim_mapa, ylim = ylim_mapa, expand = FALSE) +
  labs(x = NULL, y = NULL, title = expression(paste("Ancestralidade de cada indivíduo de ", italic("Kentropyx calcarata"), " (K = 6)")), caption = "Verde: florestas úmidas. Amarelo: formações abertas e secas. Linha marrom: biomas do Brasil. Linha branca: estados.") +
  theme_classic() +
  theme(panel.background = element_rect(fill = "#dfe9ee"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

mapa_elaborado

# Gravar duas cópias: uma nos outputs e uma na pasta de figuras dos roteiros, que é a que aparece no roteiro 1.
out_dir <- file.path("outputs", "alt_mapa_base")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

ggsave(file.path(out_dir, "mapa_elaborado.png"), mapa_elaborado, width = 10, height = 7.2, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_elaborado.png"), "\n", sep = "")

ggsave(file.path("roteiros", "figuras", "mapa_elaborado.png"), mapa_elaborado, width = 10, height = 7.2, dpi = 150)

cat("Salvo em: ", file.path("roteiros", "figuras", "mapa_elaborado.png"), "\n", sep = "")

#' Cada pizza é um indivíduo. Onde há várias pizzas em círculo, os indivíduos foram coletados no mesmo ponto: o ponto preto no centro é o lugar verdadeiro, e as linhas ligam cada pizza a ele.
#'
#' [Voltar ao roteiro 1](01_estrutura_genetica.html)
