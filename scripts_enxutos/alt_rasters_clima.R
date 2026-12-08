# Alternativa: preparar os rasters de clima
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

library(terra)   # rasters
library(sf)      # dados vetoriais (pontos, linhas, polígonos)

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# -----------------------------------------------------------------------
# O que há na pasta de clima
# -----------------------------------------------------------------------

list.files(file.path("dados", "clima"))

# O clima de hoje: 19 variáveis bioclimáticas e uma camada de vegetação (NDVI), que não é usada no tutorial.
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

clima

names(clima)

# O clima do futuro: as quatro variáveis usadas nos roteiros, em dois cenários, para 2071 a 2100.
futuro_ssp370 <- rast(file.path("dados", "clima", "bioclim_2071_2100_ssp370.tif"))

futuro_ssp585 <- rast(file.path("dados", "clima", "bioclim_2071_2100_ssp585.tif"))

futuro_ssp585

# Os três arquivos têm a mesma grade.
compareGeom(clima, futuro_ssp370)

compareGeom(clima, futuro_ssp585)

# As quatro variáveis do tutorial (colunas) nos três tempos (linhas). Em cada coluna, a escala de cores é a mesma.
paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

variaveis <- c("bio_4", "bio_5", "bio_15", "bio_18")

tempos <- list("1981-2010" = clima[[variaveis]], "2071-2100, SSP3-7.0" = futuro_ssp370, "2071-2100, SSP5-8.5" = futuro_ssp585)

par(mfrow = c(3, 4))

for (tempo in names(tempos)) {
  for (v in variaveis) {
    limites <- range(c(minmax(clima[[v]]), minmax(futuro_ssp585[[v]])))
    plot(tempos[[tempo]][[v]], range = limites, col = hcl.colors(100, "viridis"), main = paste0(v, ", ", tempo), cex.main = 0.85, axes = FALSE, mar = c(1, 1, 2.5, 4))
    plot(st_geometry(paises), border = "grey20", lwd = 0.3, add = TRUE)
  }
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# Do mundo à área de estudo: cortar e mascarar
# -----------------------------------------------------------------------

mundo <- rast(file.path("dados", "clima", "exemplo_chelsa_bio04_mundo.tif"))

mundo

# A área de estudo do tutorial, em graus: longitude mínima e máxima, latitude mínima e máxima.
area <- ext(-82, -32, -22, 14)

plot(mundo, main = "bio_4 (sazonalidade da temperatura) no mundo, com a área de estudo em vermelho", cex.main = 0.95)

lines(area, col = "red", lwd = 2)

# crop() corta o raster no retângulo.
recorte <- crop(mundo, area)

recorte

# mask() não muda o tamanho do raster: apaga (deixa sem valor) as células que ficam fora de um polígono. Aqui, o polígono é o Brasil.
paises_graus <- vect(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE))

brasil <- paises_graus[paises_graus$name_pt == "Brasil", ]

mascarado <- mask(recorte, brasil)

par(mfrow = c(1, 2))

plot(recorte, main = "crop: fica o retângulo", cex.main = 0.95)

lines(paises_graus, col = "grey30", lwd = 0.5)

plot(mascarado, main = "mask: fica só o que está dentro do polígono", cex.main = 0.95)

lines(paises_graus, col = "grey30", lwd = 0.5)

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# Do recorte à grade do tutorial
# -----------------------------------------------------------------------

# O recorte de exemplo: bio_4 de 1981 a 2010, como vem do CHELSA.
exemplo <- rast(file.path("dados", "clima", "exemplo_chelsa_bio04_1981_2010.tif"))

exemplo

# O raster do tutorial serve de molde: é para a grade dele que o recorte vai.
molde <- clima[["bio_4"]]

plot(exemplo, main = "bio_4 no CHELSA: graus, células de 1 km", cex.main = 0.95)

# As divisas dos estados e os rios principais, para localizar o recorte.
estados <- vect(st_read(file.path("dados", "mapa_base", "estados.gpkg"), quiet = TRUE))

rios <- vect(st_read(file.path("dados", "mapa_base", "rios.gpkg"), quiet = TRUE))

lines(rios, col = "steelblue", lwd = 0.8)

lines(estados, col = "grey20", lwd = 1)

# project() leva o raster para a projeção, a extensão e o tamanho de célula do molde. Como cada célula nova cobre centenas de células originais, method = "average" faz a célula nova receber a média delas.
exemplo_grade <- project(exemplo, molde, method = "average")

exemplo_grade

# O resultado tem a extensão inteira do molde, quase toda vazia. trim() tira as bordas vazias, só para o mapa.
exemplo_grade <- trim(exemplo_grade)

# O mesmo pedaço no raster do tutorial, para comparar.
molde_recorte <- crop(molde, exemplo_grade)

par(mfrow = c(1, 2))

plot(exemplo_grade, main = "O recorte, levado para a grade do tutorial", cex.main = 0.95)

lines(project(estados, crs(molde)), col = "grey20", lwd = 1)

plot(molde_recorte, main = "O raster do tutorial, no mesmo lugar", cex.main = 0.95)

lines(project(estados, crs(molde)), col = "grey20", lwd = 1)

par(mfrow = c(1, 1))

# Os dois têm de ser quase iguais, célula a célula.
comparacao <- na.omit(cbind(recorte = values(exemplo_grade)[, 1], tutorial = values(molde_recorte)[, 1]))

nrow(comparacao)

round(cor(comparacao[, "recorte"], comparacao[, "tutorial"]), 4)

summary(comparacao[, "recorte"] - comparacao[, "tutorial"])

plot(comparacao[, "tutorial"], comparacao[, "recorte"], pch = 16, cex = 0.5, col = "grey30", xlab = "bio_4 no raster do tutorial", ylab = "bio_4 do recorte, na grade do tutorial")

abline(0, 1, col = "red")

exemplo_grade <- mask(exemplo_grade, molde_recorte)

