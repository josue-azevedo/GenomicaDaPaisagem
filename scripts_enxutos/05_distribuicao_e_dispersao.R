# 5. Distribuição dos genótipos e dispersão
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages("maxnet")
library(terra)     # rasters e vetores
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(maxnet)    # modelo de distribuição (Maxent)

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta com o que o roteiro 3 gravou, e pasta para o que este roteiro vai gravar.
dir_roteiro3 <- file.path("outputs", "03_genotipos_adaptados_ao_clima")

out_dir <- file.path("outputs", "05_distribuicao_e_dispersao")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# O que vem do roteiro 3
# -----------------------------------------------------------------------

# As populações amostradas. A coluna kmeans_2 é o genótipo adaptado ao clima (1 ou 2).
populacoes <- read.csv(file.path(dir_roteiro3, "populacoes_kmeans.csv"))

dim(populacoes)

head(populacoes[, c("loc_id", "long", "lat", "kmeans_2")])

table(populacoes$kmeans_2)

# O índice adaptativo do presente: dois eixos (RDA1 e RDA2), um valor por célula do mapa.
indice <- rast(file.path(dir_roteiro3, "indice_adaptativo_presente.tif"))

indice

# A área de ocorrência.
area_ocorrencia <- vect(file.path(dir_roteiro3, "area_ocorrencia.gpkg"))

# O clima de hoje. Ficamos com as quatro variáveis escolhidas no roteiro 2.
selected_bio_var <- c("bio_4", "bio_5", "bio_15", "bio_18")

clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))[[selected_bio_var]]

clima

# Os países, só para dar contexto aos mapas.
paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

# As cores dos dois genótipos, as mesmas dos roteiros 3 e 4.
cores_grupos <- c("#377eb8", "#4daf4a")

plot(indice[["RDA1"]], col = viridisLite::magma(100), main = "Índice adaptativo (RDA1) e populações amostradas", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(populacoes$long, populacoes$lat, pch = 21, bg = cores_grupos[populacoes$kmeans_2], col = "white", cex = 1.3)

# -----------------------------------------------------------------------
# Os registros de ocorrência
# -----------------------------------------------------------------------

# Registros conhecidos de Kentropyx calcarata, os mesmos dos roteiros 1 e 3.
registros <- read.csv2(file.path("dados", "kentropyx", "registros_ocorrencia_Kentropyx.csv"))

registros <- registros[grepl("calcarata", registros$Species), ]

nrow(registros)

# Passar os registros para pontos, na projeção do raster.
registros_pts <- project(vect(registros, geom = c("Longitude", "Latitude"), crs = "EPSG:4326"), crs(clima))

# Ficar só com os registros dentro da área de ocorrência.
registros_pts <- registros_pts[area_ocorrencia]

length(registros_pts)

# Vários registros caem na mesma célula do raster. Para o modelo, cada célula conta uma vez só.
celulas_registros <- unique(cellFromXY(clima, crds(registros_pts)))

# Tirar as células sem valor de clima (registros na borda do mapa, sobre a água).
celulas_registros <- celulas_registros[!is.na(clima[["bio_4"]][celulas_registros][, 1])]

length(celulas_registros)

# -----------------------------------------------------------------------
# A que genótipo pertence cada registro
# -----------------------------------------------------------------------

# O índice adaptativo no lugar de cada população amostrada.
indice_populacoes <- indice[cellFromXY(indice, as.matrix(populacoes[, c("long", "lat")]))]

head(indice_populacoes)

# O intervalo (mínimo e máximo) do índice nas populações de cada genótipo, nos dois eixos.
intervalos <- list()

for (genotipo in 1:2) {
  intervalos[[genotipo]] <- apply(indice_populacoes[populacoes$kmeans_2 == genotipo, ], 2, range)
}

intervalos

# O índice adaptativo nas células com registro.
indice_registros <- indice[celulas_registros]

# Filtro 1: a distância de cada célula com registro até cada população amostrada, e o genótipo da mais próxima.
distancias <- as.matrix(distance(vect(xyFromCell(clima, celulas_registros), crs = crs(clima)), vect(as.matrix(populacoes[, c("long", "lat")]), crs = crs(clima))))

genotipo_vizinho <- populacoes$kmeans_2[apply(distancias, 1, which.min)]

table(genotipo_vizinho)

# Filtro 2: o índice do registro está dentro do intervalo do genótipo do vizinho? A função responde TRUE ou FALSE para cada linha.
dentro_do_intervalo <- function(tabela, genotipo) {
  tabela$RDA1 >= intervalos[[genotipo]][1, "RDA1"] & tabela$RDA1 <= intervalos[[genotipo]][2, "RDA1"] & tabela$RDA2 >= intervalos[[genotipo]][1, "RDA2"] & tabela$RDA2 <= intervalos[[genotipo]][2, "RDA2"]
}

passa_no_clima <- ifelse(genotipo_vizinho == 1, dentro_do_intervalo(indice_registros, 1), dentro_do_intervalo(indice_registros, 2))

# O genótipo de cada registro. Os que não passam no filtro do clima ficam com NA e são descartados.
genotipo_registros <- ifelse(passa_no_clima, genotipo_vizinho, NA)

table(genotipo_registros, useNA = "ifany")

# A moldura do mapa: a área de ocorrência, com 200 km de folga.
moldura <- ext(area_ocorrencia) + 200000

plot(area_ocorrencia, col = "grey92", border = NA, xlim = moldura[1:2], ylim = moldura[3:4], axes = FALSE, main = "Registros de ocorrência por genótipo", cex.main = 0.95)

plot(st_geometry(paises), border = "grey50", add = TRUE)

# Os registros descartados, como um xis cinza.
points(xyFromCell(clima, celulas_registros[is.na(genotipo_registros)]), pch = 4, col = "grey55", cex = 0.5)

points(xyFromCell(clima, celulas_registros[!is.na(genotipo_registros)]), pch = 21, bg = cores_grupos[genotipo_registros[!is.na(genotipo_registros)]], col = "grey20", cex = 0.6, lwd = 0.3)

# As populações amostradas, maiores e com contorno preto, na cor do genótipo medido nelas.
points(populacoes$long, populacoes$lat, pch = 21, bg = cores_grupos[populacoes$kmeans_2], col = "black", cex = 1.4, lwd = 1.2)

legend("topright", legend = c("Genótipo 1", "Genótipo 2", "Descartado"), pt.bg = c(cores_grupos, NA), col = c("grey20", "grey20", "grey55"), pch = c(21, 21, 4), pt.cex = 1.2, cex = 0.85, bg = "white", box.col = "grey70", inset = 0.02, xpd = NA)

# -----------------------------------------------------------------------
# Um modelo de distribuição por genótipo
# -----------------------------------------------------------------------

# A área de onde sai o fundo: a área de ocorrência com mais 500 km em volta. Assim o modelo também vê o clima de fora da distribuição, e aprende o que separa os lugares onde a espécie ocorre dos lugares onde ela não ocorre.
area_fundo <- buffer(area_ocorrencia, width = 500000)

clima_fundo <- mask(crop(clima, area_fundo), area_fundo)

# As células das populações genotipadas também entram como presenças do seu genótipo.
celulas_populacoes <- cellFromXY(clima, as.matrix(populacoes[, c("long", "lat")]))

# 10.000 células sorteadas dentro da área. O set.seed() faz o sorteio dar sempre o mesmo resultado.
set.seed(123)

celulas_fundo <- spatSample(clima_fundo, 10000, method = "random", na.rm = TRUE, cells = TRUE)$cell

# As células de clima_fundo têm outra numeração; passamos para a numeração do raster completo pelas coordenadas.
celulas_fundo <- cellFromXY(clima, xyFromCell(clima_fundo, celulas_fundo))

length(celulas_fundo)

# -----------------------------------------------------------------------
# Exemplo com o genótipo 1
# -----------------------------------------------------------------------

# As células de presença do genótipo 1: os registros atribuídos a ele e as suas populações genotipadas, sem repetir célula.
celulas_presenca <- unique(c(celulas_registros[which(genotipo_registros == 1)], celulas_populacoes[populacoes$kmeans_2 == 1]))

length(celulas_presenca)

# O fundo não pode incluir as células onde há presença.
celulas_fundo_modelo <- setdiff(celulas_fundo, celulas_presenca)

plot(clima_fundo[["bio_4"]], col = "grey92", legend = FALSE, axes = FALSE, main = "Presenças e fundo do genótipo 1")

plot(area_ocorrencia, border = "grey30", lwd = 0.8, add = TRUE)

points(xyFromCell(clima, celulas_fundo_modelo), pch = 20, col = adjustcolor("grey40", 0.3), cex = 0.3)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = cores_grupos[1], col = "white", cex = 0.9)

# O clima nas presenças e no fundo.
presencas <- clima[celulas_presenca]

fundo <- clima[celulas_fundo_modelo]

head(presencas)

# O maxnet recebe uma tabela só, com as presenças em cima e o fundo embaixo, e um vetor que diz quem é quem (1 = presença, 0 = fundo).
dados_modelo <- rbind(presencas, fundo)

presenca_ou_fundo <- c(rep(1, nrow(presencas)), rep(0, nrow(fundo)))

# O modelo. classes = "lq" pede só relações lineares e quadráticas com cada variável, que dão curvas simples.
modelo <- maxnet(presenca_ou_fundo, dados_modelo, f = maxnet.formula(presenca_ou_fundo, dados_modelo, classes = "lq"))

# As curvas de resposta: como a adequabilidade muda com cada variável.
plot(modelo, type = "cloglog")

# -----------------------------------------------------------------------
# Avaliação
# -----------------------------------------------------------------------

# Os blocos do tabuleiro: 10 por 10 células, numerados 1 e 2 de forma alternada.
tabuleiro <- function(celulas) {
  (floor(rowFromCell(clima, celulas) / 10) + floor(colFromCell(clima, celulas) / 10)) %% 2 + 1
}

# O mapa dos blocos. Cada célula da área do fundo recebe o número do seu conjunto de blocos (1 ou 2), e as presenças do genótipo 1 entram por cima.
celulas_area <- cellFromXY(clima, xyFromCell(clima_fundo, which(!is.na(values(clima_fundo[["bio_4"]])))))

mapa_blocos <- rast(clima[["bio_4"]], vals = NA)

mapa_blocos[celulas_area] <- tabuleiro(celulas_area)

plot(crop(mapa_blocos, area_fundo), col = c("grey88", "grey68"), legend = FALSE, axes = FALSE, main = "Os dois conjuntos de blocos da avaliação")

plot(area_ocorrencia, border = "grey30", lwd = 0.8, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = c("white", "black")[tabuleiro(celulas_presenca)], col = "grey20", cex = 0.9)

# As duas medidas. Recebem a adequabilidade prevista nas presenças e no fundo do teste.
calcular_auc <- function(pred_presencas, pred_fundo) {
  n1 <- length(pred_presencas)
  (sum(rank(c(pred_presencas, pred_fundo))[1:n1]) - n1 * (n1 + 1) / 2) / (n1 * length(pred_fundo))
}

calcular_tss <- function(pred_presencas, pred_fundo) {
  cortes <- quantile(c(pred_presencas, pred_fundo), seq(0.01, 0.99, 0.01))
  max(sapply(cortes, function(corte) mean(pred_presencas >= corte) + mean(pred_fundo < corte) - 1))
}

# Função que faz o teste completo: ajusta sem um bloco, testa nele, e devolve a média das duas rodadas.
avaliar_modelo <- function(celulas_presenca, celulas_fundo_modelo) {

  bloco <- c(tabuleiro(celulas_presenca), tabuleiro(celulas_fundo_modelo))

  dados <- rbind(clima[celulas_presenca], clima[celulas_fundo_modelo])

  resposta <- c(rep(1, length(celulas_presenca)), rep(0, length(celulas_fundo_modelo)))

  medidas <- data.frame()

  for (b in 1:2) {

    treino <- bloco != b

    modelo_treino <- maxnet(resposta[treino], dados[treino, ], f = maxnet.formula(resposta[treino], dados[treino, ], classes = "lq"))

    previsto <- as.numeric(predict(modelo_treino, dados[!treino, ], type = "cloglog"))

    medidas <- rbind(medidas, data.frame(AUC = calcular_auc(previsto[resposta[!treino] == 1], previsto[resposta[!treino] == 0]), TSS = calcular_tss(previsto[resposta[!treino] == 1], previsto[resposta[!treino] == 0])))
  }

  round(colMeans(medidas), 2)
}

avaliar_modelo(celulas_presenca, celulas_fundo_modelo)

# -----------------------------------------------------------------------
# Do mapa de adequabilidade ao mapa de presença
# -----------------------------------------------------------------------

# O modelo aplicado ao mapa do clima de hoje, dentro da área de ocorrência.
adequabilidade <- mask(predict(clima, modelo, type = "cloglog", na.rm = TRUE), area_ocorrencia)

plot(adequabilidade, col = viridisLite::viridis(100), range = c(0, 1), main = "Adequabilidade para o genótipo 1, clima de hoje", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 20, cex = 0.4)

limiar_exemplo <- min(predict(modelo, clima[celulas_populacoes[populacoes$kmeans_2 == 1]], type = "cloglog"))

limiar_exemplo

# A função que faz o mapa de presença (1) e ausência (0).
binarizar <- function(mapa, limiar, celulas_presenca, distancia_km = 100) {

  # 1 onde a adequabilidade passa do limiar; NA no resto.
  adequado <- ifel(mapa >= limiar, 1, NA)

  # patches() dá um número a cada mancha contínua de células adequadas.
  manchas <- patches(adequado, directions = 8)

  # Um círculo de 100 km em volta de cada presença, e os números das manchas que tocam algum círculo.
  entorno <- buffer(vect(xyFromCell(mapa, celulas_presenca), crs = crs(mapa)), width = distancia_km * 1000)

  manchas_com_presenca <- unique(na.omit(extract(manchas, entorno, ID = FALSE)[[1]]))

  # 1 nas manchas que ficam; 0 em todo o resto.
  (manchas %in% manchas_com_presenca) * 1
}

presenca_hoje <- binarizar(adequabilidade, limiar_exemplo, celulas_presenca)

par(mfrow = c(1, 2))

plot(mask(subst((adequabilidade >= limiar_exemplo) * 1, NA, 0), area_ocorrencia), col = c("grey90", cores_grupos[1]), legend = FALSE, axes = FALSE, main = "Só o limiar", mar = c(1, 1, 2.5, 1))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = "white", cex = 0.5)

plot(mask(presenca_hoje, area_ocorrencia), col = c("grey90", cores_grupos[1]), legend = FALSE, axes = FALSE, main = "Limiar + manchas ligadas às presenças", mar = c(1, 1, 2.5, 1))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = "white", cex = 0.5)

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# Os dois genótipos, hoje e no futuro
# -----------------------------------------------------------------------

cenarios <- c("ssp370", "ssp585")

titulos_cenarios <- c(ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5")

periodos <- c("2011_2040", "2041_2070", "2071_2100")

# O clima do futuro: para cada cenário, uma lista com um raster por período.
clima_futuro <- list()

for (cenario in cenarios) {

  clima_futuro[[cenario]] <- list()

  for (periodo in periodos) {
    clima_futuro[[cenario]][[periodo]] <- rast(file.path("dados", "clima", paste0("bioclim_", periodo, "_", cenario, ".tif")))[[selected_bio_var]]
  }
}

# Listas para guardar o que sai de cada genótipo.
presencas_genotipo <- list()

modelos <- list()

limiares <- c()

TAB_avaliacao <- data.frame()

adequabilidade_hoje <- list()

presenca_hoje <- list()

adequabilidade_futura <- list()

for (genotipo in 1:2) {

  celulas_presenca <- unique(c(celulas_registros[which(genotipo_registros == genotipo)], celulas_populacoes[populacoes$kmeans_2 == genotipo]))

  celulas_fundo_modelo <- setdiff(celulas_fundo, celulas_presenca)

  presencas_genotipo[[genotipo]] <- celulas_presenca

  presencas <- clima[celulas_presenca]

  dados_modelo <- rbind(presencas, clima[celulas_fundo_modelo])

  presenca_ou_fundo <- c(rep(1, nrow(presencas)), rep(0, length(celulas_fundo_modelo)))

  modelos[[genotipo]] <- maxnet(presenca_ou_fundo, dados_modelo, f = maxnet.formula(presenca_ou_fundo, dados_modelo, classes = "lq"))

  limiares[genotipo] <- min(predict(modelos[[genotipo]], clima[celulas_populacoes[populacoes$kmeans_2 == genotipo]], type = "cloglog"))

  TAB_avaliacao <- rbind(TAB_avaliacao, data.frame(genotipo = genotipo, presencas = length(celulas_presenca), t(avaliar_modelo(celulas_presenca, celulas_fundo_modelo)), limiar = round(limiares[genotipo], 2)))

  # Hoje: a adequabilidade e o mapa de presença.
  adequabilidade_hoje[[genotipo]] <- mask(predict(clima, modelos[[genotipo]], type = "cloglog", na.rm = TRUE), area_ocorrencia)

  presenca_hoje[[genotipo]] <- binarizar(adequabilidade_hoje[[genotipo]], limiares[genotipo], celulas_presenca)

  # Futuro: para cada cenário, um raster de adequabilidade com três camadas, uma por período.
  for (cenario in cenarios) {

    camadas <- list()

    for (periodo in periodos) {
      camadas[[periodo]] <- mask(predict(clima_futuro[[cenario]][[periodo]], modelos[[genotipo]], type = "cloglog", na.rm = TRUE), area_ocorrencia)
    }

    adequabilidade_futura[[paste0("genotipo", genotipo, "_", cenario)]] <- rast(camadas)
  }
}

TAB_avaliacao

par(mfrow = c(2, 4))

for (genotipo in 1:2) {

  plot(adequabilidade_hoje[[genotipo]], col = viridisLite::viridis(100), range = c(0, 1), main = paste0("Genótipo ", genotipo, ": hoje"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

  plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

  for (periodo in periodos) {

    plot(adequabilidade_futura[[paste0("genotipo", genotipo, "_ssp585")]][[periodo]], col = viridisLite::viridis(100), range = c(0, 1), main = paste0("Genótipo ", genotipo, ": ", sub("_", "-", periodo)), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

    plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)
  }
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# Dispersão
# -----------------------------------------------------------------------

# A função da simulação. Recebe: o raster das células ocupadas no início (1 ou 0); um raster com uma camada por período, com 1 onde o clima é adequado; e, se houver, um raster de barreiras com as mesmas camadas (1 = barreira). Devolve um raster com a história de cada célula.
simular_dispersao <- function(ocupado, adequado, barreira = NULL, anos_por_periodo = 30, chance_por_ano = 0.06) {

  # Quem estava ocupado no início, para comparar no fim.
  ocupado_no_inicio <- ocupado

  # Os quatro vizinhos de cada célula: acima, abaixo e dos lados.
  vizinhos <- matrix(c(0, 1, 0, 1, 0, 1, 0, 1, 0), nrow = 3)

  for (periodo in 1:nlyr(adequado)) {

    # Onde dá para viver neste período: clima adequado e sem barreira.
    habitavel <- adequado[[periodo]] == 1

    if (!is.null(barreira)) {
      habitavel <- habitavel & barreira[[periodo]] != 1
    }

    # Regra 1: o clima mudou, e as células ocupadas que não são mais habitáveis são perdidas.
    ocupado <- ocupado * habitavel

    for (ano in 1:anos_por_periodo) {

      # Quantos vizinhos ocupados cada célula tem.
      n_vizinhos <- focal(ocupado, w = vizinhos, fun = "sum", na.rm = TRUE)

      # Regra 2: a chance de a célula ser colonizada por pelo menos um dos vizinhos ocupados.
      chance <- 1 - (1 - chance_por_ano)^n_vizinhos

      # Um sorteio por célula. A célula é colonizada se o número sorteado for menor que a chance, e se ela for habitável.
      sorteio <- rast(ocupado, vals = runif(ncell(ocupado)))

      ocupado <- ((ocupado == 1) | (sorteio < chance & habitavel)) * 1
    }
  }

  # A história de cada célula: 0 = nunca ocupada, 1 = perdida, 2 = mantida, 3 = colonizada.
  historia <- ocupado_no_inicio * (1 - ocupado) * 1 + ocupado_no_inicio * ocupado * 2 + (1 - ocupado_no_inicio) * ocupado * 3

  historia
}

# -----------------------------------------------------------------------
# A floresta como barreira
# -----------------------------------------------------------------------

# A fração de floresta de cada célula (0 a 1): um raster por cenário, com quatro camadas (hoje e os três períodos).
floresta <- list()

for (cenario in cenarios) {
  floresta[[cenario]] <- rast(file.path("dados", "cobertura_da_terra", paste0("fracao_floresta_", cenario, ".tif")))
}

floresta[["ssp585"]]

par(mfrow = c(1, 2))

plot(mask(floresta[["ssp585"]][["atual"]], area_ocorrencia), col = rev(terrain.colors(50)), range = c(0, 1), main = "Fração de floresta hoje", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

plot(mask(floresta[["ssp585"]][["p2071_2100"]], area_ocorrencia), col = rev(terrain.colors(50)), range = c(0, 1), main = "Fração de floresta em 2100 (SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

par(mfrow = c(1, 1))

# A célula com menos da metade coberta por floresta é barreira.
floresta_minima <- 0.5

# As barreiras de cada cenário: 1 onde a célula é barreira, 0 onde não é. As células sem dado (mar) também são barreira.
barreiras <- list()

for (cenario in cenarios) {
  barreiras[[cenario]] <- subst((floresta[[cenario]] < floresta_minima) * 1, NA, 1)
}

# A proporção da área de ocorrência que é barreira em cada camada, no cenário SSP5-8.5.
round(global(mask(barreiras[["ssp585"]], area_ocorrencia), "mean", na.rm = TRUE), 2)

# -----------------------------------------------------------------------
# Exemplo com o genótipo 1, SSP5-8.5
# -----------------------------------------------------------------------

# As células ocupadas no início: o mapa de presença de hoje do genótipo 1.
ocupado_hoje <- presenca_hoje[[1]]

# Onde o clima é adequado em cada período.
adequado_futuro <- subst((adequabilidade_futura[["genotipo1_ssp585"]] >= limiares[1]) * 1, NA, 0)

# Hoje, o genótipo só ocupa as células com floresta (a primeira camada das barreiras é a de hoje).
ocupado_hoje <- ocupado_hoje * (barreiras[["ssp585"]][["atual"]] != 1)

# As barreiras dos três períodos.
barreira_exemplo <- barreiras[["ssp585"]][[2:4]]

# A simulação tem sorteios, e o set.seed() faz o resultado ser sempre o mesmo.
set.seed(123)

historia <- simular_dispersao(ocupado_hoje, adequado_futuro, barreira = barreira_exemplo)

# Quantas células em cada classe: 0 = nunca ocupada, 1 = perdida, 2 = mantida, 3 = colonizada.
table(values(historia))

# Função que desenha o mapa da história das células, com as cores usadas no artigo: vermelho para o que se perde, azul para o que se mantém e amarelo para o que é colonizado.
mapa_dispersao <- function(historia, titulo, celulas_presenca) {

  levels(historia) <- data.frame(id = 0:3, classe = c("nunca ocupada", "perdida", "mantida", "colonizada"))

  coltab(historia) <- data.frame(value = 0:3, col = c("grey92", "#b2182b", "#4575b4", "#fee090"))

  plot(historia, main = titulo, cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 7))

  plot(st_geometry(paises), border = "#969696", lwd = 0.5, add = TRUE)

  points(xyFromCell(clima, celulas_presenca), pch = 21, bg = "#35978f", col = "black", cex = 0.5, lwd = 0.3)
}

mapa_dispersao(mask(historia, area_ocorrencia), "Genótipo 1 em 2071-2100 (SSP5-8.5)", presencas_genotipo[[1]])

# -----------------------------------------------------------------------
# Os dois genótipos e os dois cenários
# -----------------------------------------------------------------------

resultados <- list()

TAB_dispersao <- data.frame()

area_celula <- prod(res(clima)) / 1e6

set.seed(123)

for (genotipo in 1:2) {
  for (cenario in cenarios) {

    nome <- paste0("genotipo", genotipo, "_", cenario)

    ocupado_hoje <- presenca_hoje[[genotipo]]

    adequado_futuro <- subst((adequabilidade_futura[[nome]] >= limiares[genotipo]) * 1, NA, 0)

    ocupado_hoje <- ocupado_hoje * (barreiras[[cenario]][["atual"]] != 1)

    resultados[[nome]] <- mask(simular_dispersao(ocupado_hoje, adequado_futuro, barreira = barreiras[[cenario]][[2:4]]), area_ocorrencia)

    # Quantas células em cada classe.
    contagem <- table(factor(values(resultados[[nome]]), levels = 0:3))

    TAB_dispersao <- rbind(TAB_dispersao, data.frame(genotipo = genotipo, cenario = cenario, hoje = sum(contagem[c("1", "2")]), perdida = contagem[["1"]], mantida = contagem[["2"]], colonizada = contagem[["3"]]))
  }
}

# De células para milhões de km2.
TAB_dispersao[, 3:6] <- round(TAB_dispersao[, 3:6] * area_celula / 1e6, 2)

# A mudança líquida, em porcentagem da área de hoje.
TAB_dispersao$mudanca_percentual <- round(100 * (TAB_dispersao$colonizada - TAB_dispersao$perdida) / TAB_dispersao$hoje)

TAB_dispersao

par(mfrow = c(2, 2))

for (nome in names(resultados)) {

  mapa_dispersao(resultados[[nome]], paste0("Genótipo ", substr(nome, 9, 9), ": 2071-2100, ", titulos_cenarios[sub(".*_", "", nome)]), presencas_genotipo[[as.numeric(substr(nome, 9, 9))]])
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# Resgate evolutivo
# -----------------------------------------------------------------------

# Para cada cenário e cada genótipo: a área perdida por ele que está ocupada pelo outro em 2071-2100.
resgates <- list()

TAB_resgate <- data.frame()

for (cenario in cenarios) {
  for (genotipo in 1:2) {

    outro <- 3 - genotipo

    historia_dele <- resultados[[paste0("genotipo", genotipo, "_", cenario)]]

    historia_do_outro <- resultados[[paste0("genotipo", outro, "_", cenario)]]

    # 1 = mantida ou colonizada pelo próprio genótipo; 2 = perdida e sem resgate; 3 = perdida, mas ocupada pelo outro (resgate); 0 = o resto.
    resgate <- (historia_dele >= 2) * 1 + (historia_dele == 1 & historia_do_outro < 2) * 2 + (historia_dele == 1 & historia_do_outro >= 2) * 3

    resgates[[paste0("genotipo", genotipo, "_", cenario)]] <- resgate

    contagem <- table(factor(values(resgate), levels = 0:3))

    TAB_resgate <- rbind(TAB_resgate, data.frame(genotipo = genotipo, cenario = cenario, perdida = contagem[["2"]] + contagem[["3"]], resgatada = contagem[["3"]]))
  }
}

TAB_resgate[, 3:4] <- round(TAB_resgate[, 3:4] * area_celula / 1e6, 2)

TAB_resgate$resgate_percentual <- round(100 * TAB_resgate$resgatada / TAB_resgate$perdida)

TAB_resgate

# O mapa do resgate, com as cores do artigo: azul-escuro para onde o genótipo está em 2071-2100, vermelho para o que ele perde sem resgate e roxo para o que é resgatado pelo outro genótipo.
mapa_resgate <- function(resgate, titulo) {

  levels(resgate) <- data.frame(id = 0:3, classe = c("fora", "presente no futuro", "perdida", "resgatada pelo outro"))

  coltab(resgate) <- data.frame(value = 0:3, col = c("grey92", "#053061", "#b2182b", "#8073ac"))

  plot(resgate, main = titulo, cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 8))

  plot(st_geometry(paises), border = "#969696", lwd = 0.5, add = TRUE)
}

par(mfrow = c(2, 2))

for (nome in names(resgates)) {

  mapa_resgate(resgates[[nome]], paste0("Genótipo ", substr(nome, 9, 9), ": 2071-2100, ", titulos_cenarios[sub(".*_", "", nome)]))
}

par(mfrow = c(1, 1))

# -----------------------------------------------------------------------
# O que foi gravado
# -----------------------------------------------------------------------

# A adequabilidade de hoje (duas camadas, uma por genótipo) e a do futuro (um arquivo por genótipo e cenário, com três camadas).
writeRaster(rast(adequabilidade_hoje), file.path(out_dir, "adequabilidade_hoje.tif"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "adequabilidade_hoje.tif"), "\n", sep = "")

for (nome in names(adequabilidade_futura)) {

  writeRaster(adequabilidade_futura[[nome]], file.path(out_dir, paste0("adequabilidade_", nome, ".tif")), overwrite = TRUE)

  cat("Salvo em: ", file.path(out_dir, paste0("adequabilidade_", nome, ".tif")), "\n", sep = "")
}

# O resultado das simulações e o do resgate, um arquivo com quatro camadas cada.
writeRaster(rast(resultados), file.path(out_dir, "dispersao_genotipos.tif"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "dispersao_genotipos.tif"), "\n", sep = "")

writeRaster(rast(resgates), file.path(out_dir, "resgate_evolutivo.tif"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "resgate_evolutivo.tif"), "\n", sep = "")

# As tabelas.
write.csv(TAB_avaliacao, file.path(out_dir, "avaliacao_modelos.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "avaliacao_modelos.csv"), "\n", sep = "")

write.csv(TAB_dispersao, file.path(out_dir, "areas_dispersao.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "areas_dispersao.csv"), "\n", sep = "")

write.csv(TAB_resgate, file.path(out_dir, "areas_resgate.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "areas_resgate.csv"), "\n", sep = "")

