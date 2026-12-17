#' ---
#' title: "5. Distribuição dos genótipos e dispersão"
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
#' **Roteiro em revisão.** O código roda do início ao fim, mas várias escolhas são provisórias e estão listadas [no fim do roteiro](#o-que-este-esboço-ainda-não-tem). Os números desta página não devem ser citados.
#' :::
#'
#' # Introdução
#'
#' O [roteiro 3](03_genotipos_adaptados_ao_clima.html) separou as populações (localidades) amostradas em dois genótipos adaptados ao clima, e o [roteiro 4](04_desajuste_genomico.html) mostrou que no futuro o clima que combina com cada composição genética tende a estar longe de onde ela está hoje. Neste roteiro iremos fazer a pergunta seguinte: onde cada genótipo encontra clima adequado hoje e no futuro, e se ele consegue chegar lá considerando possibilidades e restrições de dispersão?
#'
#' É o caminho seguido em [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860), em três passos:
#'
#' 1. Dizer a que genótipo pertence cada registro de ocorrência da espécie.
#' 2. Ajustar um modelo de distribuição para cada genótipo e projetá-lo para o clima futuro.
#' 3. Simular a dispersão: a partir de onde o genótipo está hoje, que parte da área adequada do futuro ele consegue ocupar.
#' 4. Medir o resgate evolutivo: quanto da área que um genótipo perde fica ocupada pelo outro.
#'
#' No artigo, os modelos são conjuntos de vários algoritmos, e a dispersão foi simulada com o pacote MigClim ([Engler et al. 2012](https://doi.org/10.1111/j.1600-0587.2012.07608.x)), com o desmatamento como barreira. Este roteiro é uma versão mais simples do mesmo caminho: um algoritmo só, o Maxent na versão do pacote maxnet ([Phillips et al. 2017](https://doi.org/10.1111/ecog.03049)), e uma simulação de dispersão escrita aqui mesmo, em poucas linhas. As diferenças para o artigo estão reunidas [perto do final do tutorial](#o-que-muda-em-relação-ao-artigo).
#'
#' # Antes de começar
#'
#' Este roteiro usa o que o roteiro 3 gravou. Rode-o antes.

# Instalação (rodar só uma vez): install.packages("maxnet")
library(terra)     # rasters e vetores
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(maxnet)    # modelo de distribuição (Maxent)

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE
# Pasta com o que o roteiro 3 gravou, e pasta para o que este roteiro vai gravar.
dir_roteiro3 <- file.path("outputs", "03_genotipos_adaptados_ao_clima")

out_dir <- file.path("outputs", "05_distribuicao_e_dispersao")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

#' # O que vem do roteiro 3
#'
#' Três arquivos: as populações (localidades) amostradas com o seu genótipo, o mapa do índice adaptativo e a área de ocorrência.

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

#+ fig.width=6.5, fig.height=5
plot(indice[["RDA1"]], col = viridisLite::magma(100), main = "Índice adaptativo (RDA1) e populações amostradas", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(populacoes$long, populacoes$lat, pch = 21, bg = cores_grupos[populacoes$kmeans_2], col = "white", cex = 1.3)

#' O mapa é o índice adaptativo do primeiro eixo, e os pontos são as populações (localidades) amostradas, em azul as do genótipo 1 e em verde as do genótipo 2.
#'
#' # Os registros de ocorrência
#'
#' Só 35 populações (localidades) foram genotipadas, mas a espécie tem centenas de registros de ocorrência. São eles que alimentam o modelo de distribuição.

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

#' Dos `r nrow(registros)` registros, sobram `r length(celulas_registros)` células do raster com pelo menos um registro. Cada célula tem `r round(res(clima)[1] / 1000, 1)` km de lado.
#'
#' # A que genótipo pertence cada registro
#'
#' Os registros de ocorrência da literatura não têm dados genéticos. Eles entram aqui, além das populações (localidades) com dados genômicos, para melhorar a previsão dos modelos de distribuição geográfica, que ficariam limitados com os poucos pontos que temos por genótipo. No artigo, um registro só entra no modelo de um genótipo se passar por dois filtros:
#'
#' 1. **Geografia.** O registro fica com o genótipo da população (localidade) genotipada mais próxima.
#' 2. **Clima.** O índice adaptativo previsto para o lugar do registro tem de estar dentro do intervalo observado nas populações (localidades) genotipadas daquele genótipo. Se não estiver, o registro é descartado.
#'
#' Assim, um registro só é usado quando a geografia e o clima apontam para o mesmo genótipo.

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

#+ fig.width=6.5, fig.height=5.4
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

#' Os pontos de tamanho menor são as células com registro de ocorrência da literatura, coloridas pelo genótipo atribuído, e os representados pelo x cinza são os registros descartados. Os pontos maiores são as populações (localidades) amostradas.
#'
#' Ficam `r sum(genotipo_registros == 1, na.rm = TRUE)` células do raster com registros de ocorrência para o genótipo 1 e `r sum(genotipo_registros == 2, na.rm = TRUE)` para o genótipo 2, e `r sum(is.na(genotipo_registros))` são descartadas. Os descartados se concentram onde a geografia e o clima discordam, como nas Guianas: lá as populações (localidades) genotipadas são do genótipo 2, mas o clima se parece com o do sudoeste da Amazônia.
#'
#' ::: {.em-construcao}
#' **A conferir.** No artigo há ainda um limite de distância: só entram registros dentro de um raio em volta das populações (localidades) genotipadas, e esse raio cresce até o ponto em que os dois genótipos se encostariam. Esse passo ainda não está aqui.
#' :::
#'
#' # Um modelo de distribuição por genótipo
#'
#' O Maxent compara o clima dos lugares onde há registro (as presenças) com o clima de uma amostra de lugares da área de estudo (o fundo, ou *background*). O background não é ausência, mas uma representação do clima disponível. O resultado é um mapa de adequabilidade, de 0 a 1.
#'
#' Em um trabalho para publicação, a configuração do Maxent pode ser escolhida ajustando várias opções (por exemplo, com o pacote ENMeval). Aqui usamos uma configuração só, simples, para o roteiro rodar rápido. No trabalho de Azevedo et al. (2024) utilizamos um ensemble de modelos pequenos para o genótipo com menor número de registros e um ensemble de vários algoritmos para os dois.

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

#' ## Exemplo com o genótipo 1
#'
#' Antes de repetir tudo para os dois genótipos, fazemos o modelo passo a passo para o genótipo 1, começando pelas células de presença e pelos pontos de fundo.

# As células de presença do genótipo 1: os registros atribuídos a ele e as suas populações genotipadas, sem repetir célula.
celulas_presenca <- unique(c(celulas_registros[which(genotipo_registros == 1)], celulas_populacoes[populacoes$kmeans_2 == 1]))

length(celulas_presenca)

# O fundo não pode incluir as células onde há presença.
celulas_fundo_modelo <- setdiff(celulas_fundo, celulas_presenca)

#+ fig.width=6.5, fig.height=5
plot(clima_fundo[["bio_4"]], col = "grey92", legend = FALSE, axes = FALSE, main = "Presenças e fundo do genótipo 1")

plot(area_ocorrencia, border = "grey30", lwd = 0.8, add = TRUE)

points(xyFromCell(clima, celulas_fundo_modelo), pch = 20, col = adjustcolor("grey40", 0.3), cex = 0.3)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = cores_grupos[1], col = "white", cex = 0.9)

#' Em azul, as presenças do genótipo 1. Em cinza, os pontos de fundo, sorteados na área de ocorrência (o contorno) e nos 500 km em volta dela. O modelo é ajustado com esse fundo largo, mas os mapas são feitos só dentro da área de ocorrência.

# O clima nas presenças e no fundo.
presencas <- clima[celulas_presenca]

fundo <- clima[celulas_fundo_modelo]

head(presencas)

# O maxnet recebe uma tabela só, com as presenças em cima e o fundo embaixo, e um vetor que diz quem é quem (1 = presença, 0 = fundo).
dados_modelo <- rbind(presencas, fundo)

presenca_ou_fundo <- c(rep(1, nrow(presencas)), rep(0, nrow(fundo)))

# O modelo. classes = "lq" pede só relações lineares e quadráticas com cada variável, que dão curvas simples.
modelo <- maxnet(presenca_ou_fundo, dados_modelo, f = maxnet.formula(presenca_ou_fundo, dados_modelo, classes = "lq"))

#+ fig.width=8, fig.height=6
# As curvas de resposta: como a adequabilidade muda com cada variável.
plot(modelo, type = "cloglog")

#' ### Avaliação
#'
#' Para avaliar o modelo, separamos o mapa em blocos, como um tabuleiro de xadrez. O modelo é ajustado só com os dados dos blocos de uma cor e testado nos blocos da outra, e depois o contrário. Duas medidas resumem o teste. A AUC é a chance de uma presença ter adequabilidade maior que um ponto de fundo (0,5 é acaso, 1 é perfeito). O TSS vai de -1 a 1, em que valores próximos de 0 ou negativos indicam um modelo que não é melhor que o acaso e 1 indica um modelo perfeito. Em um trabalho para publicação vale também comparar o desempenho do modelo com o de modelos nulos, o que pode ser feito com o pacote ENMeval.

# Os blocos do tabuleiro: 10 por 10 células, numerados 1 e 2 de forma alternada.
tabuleiro <- function(celulas) {
  (floor(rowFromCell(clima, celulas) / 10) + floor(colFromCell(clima, celulas) / 10)) %% 2 + 1
}

#+ fig.width=6.5, fig.height=5
# O mapa dos blocos. Cada célula da área do fundo recebe o número do seu conjunto de blocos (1 ou 2), e as presenças do genótipo 1 entram por cima.
celulas_area <- cellFromXY(clima, xyFromCell(clima_fundo, which(!is.na(values(clima_fundo[["bio_4"]])))))

mapa_blocos <- rast(clima[["bio_4"]], vals = NA)

mapa_blocos[celulas_area] <- tabuleiro(celulas_area)

plot(crop(mapa_blocos, area_fundo), col = c("grey88", "grey68"), legend = FALSE, axes = FALSE, main = "Os dois conjuntos de blocos da avaliação")

plot(area_ocorrencia, border = "grey30", lwd = 0.8, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = c("white", "black")[tabuleiro(celulas_presenca)], col = "grey20", cex = 0.9)

#' O mapa acima mostra os dois conjuntos de blocos, em dois tons de cinza. Os pontos são as presenças do genótipo 1, em branco as que caem em um conjunto e em preto as que caem no outro. O modelo é ajustado com as presenças e o fundo de um conjunto e testado no outro, e depois o contrário.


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

#' ### Do mapa de adequabilidade ao mapa de presença
#'
#' O modelo é aplicado ao mapa do clima de hoje e o resultado é um mapa contínuo de adequabilidade, que depois transformamos em um mapa de presença.

#+ fig.width=6.5, fig.height=5
# O modelo aplicado ao mapa do clima de hoje, dentro da área de ocorrência.
adequabilidade <- mask(predict(clima, modelo, type = "cloglog", na.rm = TRUE), area_ocorrencia)

plot(adequabilidade, col = viridisLite::viridis(100), range = c(0, 1), main = "Adequabilidade para o genótipo 1, clima de hoje", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 20, cex = 0.4)

#' Para transformar a adequabilidade em presença ou ausência é preciso um limiar: acima dele a célula conta como adequada. Como no artigo, o limiar é a menor adequabilidade encontrada nas populações (localidades) genotipadas do genótipo, ou seja, todo lugar pelo menos tão adequado quanto o pior lugar onde o genótipo foi de fato encontrado conta como adequado. Outro limiar muito usado é o percentil 10 das presenças, que é mais exigente e dá áreas menores, assim como o limiar de máxima sensibilidade mais especificidade, que pode resultar em restrições ainda maiores (ao menos essa é a minha experiência modelando organismos na Amazônia).
#'
#' Só o limiar não basta. O modelo marca como adequados lugares de clima parecido mas longe de qualquer registro, onde nada indica que o genótipo ocorra. Por isso ficam só as manchas contínuas de células adequadas que chegam a até 100 km de alguma presença. As manchas isoladas são descartadas. No futuro, uma área nova só entra se a simulação de dispersão chegar até ela.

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

#+ fig.width=10, fig.height=4.6
par(mfrow = c(1, 2))

plot(mask(subst((adequabilidade >= limiar_exemplo) * 1, NA, 0), area_ocorrencia), col = c("grey90", cores_grupos[1]), legend = FALSE, axes = FALSE, main = "Só o limiar", mar = c(1, 1, 2.5, 1))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = "white", cex = 0.5)

plot(mask(presenca_hoje, area_ocorrencia), col = c("grey90", cores_grupos[1]), legend = FALSE, axes = FALSE, main = "Limiar + manchas ligadas às presenças", mar = c(1, 1, 2.5, 1))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

points(xyFromCell(clima, celulas_presenca), pch = 21, bg = "white", cex = 0.5)

par(mfrow = c(1, 1))

#' À esquerda, todas as células acima do limiar. À direita, só as manchas ligadas às presenças (os pontos brancos): é esta a distribuição de hoje do genótipo 1 usada daqui em diante. Uma mancha contínua ligada às presenças pode se estender para muito longe delas, e por isso parte dessa área fica distante dos registros confirmados do genótipo. Uma opção mais conservadora seria limitar também a distribuição de cada genótipo a uma distância máxima dos seus registros, como fizemos com a área de ocorrência da espécie.
#'
#' ## Os dois genótipos, hoje e no futuro
#'
#' Como no artigo, o futuro tem três períodos: 2011-2040, 2041-2070 e 2071-2100, nos cenários SSP3-7.0 e SSP5-8.5. Os rasters do CHELSA de cada período estão na pasta `dados/clima` (a página [De onde vêm os rasters de clima](alt_rasters_clima.html) mostra como são preparados).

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

#' A tabela mostra, para cada genótipo, o número de presenças, a AUC e o TSS do teste em blocos e o limiar usado.

#+ fig.width=11, fig.height=5.6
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

#' Cada linha é um genótipo. A primeira coluna é a adequabilidade com o clima de hoje, e as outras três são os períodos do futuro no cenário SSP5-8.5.
#'
#' # Dispersão
#'
#' O mapa do futuro mostra onde o clima será adequado, mas não se o genótipo chega lá. No artigo isso foi simulado com o pacote MigClim, que hoje está sem mantenedor e pode não instalar direto do CRAN. Aqui a simulação é uma função curta, escrita neste roteiro, que segue a mesma lógica (um autômato celular). O mapa é uma grade de células, e cada célula está ocupada ou vazia. Duas regras se repetem:
#'
#' - **Quando o clima muda** (a cada período), as células ocupadas que deixaram de ser adequadas são perdidas.
#' - **A cada ano**, cada célula ocupada tem uma chance de colonizar cada célula vizinha (acima, abaixo e dos lados), desde que a vizinha seja adequada e não seja uma barreira.
#'
#' O único parâmetro de dispersão é essa chance por ano. No artigo, a dispersão máxima equivale a cerca de 1 km por ano. Aqui as células têm `r round(res(clima)[1] / 1000, 1)` km de lado; para atravessar uma célula em cerca de 17 anos, a chance de colonizar a vizinha é de 0,06 por ano.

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

#' ## A floresta como barreira
#'
#' *Kentropyx calcarata* é um lagarto de floresta (apesar de gostar principalmente das clareiras da floresta por ser um lagarto heliotérmico). No artigo, as células sem floresta, hoje e nas projeções de uso da terra, são barreiras: não são ocupadas nem atravessadas. Aqui a barreira vem da fração de floresta de cada célula, hoje e em cada período, no mesmo cenário (SSP) do clima. Os dados são as projeções globais de cobertura da terra de Chen et al. (2022), e o script `roteiros/_preparar_cobertura_da_terra.R` mostra como a fração de floresta foi calculada a partir delas.

# A fração de floresta de cada célula (0 a 1): um raster por cenário, com quatro camadas (hoje e os três períodos).
floresta <- list()

for (cenario in cenarios) {
  floresta[[cenario]] <- rast(file.path("dados", "cobertura_da_terra", paste0("fracao_floresta_", cenario, ".tif")))
}

floresta[["ssp585"]]

#+ fig.width=10, fig.height=4.4
par(mfrow = c(1, 2))

plot(mask(floresta[["ssp585"]][["atual"]], area_ocorrencia), col = rev(terrain.colors(50)), range = c(0, 1), main = "Fração de floresta hoje", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

plot(mask(floresta[["ssp585"]][["p2071_2100"]], area_ocorrencia), col = rev(terrain.colors(50)), range = c(0, 1), main = "Fração de floresta em 2100 (SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

par(mfrow = c(1, 1))

#' A fração de floresta em cada célula, dentro da área de ocorrência, hoje e no fim do século no cenário SSP5-8.5.

# A célula com menos da metade coberta por floresta é barreira.
floresta_minima <- 0.5

# As barreiras de cada cenário: 1 onde a célula é barreira, 0 onde não é. As células sem dado (mar) também são barreira.
barreiras <- list()

for (cenario in cenarios) {
  barreiras[[cenario]] <- subst((floresta[[cenario]] < floresta_minima) * 1, NA, 1)
}

# A proporção da área de ocorrência que é barreira em cada camada, no cenário SSP5-8.5.
round(global(mask(barreiras[["ssp585"]], area_ocorrencia), "mean", na.rm = TRUE), 2)

#' ## Exemplo com o genótipo 1, SSP5-8.5
#'
#' Como antes, começamos com um exemplo, o do genótipo 1 no cenário mais extremo, antes de repetir a simulação para os dois genótipos e os dois cenários.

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

#+ fig.width=7, fig.height=5
mapa_dispersao(mask(historia, area_ocorrencia), "Genótipo 1 em 2071-2100 (SSP5-8.5)", presencas_genotipo[[1]])

#' Em vermelho, a área que o genótipo 1 ocupa hoje e perde até 2071-2100. Em azul, a que ele mantém. Em amarelo, a que ele coloniza. Os pontos são as presenças do genótipo. Repare que a área mantida e a colonizada ficam nas Guianas, longe dos registros do genótipo 1, que estão no sudoeste e no centro da Amazônia. Elas só aparecem porque a distribuição de hoje, pela regra das manchas contínuas, se estende até lá, e por isso devem ser lidas com cautela.
#'
#' ## Os dois genótipos e os dois cenários
#'
#' Agora repetimos a simulação para cada genótipo em cada cenário e guardamos as áreas perdidas, mantidas e colonizadas.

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

#+ fig.width=10, fig.height=8
par(mfrow = c(2, 2))

for (nome in names(resultados)) {

  mapa_dispersao(resultados[[nome]], paste0("Genótipo ", substr(nome, 9, 9), ": 2071-2100, ", titulos_cenarios[sub(".*_", "", nome)]), presencas_genotipo[[as.numeric(substr(nome, 9, 9))]])
}

par(mfrow = c(1, 1))

#' Cada linha de mapas é um genótipo e cada coluna um cenário. Na tabela, as áreas estão em milhões de km²: a ocupada hoje, a perdida, a mantida e a colonizada até 2071-2100, e a mudança líquida em porcentagem da área de hoje.
#'
#' # Resgate evolutivo
#'
#' Até aqui cada genótipo foi tratado como se fosse uma espécie à parte. Mas os dois são da mesma espécie e podem se reproduzir se entrarem em contato. Onde um genótipo desaparece porque o clima deixou de servir para ele, a espécie pode persistir se o outro genótipo, adaptado ao clima novo, estiver lá. É o **resgate evolutivo**: a área que um genótipo perde, mas que o outro mantém ou coloniza.
#'
#' Partimos do pressuposto de que as distribuições potenciais dos dois genótipos podem se sobrepor hoje, já que elas vêm da adequabilidade ambiental prevista para o presente. Se os dois genótipos já estavam previstos para uma célula, o resgate ali nem depende de dispersão. É um pressuposto forte, porque boa parte dessas áreas fica longe dos registros confirmados de cada genótipo.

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

#+ fig.width=10.5, fig.height=8
par(mfrow = c(2, 2))

for (nome in names(resgates)) {

  mapa_resgate(resgates[[nome]], paste0("Genótipo ", substr(nome, 9, 9), ": 2071-2100, ", titulos_cenarios[sub(".*_", "", nome)]))
}

par(mfrow = c(1, 1))

#' Cada mapa mostra um genótipo num cenário. Em azul-escuro, onde ele está em 2071-2100. Em vermelho, a área que ele perde e que fica sem nenhum dos dois. Em roxo, a área que ele perde, mas onde o outro genótipo está em 2071-2100: é o resgate evolutivo. Na tabela, a área perdida e a resgatada estão em milhões de km².
#'
#' # O que muda em relação ao artigo
#'
#' Os resultados desse roteiro são ligeiramente diferentes dos de de [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860). O roteiro simplifica o que foi feito lá em quatro pontos:
#'
#' - **Um algoritmo só.** No artigo, cada genótipo foi modelado com um conjunto de algoritmos, e o mapa final é a média deles. Aqui há só o Maxent, com uma configuração fixa.
#' - **Células maiores.** No artigo, a dispersão foi simulada em células de cerca de 1 km. Aqui a grade é a do clima do tutorial, com células de `r round(res(clima)[1] / 1000, 1)` km. A floresta, que lá é um mapa fino, aqui é a fração de floresta de cada célula.
#' - **Outra simulação de dispersão.** A lógica é a do MigClim, mas a função é mais simples: uma célula só coloniza as quatro vizinhas, e não há idade mínima para a população (localidade) começar a dispersar.
#' - **Outros dados de uso da terra.** O artigo usou as projeções de Li et al. (2017). Aqui entram as de Chen et al. (2022), do mesmo grupo, que seguem os mesmos cenários (SSP) do clima. Fizemos essa modificação aqui para adequar melhor a relação entre os cenários de emissão e apontar para um uso mais adequado dessas relações entre clima e uso da terra em trabalhos futuros.
#'
#' A direção do resultado é o que se compara com o artigo: quanto cada genótipo perde, quanto a dispersão compensa, e quanto do que um perde o outro resgata.
#'
#' # O que este esboço ainda não tem
#'
#' - **Limite de distância** na escolha dos registros de cada genótipo, como no artigo.
#' - **Sensibilidade ao limiar.** O resultado muda muito com o limiar que separa presença de ausência. Com o percentil 10 das presenças, em vez do limiar do artigo, a área de hoje do genótipo 2 cai quase pela metade e o resgate evolutivo praticamente some. Vale mostrar os dois lado a lado.
#' - **Escolha da configuração do Maxent**, com várias opções testadas (ENMeval).
#' - **Várias repetições da simulação.** Ela tem sorteios, e o certo é repetir várias vezes e mostrar a média e a variação.
#'
#' # O que foi gravado
#'
#' Para terminar, gravamos os mapas e as tabelas produzidos neste roteiro.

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

#' # Referências
#'
#' Azevedo, J. A. R., Faurby, S., Colli, G. R., Antonelli, A. & Werneck, F. P. (2024). Deforestation limits evolutionary rescue under climate change in Amazonian lizards. *Diversity and Distributions*, 30(7), e13860. <https://doi.org/10.1111/ddi.13860>
#'
#' Chen, G., Li, X. & Liu, X. (2022). Global land projection based on plant functional types with a 1-km resolution under socio-climatic scenarios. *Scientific Data*, 9, 125. <https://doi.org/10.1038/s41597-022-01208-6>
#'
#' Engler, R., Hordijk, W. & Guisan, A. (2012). The MIGCLIM R package: seamless integration of dispersal constraints into projections of species distribution models. *Ecography*, 35(10), 872-878. <https://doi.org/10.1111/j.1600-0587.2012.07608.x>
#'
#' Li, X., Chen, G., Liu, X., Liang, X., Wang, S., Chen, Y., Pei, F. & Xu, X. (2017). A new global land-use and land-cover change product at a 1-km resolution for 2010 to 2100 based on human-environment interactions. *Annals of the American Association of Geographers*, 107(5), 1040-1059.
#'
#' Phillips, S. J., Anderson, R. P., Dudík, M., Schapire, R. E. & Blair, M. E. (2017). Opening the black box: an open-source release of Maxent. *Ecography*, 40(7), 887-893. <https://doi.org/10.1111/ecog.03049>
