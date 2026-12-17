#' ---
#' title: "Alternativa: a paisagem adaptativa com Gradient Forest"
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
#' No [roteiro 3](03_genotipos_adaptados_ao_clima.html), o mapa da variação genética associada ao clima foi feito com a RDA: o índice adaptativo é uma soma das variáveis climáticas, cada uma com o seu peso. Isso supõe que a frequência dos alelos muda em linha reta ao longo de cada variável. Nem sempre é assim. Um alelo pode mudar de frequência de uma vez, num certo valor de temperatura, e ficar estável antes e depois.
#'
#' O **Gradient Forest** ([Ellis et al. 2012](https://doi.org/10.1890/11-0252.1)) não faz essa suposição. Ele ajusta, para cada SNP, um conjunto de árvores de decisão (uma floresta aleatória) que prevê a frequência do alelo a partir do clima, e junta as informações de todas as florestas para descrever em que trechos de cada gradiente a composição genética muda mais. O uso em genômica da paisagem foi proposto por [Fitzpatrick & Keller (2015)](https://doi.org/10.1111/ele.12376), que chamam o resultado de *turnover* genômico.
#'
#' Esta página aplica o método aos mesmos SNPs candidatos do roteiro 3, faz o mapa e compara com o índice adaptativo da RDA.
#'
#' Ela usa o que os roteiros 2 e 3 gravaram. Rode os dois antes.
#'
#' # Antes de começar
#'
#' O pacote gradientForest não está no CRAN: é instalado a partir do R-Forge, junto com o extendedForest, de que ele depende.

# Instalação (rodar só uma vez): install.packages(c("extendedForest", "gradientForest"), repos = "http://R-Forge.R-project.org")
library(gradientForest)   # Gradient Forest
library(terra)            # rasters
library(sf)               # dados vetoriais (pontos, linhas, polígonos)

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE
# Pasta de resultados desta página.
out_dir <- file.path("outputs", "alt_gradient_forest")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

#' # O que vem dos roteiros 2 e 3

# Lista com os objetos gravados no fim do roteiro 2.
resultados_GEA <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))

selected_bio_var <- resultados_GEA$selected_bio_var

center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

Coordinates <- resultados_GEA$Coordinates

# Os SNPs candidatos (RDA e LFMM) e a frequência deles em cada população.
snp_cand <- resultados_GEA$cand_snp_lfmm_rda

AllFreq_cand <- resultados_GEA$AllFreq[, snp_cand]

dim(AllFreq_cand)

# O clima de cada população nas unidades originais. O Gradient Forest não precisa de variáveis padronizadas, e nas unidades originais os gráficos ficam mais fáceis de ler.
Env_original <- as.data.frame(resultados_GEA$Env)

for (v in selected_bio_var) {
  Env_original[, v] <- resultados_GEA$Env[, v] * scale_env[v] + center_env[v]
}

head(round(Env_original, 1))

#' # Ajustar o Gradient Forest
#'
#' A função pede uma tabela só, com as variáveis climáticas e as frequências dos SNPs lado a lado, e os nomes das colunas de cada tipo.

# Uma linha por população: clima e frequências.
dados_gf <- data.frame(Env_original[, selected_bio_var], AllFreq_cand)

dados_gf[1:4, 1:7]

# Profundidade máxima das árvores, pela regra sugerida pelos autores do pacote para amostras pequenas.
maxLevel <- floor(log2(0.368 * nrow(dados_gf) / 2))

maxLevel

# As florestas têm sorteio. A semente fixa o resultado.
set.seed(123)

gf <- gradientForest(data = dados_gf, predictor.vars = selected_bio_var, response.vars = snp_cand, ntree = 500, maxLevel = maxLevel, trace = FALSE, corr.threshold = 0.5)

gf

#' Na chamada, `ntree` é o número de árvores de cada floresta e `corr.threshold` controla como o método lida com variáveis correlacionadas ao medir a importância de cada uma.
#'
#' ## Quão bem o clima prevê cada SNP

# R² de cada SNP: quanto da variação da frequência a floresta consegue prever. SNPs com R² igual ou menor que zero ficam de fora.
length(gf$result)

round(sort(gf$result, decreasing = TRUE), 2)

#+ fig.width=7, fig.height=4
barplot(sort(gf$result, decreasing = TRUE), las = 2, cex.names = 0.7, col = "grey60", border = "white", ylab = "R² da floresta", main = "Quanto o clima prevê de cada SNP candidato")

#' Dos `r length(snp_cand)` SNPs candidatos, `r length(gf$result)` têm R² acima de zero, com média de `r round(mean(gf$result), 2)`. Só esses entram nos passos seguintes.
#'
#' ## A importância de cada variável

# Importância de cada variável climática, ponderada pelo R² dos SNPs.
round(importance(gf), 3)

#+ fig.width=6, fig.height=4
barplot(rev(importance(gf)), horiz = TRUE, las = 1, col = "grey60", border = "white", xlab = "Importância (ponderada pelo R²)", main = "Importância das variáveis climáticas")

#' A sazonalidade da temperatura (bio_4) é de longe a variável mais importante, como na RDA do roteiro 3, em que ela tinha o maior peso no primeiro eixo. As outras três têm importâncias parecidas entre si e bem menores.
#'
#' ## Onde a composição genética muda
#'
#' O resultado mais característico do método são as curvas de importância acumulada, uma para cada variável. A curva sobe ao longo do gradiente: onde ela sobe depressa, a composição dos alelos muda muito num intervalo pequeno da variável; onde fica plana, não muda.

#+ fig.width=9, fig.height=3.2
par(mfrow = c(1, 4))

for (v in selected_bio_var) {
  curva <- cumimp(gf, v)
  plot(curva$x, curva$y, type = "l", lwd = 2, xlab = v, ylab = "Importância acumulada", ylim = c(0, max(importance(gf))), main = v)
  rug(Env_original[, v])
}

par(mfrow = c(1, 1))

#' Os quatro painéis têm a mesma escala vertical, para a altura final de cada curva mostrar a importância da variável. Os tracinhos na base são os valores observados nas populações. Na bio_4 a curva não sobe por igual: há um trecho em que ela sobe de uma vez, que é onde a composição genética muda. É esse tipo de limiar que uma reta, como a da RDA, não descreve.
#'
#' # O mapa
#'
#' Para o mapa, cada célula do raster de clima é transformada pelas curvas acima: o valor de cada variável é trocado pela importância acumulada naquele ponto. Células com valores transformados parecidos devem ter composições genéticas parecidas.

clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))[[selected_bio_var]]

# A área de ocorrência desenhada e gravada no roteiro 3: o contorno dos registros conhecidos, com 100 km de margem. Fora dela o clima sai do intervalo amostrado e a previsão vira extrapolação.
area_ocorrencia <- vect(file.path("outputs", "03_genotipos_adaptados_ao_clima", "area_ocorrencia.gpkg"))

clima_area <- mask(crop(clima, area_ocorrencia), area_ocorrencia)

# Tabela com uma linha por célula e uma coluna por variável.
valores <- as.data.frame(clima_area, cells = TRUE, na.rm = TRUE)

head(valores)

# Transformar o clima de cada célula pelas curvas do Gradient Forest.
transformado <- predict(gf, valores[, selected_bio_var])

head(round(transformado, 3))

# Os valores transformados têm quatro colunas. Uma PCA resume as quatro em eixos, para caber num mapa.
PCs <- prcomp(transformado)

round(summary(PCs)$importance[2, ], 3)

round(PCs$rotation, 2)

# Devolver o primeiro eixo para um raster.
gf_PC1 <- clima_area[[1]]

values(gf_PC1) <- NA

gf_PC1[valores$cell] <- PCs$x[, 1]

names(gf_PC1) <- "GF_PC1"

paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

#+ fig.width=6.5, fig.height=5
plot(gf_PC1, col = viridisLite::magma(100), main = "Gradient Forest: primeiro eixo do turnover genômico", axes = FALSE)

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.7)

#' O primeiro eixo concentra `r round(100 * summary(PCs)$importance[2, 1])`% da variação dos valores transformados, e é quase só a bio_4. O mapa mostra, portanto, onde a composição dos alelos candidatos muda ao longo do gradiente de sazonalidade da temperatura.
#'
#' Fitzpatrick & Keller (2015) mostram os três primeiros eixos de uma vez, como as cores vermelha, verde e azul de uma imagem. Lugares de cor parecida têm composição genética prevista parecida.

# Os três primeiros eixos, cada um passado para a escala de 0 a 255, que é a das cores.
cores_RGB <- clima_area[[1:3]]

for (i in 1:3) {
  eixo <- PCs$x[, i]
  values(cores_RGB[[i]]) <- NA
  cores_RGB[[i]][valores$cell] <- 255 * (eixo - min(eixo)) / (max(eixo) - min(eixo))
}

#+ fig.width=6.5, fig.height=5
plotRGB(cores_RGB, r = 1, g = 2, b = 3, mar = c(1, 1, 2, 1), main = "Gradient Forest: três eixos em cores")

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.7)

#' # Grupos de populações pelo Gradient Forest
#'
#' No roteiro 3, as populações foram agrupadas pela posição nos eixos da RDA. Dá para fazer algo parecido aqui: transformar o clima de cada população pelas curvas do Gradient Forest e agrupar as populações por esses valores, com k-means. Há uma diferença importante. Na RDA, a posição de cada população vem dos seus genótipos. Aqui ela vem só do clima do lugar, passado pelas curvas. É uma classificação do ambiente em que a população vive, do ponto de vista dos SNPs candidatos, e não dos genótipos que ela tem.

# O clima das 35 populações, transformado pelas curvas.
transformado_pop <- predict(gf, Env_original[, selected_bio_var])

rownames(transformado_pop) <- rownames(Env_original)

head(round(transformado_pop, 3))

# k-means com dois e com três grupos, como no roteiro 3.
set.seed(123)

gf_2 <- kmeans(transformado_pop, centers = 2, nstart = 50)$cluster

set.seed(123)

gf_3 <- kmeans(transformado_pop, centers = 3, nstart = 50)$cluster

# Os grupos do roteiro 3, para comparar.
classified_ind <- readRDS(file.path("outputs", "03_genotipos_adaptados_ao_clima", "resultados_genotipos.rds"))$classified_ind

# A numeração que o k-means dá aos grupos é arbitrária. Para as cores coincidirem com as do roteiro 3, os grupos são renumerados pela mesma regra de lá: do grupo com a maior média no eixo RDA1 para o de menor.
renumerar <- function(grupos, eixo) {
  medias <- sort(tapply(eixo, grupos, mean), decreasing = TRUE)
  match(as.character(grupos), names(medias))
}

classified_ind$gf_2 <- renumerar(gf_2[classified_ind$loc_id], classified_ind$RDA1)

classified_ind$gf_3 <- renumerar(gf_3[classified_ind$loc_id], classified_ind$RDA1)

# Dois grupos: Gradient Forest nas linhas, RDA nas colunas.
table(Gradient_Forest = classified_ind$gf_2, RDA = classified_ind$kmeans_2)

# Três grupos.
table(Gradient_Forest = classified_ind$gf_3, RDA = classified_ind$kmeans_3)

#+ fig.width=9, fig.height=8
par(mfrow = c(2, 2), mar = c(1, 1, 3, 1))

for (solucao in c("gf_2", "kmeans_2", "gf_3", "kmeans_3")) {
  plot(st_geometry(paises), border = "grey50", col = "grey96", xlim = range(Coordinates$long) + c(-3e5, 3e5), ylim = range(Coordinates$lat) + c(-3e5, 3e5), main = paste0(ifelse(grepl("gf", solucao), "Gradient Forest: ", "RDA (roteiro 3): "), ifelse(grepl("2", solucao), "2 grupos", "3 grupos")))
  points(classified_ind$long, classified_ind$lat, pch = 21, bg = c("#377eb8", "#4daf4a", "#e41a1c")[classified_ind[, solucao]], cex = 1.3)
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

#' Na linha de cima estão os grupos do Gradient Forest e na de baixo os da RDA do roteiro 3, com as mesmas cores.
#'
#' Com dois grupos, os dois caminhos chegam quase ao mesmo lugar: 34 das 35 populações ficam no mesmo grupo. As seis populações do sudoeste da Amazônia formam o grupo 1 nos dois, e a única diferença é uma população que a RDA põe nesse grupo e o Gradient Forest não.
#'
#' Com três grupos, o grupo do sudoeste continua igual, mas o restante é dividido de formas diferentes. A RDA separa cinco populações do sul; o Gradient Forest separa um grupo maior, de onze, que junta populações do norte, da Mata Atlântica e da fronteira com a Bolívia. É o mesmo recado do roteiro 3: a divisão em dois grupos é estável, e a terceira divisão depende do método.
#'
#' A diferença de fundo entre os dois agrupamentos merece ser repetida. Os grupos da RDA vêm dos genótipos das populações. Os do Gradient Forest vêm só do clima de cada lugar, lido pelas curvas. Que os dois coincidam com dois grupos quer dizer que, nesse nível, o clima de um lugar prevê bem a que genótipo a população dele pertence.
#'
#' # Comparar com o índice adaptativo da RDA

# O índice adaptativo do roteiro 3, recortado pela mesma área.
indice_RDA <- rast(file.path("outputs", "03_genotipos_adaptados_ao_clima", "indice_adaptativo_presente.tif"))[["RDA1"]]

indice_RDA <- mask(crop(indice_RDA, area_ocorrencia), area_ocorrencia)

# Os dois mapas, célula a célula.
comparacao <- na.omit(data.frame(RDA = values(indice_RDA)[, 1], GF = values(gf_PC1)[, 1]))

# O sinal dos eixos é arbitrário nos dois métodos, então o que importa é o tamanho da correlação.
correlacao <- cor(comparacao$RDA, comparacao$GF)

round(correlacao, 2)

#+ fig.width=5, fig.height=4.5
plot(comparacao$RDA, comparacao$GF, pch = ".", col = "grey40", xlab = "Índice adaptativo da RDA (RDA 1)", ylab = "Gradient Forest (primeiro eixo)", main = "Os dois mapas, célula a célula")

#' Cada ponto é uma célula do mapa. A correlação entre os dois mapas é de `r round(abs(correlacao), 2)` (em valor absoluto). Os dois métodos apontam para o mesmo gradiente principal, a sazonalidade da temperatura. A forma da relação é que difere: a RDA trata a mudança como contínua e proporcional ao clima, e o Gradient Forest concentra a mudança em certos trechos do gradiente, o que aparece no gráfico como uma nuvem em degraus, e não uma reta.
#'
#' # O que fica

# Gravar o modelo e o mapa, para o roteiro de desajuste genômico.
saveRDS(gf, file.path(out_dir, "gradient_forest_candidatos.rds"))

cat("Salvo em: ", file.path(out_dir, "gradient_forest_candidatos.rds"), "\n", sep = "")

writeRaster(gf_PC1, file.path(out_dir, "gradient_forest_PC1_presente.tif"), overwrite = TRUE)

cat("Salvo em: ", file.path(out_dir, "gradient_forest_PC1_presente.tif"), "\n", sep = "")

#' O Gradient Forest confirma o resultado central do roteiro 3 por um caminho independente: é a sazonalidade da temperatura que organiza a variação dos SNPs candidatos. O que ele acrescenta é a forma dessa relação, com limiares em vez de uma reta. Os cuidados também são outros. Com 35 populações e árvores rasas, as florestas são instáveis, e o resultado pode mudar com a semente. E, como qualquer método aplicado a SNPs que já foram escolhidos por acompanharem o clima, um R² alto aqui descreve o conjunto, não testa a adaptação.
#'
#' O mesmo modelo serve para o passo seguinte do tutorial: transformando o clima futuro pelas mesmas curvas, a distância entre o presente e o futuro em cada célula é o desajuste genômico pelo Gradient Forest.
#'
#' [Voltar ao roteiro 3](03_genotipos_adaptados_ao_clima.html)
