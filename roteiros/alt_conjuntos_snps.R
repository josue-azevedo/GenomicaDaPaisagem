#' ---
#' title: "Alternativa: o índice adaptativo com outros conjuntos de SNPs"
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
#' No [roteiro 3](03_genotipos_adaptados_ao_clima.html), o índice adaptativo e os grupos de populações foram calculados com os SNPs apontados ao mesmo tempo pela RDA e pelo LFMM. Essa é a escolha mais conservadora, e foi a do artigo. Mas ela não é a única possível, e cada método aponta um conjunto de SNPs diferente. Quanto do resultado depende dessa escolha?
#'
#' Esta página repete os passos centrais do roteiro 3 com quatro conjuntos de SNPs candidatos e compara os resultados, como foi feito em [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860):
#'
#' - **RDA**: todos os SNPs apontados pela RDA.
#' - **LFMM**: todos os SNPs apontados pelo LFMM.
#' - **Interseção**: os apontados pelos dois métodos (o conjunto do roteiro 3).
#' - **União**: os apontados por pelo menos um dos dois.
#'
#' Ela usa o que o roteiro 2 gravou. Rode o roteiro 2 antes.
#'
#' # Antes de começar

library(vegan)     # RDA
library(terra)     # rasters
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)   # figuras

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE
# Pasta de resultados desta página.
out_dir <- file.path("outputs", "alt_conjuntos_snps")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

#' # O que vem do roteiro 2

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

#' Os conjuntos têm tamanhos muito diferentes. A união é quase toda formada pelos SNPs do LFMM, que são muitos mais do que os da RDA. Vale guardar isso para ler os resultados.
#'
#' # Um conjunto de cada vez
#'
#' Para cada conjunto, os passos são os do roteiro 3: uma RDA só com aqueles SNPs e o índice adaptativo calculado a partir dos pesos das variáveis. Primeiro com um conjunto, para ver o que sai.

# A RDA com os SNPs apontados pela RDA do roteiro 2.
AllFreq_cand <- AllFreq[, conjuntos[["RDA"]]]

RDA_outliers <- rda(as.formula(paste("AllFreq_cand ~", paste(selected_bio_var, collapse = " + "))), data = Env)

RsquareAdj(RDA_outliers)$adj.r.squared

# Peso de cada variável no primeiro eixo.
round(RDA_outliers$CCA$biplot[, "RDA1"], 2)

#' O índice adaptativo é calculado com a mesma função do roteiro 3, que vem do tutorial de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722) ([github.com/Capblancq/RDA-landscape-genomics](https://github.com/Capblancq/RDA-landscape-genomics)), reescrita para o pacote terra.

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

#+ fig.width=6, fig.height=4.6
plot(indice_exemplo, col = viridisLite::magma(100), main = "Índice adaptativo (RDA1), SNPs da RDA", axes = FALSE)

#' # Os quatro conjuntos
#'
#' Agora o mesmo para os quatro, num laço. De cada conjunto guardamos três coisas: o resumo do modelo, o mapa do índice adaptativo e a posição das populações nos eixos da RDA.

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

#' ## O sinal dos eixos
#'
#' Antes de comparar, um cuidado. O sinal de um eixo de RDA é arbitrário: o mesmo gradiente pode sair com os valores positivos de um lado ou do outro, e isso muda de um conjunto de SNPs para outro sem que nada tenha mudado de verdade. Para os mapas serem comparáveis, invertemos o sinal dos que saíram ao contrário do mapa da interseção.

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

#' A tabela mostra, para cada conjunto, quanto o clima explica (R² ajustado), quanto disso está no primeiro eixo e o peso de cada variável nesse eixo. É nos pesos que os conjuntos diferem. Com os SNPs da RDA e com a interseção, o primeiro eixo é dominado pela sazonalidade da temperatura (bio_4) e da precipitação (bio_15). Com os SNPs do LFMM e com a união, que é quase toda LFMM, o primeiro eixo passa a ser a precipitação do trimestre mais quente (bio_18).
#'
#' ## Os mapas lado a lado

# Contornos dos países, na projeção do raster.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

paises <- st_transform(paises, crs(clima))

#+ fig.width=9, fig.height=7.4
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

#' Os mapas da RDA e da interseção são praticamente o mesmo mapa. Faz sentido: a interseção é um subconjunto dos SNPs da RDA, e os dois conjuntos respondem ao mesmo gradiente. Os mapas do LFMM e da união também são iguais entre si, e diferentes dos outros dois: a correlação com o mapa da interseção é só moderada. A paisagem adaptativa prevista depende, portanto, de qual método escolheu os SNPs.
#'
#' # Os grupos de populações
#'
#' E os grupos? Repetimos o k-means com dois grupos, como no artigo, para cada conjunto.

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

#+ fig.width=9.5, fig.height=7.4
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

#' Cada painel é um conjunto de SNPs, e cada ponto é uma população, colorida pelo grupo. A divisão é quase a mesma nos quatro: o grupo do sudoeste da Amazônia aparece sempre, e só algumas populações da borda mudam de lado de um conjunto para outro.
#'
#' # O que fica
#'
#' Os dois resultados juntos dizem o seguinte. A separação principal entre as populações é robusta: ela aparece com qualquer um dos conjuntos de SNPs. Já o mapa do índice adaptativo, que depende dos pesos que a RDA dá a cada variável climática, muda com o conjunto: os SNPs do LFMM puxam o gradiente para a precipitação, e os da RDA, para a sazonalidade.
#'
#' Usar a interseção, como no artigo, é a opção mais cautelosa. Com menos SNPs, cada um deles tem o apoio de dois métodos que controlam a estrutura neutra de formas diferentes. O preço é deixar de fora SNPs verdadeiros que só um dos métodos detectou. Quando os conjuntos levam a mapas diferentes, como aqui, vale mostrar essa diferença em vez de escolher um mapa e apresentá-lo como o resultado.
#'
#' [Voltar ao roteiro 3](03_genotipos_adaptados_ao_clima.html)
