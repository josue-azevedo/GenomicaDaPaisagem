# Figura da introdução: onde a espécie ocorre, de onde vêm os indivíduos com dados genômicos e o caminho do tecido até a tabela de SNPs.
# Não é um roteiro do tutorial. Só precisa ser rodado de novo se a figura mudar.

# Instalação (rodar só uma vez): install.packages(c("sf", "png"))
library(sf)    # dados vetoriais (pontos, linhas, polígonos)
library(png)   # ler imagens .png

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros"). Se não estiver, vá para ela antes, com setwd().
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# Registros de ocorrência conhecidos do gênero. O separador de colunas é ponto e vírgula e o decimal é vírgula, por isso read.csv2().
registros <- read.csv2(file.path("dados", "kentropyx", "registros_ocorrencia_Kentropyx.csv"))

head(registros)

table(registros$Species)

# Ficar com os registros de Kentropyx calcarata (os da Mata Atlântica estão marcados com "_AF").
registros <- registros[grepl("calcarata", registros$Species), ]

nrow(registros)

# Indivíduos com dados genômicos.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

n_ind <- nrow(kentropyx_RAD_coor)

# Número de SNPs da matriz: uma linha por SNP no arquivo .pos.
n_snps <- length(readLines(file.path("dados", "kentropyx", "ken_calcarata090_1SNP-locus.012.pos")))

# Camadas de fundo.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

formacoes <- st_read(file.path("dados", "mapa_base", "formacoes.gpkg"), quiet = TRUE)

floresta <- formacoes[formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

# Ilustração da espécie, com fundo branco.
ilustracao <- readPNG(file.path("roteiros", "figuras", "kentropyx_calcarata.png"))

# Altura e largura da imagem, em pixels.
dim(ilustracao)[1:2]

arquivo_figura <- file.path("roteiros", "figuras", "introducao_amostragem.png")

png(arquivo_figura, width = 2500, height = 1250, res = 220)

# Dois painéis lado a lado: o mapa (mais largo) e o esquema.
layout(matrix(1:2, nrow = 1), widths = c(2.1, 1))

# Painel 1: o mapa.
par(mar = c(2.5, 2.5, 1.5, 0.5))

plot(st_geometry(paises), col = "grey97", border = NA, xlim = c(-70, -34), ylim = c(-18, 9), axes = TRUE, main = expression(paste("Onde ocorre ", italic("Kentropyx calcarata"))))

plot(st_geometry(floresta), col = "#cfe5c5", border = NA, add = TRUE)

plot(st_geometry(paises), border = "grey45", lwd = 0.6, add = TRUE)

points(registros$Longitude, registros$Latitude, pch = 21, bg = "grey75", col = "grey35", cex = 0.7, lwd = 0.5)

points(kentropyx_RAD_coor$long_wgs, kentropyx_RAD_coor$lat_wgs, pch = 21, bg = "darkorange", cex = 1.25)

# Legenda no canto do oceano, com fundo branco para não se misturar com o mapa.
legend("topright", legend = c("Registros conhecidos da espécie", "Indivíduos com dados genômicos", "Florestas úmidas"), pch = c(21, 21, 22), pt.bg = c("grey75", "darkorange", "#cfe5c5"), col = c("grey35", "black", NA), pt.cex = c(0.9, 1.3, 2), bg = "white", box.col = "white", cex = 0.85)

# A ilustração entra no oceano, abaixo da legenda. A largura é dada em graus e a altura sai da proporção da imagem.
largura_ilustracao <- 11.5

altura_ilustracao <- largura_ilustracao * dim(ilustracao)[1] / dim(ilustracao)[2]

rasterImage(ilustracao, xleft = -46, ybottom = 0.3, xright = -46 + largura_ilustracao, ytop = 0.3 + altura_ilustracao)

# Painel 2: o caminho do tecido até a tabela de SNPs, de cima para baixo.
par(mar = c(0.5, 0, 1.5, 0.5))

plot(NULL, xlim = c(0, 1), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")

etapas <- c(paste0(n_ind, " indivíduos\n(tecido de coleções)"), "Sequenciamento\nRAD-seq", "Montagem e busca de SNPs\niPyrad  >  arquivo VCF", "Filtros\nVCFtools", paste0("Matriz 012\n", n_ind, " indivíduos x ", format(n_snps, big.mark = ".", decimal.mark = ","), " SNPs"))

# Altura do centro de cada caixa.
y_caixa <- seq(0.9, 0.1, length.out = length(etapas))

for (i in seq_along(etapas)) {
  # A primeira caixa tem a cor dos pontos do mapa; a última, a matriz que entra no R, fica em destaque.
  cor_caixa <- "white"
  if (i == 1) cor_caixa <- "#ffd9a8"
  if (i == length(etapas)) cor_caixa <- "#dfeadf"
  rect(0.08, y_caixa[i] - 0.07, 0.92, y_caixa[i] + 0.07, col = cor_caixa, border = "grey35")
  text(0.5, y_caixa[i], etapas[i], cex = 0.85)
  # Seta para a caixa seguinte.
  if (i < length(etapas)) arrows(0.5, y_caixa[i] - 0.075, 0.5, y_caixa[i + 1] + 0.075, length = 0.08, col = "grey35")
}

dev.off()

cat("Salvo em: ", arquivo_figura, "\n", sep = "")
