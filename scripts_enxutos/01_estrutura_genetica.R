# 1. Estrutura genética a partir de SNPs
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez). O LEA vem do Bioconductor: install.packages("BiocManager"); BiocManager::install("LEA")
# Os demais: install.packages(c("sf", "ggplot2", "scatterpie", "ggspatial"))
library(LEA)          # sNMF e os formatos .geno e .lfmm
library(sf)           # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)      # figuras
library(scatterpie)   # gráficos de pizza sobre mapas
library(ggspatial)    # barra de escala

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

# A partir daqui o R trabalha dentro da pasta do projeto, e todos os caminhos são escritos a partir dela.
setwd(base_dir)

# Conferir se o R está na pasta certa: precisam aparecer "kentropyx" e "mapa_base".
list.files("dados")

# Pasta de resultados deste roteiro.
out_dir <- file.path("outputs", "01_estrutura_genetica")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# Ler a tabela de SNPs
# -----------------------------------------------------------------------

# file.path() monta o caminho de um arquivo juntando os nomes das pastas com a barra certa para cada sistema (Mac, Windows ou Linux).
arquivo_012 <- file.path("dados", "kentropyx", "ken_calcarata090_1SNP-locus.012")

arquivo_012

# Ler a matriz. A primeira coluna do arquivo é só um contador de linhas; row.names = 1 tira essa coluna da matriz.
genotipes <- as.matrix(read.table(arquivo_012, row.names = 1))

# Linhas = indivíduos, colunas = SNPs.
dim(genotipes)

# Um canto da matriz: os seis primeiros indivíduos e os oito primeiros SNPs.
genotipes[1:6, 1:8]

# Quantas células há de cada valor na matriz inteira.
table(genotipes)

# Trocar o 9 por NA, que é como o R entende dado faltante. Assim as contas ignoram essas células em vez de tratá-las como o número 9.
genotipes[genotipes == 9] <- NA

# Nomes dos indivíduos, que o VCFtools gravou num arquivo separado, na mesma ordem das linhas da matriz.
individuals <- read.table(paste0(arquivo_012, ".indv"))

head(individuals)

# Tem que ser igual ao número de linhas da matriz.
nrow(individuals)

# Colocar os nomes dos indivíduos nas linhas da matriz.
rownames(genotipes) <- individuals$V1

# Nomes dos loci, também num arquivo separado, na mesma ordem das colunas da matriz.
loci <- read.table(paste0(arquivo_012, ".pos"))

names(loci) <- c("locus.name", "SNP.position")

head(loci)

# Cada locus aparece uma vez só (um SNP por locus)? O número abaixo tem que ser igual ao número de colunas da matriz.
length(unique(loci$locus.name))

# Colocar os nomes dos loci nas colunas da matriz.
colnames(genotipes) <- loci$locus.name

# A matriz agora tem nomes nas linhas e nas colunas, e NA onde havia 9.
genotipes[1:6, 1:5]

# -----------------------------------------------------------------------
# Dados faltantes
# -----------------------------------------------------------------------

# Proporção de SNPs faltantes em cada indivíduo: is.na() marca as células vazias e rowMeans() tira a média por linha.
faltantes_ind <- rowMeans(is.na(genotipes))

summary(faltantes_ind)

# Os cinco indivíduos com mais dados faltantes.
round(sort(faltantes_ind, decreasing = TRUE)[1:5], 2)

barplot(sort(faltantes_ind), las = 2, cex.names = 0.5, col = "grey60", border = NA, ylab = "Proporção de SNPs faltantes", main = "Dados faltantes por indivíduo")

# Agora o outro lado: a proporção de indivíduos em que cada SNP falta (colMeans() tira a média por coluna).
faltantes_snp <- colMeans(is.na(genotipes))

summary(faltantes_snp)

# Dois painéis lado a lado: à esquerda a contagem de SNPs como ela é, à direita a mesma contagem em escala logarítmica.
par(mfrow = c(1, 2))

histograma <- hist(faltantes_snp, breaks = 40, col = "grey60", border = "white", xlab = "Proporção de indivíduos sem o SNP", ylab = "Número de SNPs", main = "Dados faltantes por SNP")

abline(v = 0.2, col = "red", lty = 2)

# hist() devolve os limites e a contagem de cada faixa. Com eles redesenhamos as mesmas barras em escala logarítmica, em que as faixas com poucos SNPs também aparecem. Faixas sem nenhum SNP ficam sem barra.
com_snps <- histograma$counts > 0

plot(range(histograma$breaks), c(1, max(histograma$counts)), type = "n", log = "y", frame.plot = FALSE, xlab = "Proporção de indivíduos sem o SNP", ylab = "Número de SNPs (escala logarítmica)", main = "A mesma contagem em escala logarítmica")

rect(histograma$breaks[-length(histograma$breaks)][com_snps], 0.5, histograma$breaks[-1][com_snps], histograma$counts[com_snps], col = "grey60", border = "white")

abline(v = 0.2, col = "red", lty = 2)

par(mfrow = c(1, 1))

# Posição dos SNPs presentes em pelo menos 80% dos indivíduos (até 20% de dados faltantes).
SNP_to_keep <- which(faltantes_snp <= 0.2)

# Ficar só com essas colunas da matriz.
genotipes_t <- genotipes[, SNP_to_keep]

# Antes e depois do filtro.
dim(genotipes)

dim(genotipes_t)

# -----------------------------------------------------------------------
# Coordenadas dos indivíduos
# -----------------------------------------------------------------------

kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

str(kentropyx_RAD_coor)

# As colunas que vamos usar.
head(kentropyx_RAD_coor[, c("Sample_ID_full", "long_wgs", "lat_wgs", "loc_id")])

# Os cinco primeiros nomes em cada objeto: ordens diferentes.
head(rownames(genotipes_t), 5)

head(kentropyx_RAD_coor$Sample_ID_full, 5)

# match() procura cada nome da matriz na tabela de coordenadas e devolve a linha em que ele está. Usando essas posições, a tabela fica na ordem da matriz.
kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Conferir: os nomes têm que ser iguais, linha por linha. Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

# Número de localidades (células do raster com pelo menos um indivíduo).
length(unique(kentropyx_RAD_coor$loc_id))

# Mapa simples para conferir se os pontos caem onde deveriam.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

plot(st_geometry(paises), border = "grey40", xlim = c(-68, -34), ylim = c(-18, 8), axes = TRUE, main = expression(paste("Indivíduos de ", italic("Kentropyx calcarata"), " com dados genômicos")))

points(kentropyx_RAD_coor$long_wgs, kentropyx_RAD_coor$lat_wgs, pch = 21, bg = "darkorange", cex = 1.2)

# -----------------------------------------------------------------------
# Estrutura genética com o sNMF
# -----------------------------------------------------------------------

# Cópia da matriz com 9 no lugar de NA, que é o código de dado faltante do LEA.
genotipes_lea <- genotipes_t

genotipes_lea[is.na(genotipes_lea)] <- 9

# Gravar a matriz no formato .lfmm, na pasta de outputs.
arquivo_lfmm <- file.path(out_dir, "Ken_calcarata_genotypes.lfmm")

write.lfmm(genotipes_lea, arquivo_lfmm)

cat("Salvo em: ", arquivo_lfmm, "\n", sep = "")

# Número de repetições para cada K. Com 20 já dá para acompanhar o roteiro; o artigo usou 100.
n_rep <- 20

# Número de núcleos do processador que o sNMF pode usar.
n_cpu <- 4

# O sNMF grava um "projeto" ao lado do arquivo .lfmm. Se o projeto já existe, só o carregamos, sem rodar tudo de novo.
# Para rodar do zero (por exemplo, depois de mudar n_rep), apague o arquivo .snmfProject da pasta de outputs.
arquivo_projeto <- file.path(out_dir, "Ken_calcarata_genotypes.snmfProject")

if (file.exists(arquivo_projeto)) {
  project.snmf <- load.snmfProject(arquivo_projeto)
} else {
  project.snmf <- snmf(arquivo_lfmm, K = 1:10, entropy = TRUE, repetitions = n_rep, project = "new", CPU = n_cpu, seed = 2024)
}

# -----------------------------------------------------------------------
# Quantos grupos?
# -----------------------------------------------------------------------

# O gráfico que o próprio LEA faz: a entropia cruzada de cada K.
plot(project.snmf, cex = 1.2, col = "blue", pch = 19)

# Começar com uma tabela vazia e ir acrescentando as repetições de cada K.
entropia <- data.frame()

for (k in 1:10) {
  entropia <- rbind(entropia, data.frame(K = k, entropia = as.vector(cross.entropy(project.snmf, K = k))))
}

# Uma linha por rodada do sNMF.
head(entropia)

# Média das repetições de cada K.
entropia_media <- aggregate(entropia ~ K, data = entropia, FUN = mean)

round(entropia_media, 4)

ggplot(entropia, aes(x = K, y = entropia)) +
  geom_jitter(width = 0.12, height = 0, colour = "steelblue3", alpha = 0.45, size = 1.6) +
  geom_line(data = entropia_media, colour = "navy") +
  geom_point(data = entropia_media, colour = "navy", size = 2.6) +
  geom_vline(xintercept = 6, linetype = 2, colour = "red") +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Número de grupos (K)", y = "Entropia cruzada", title = "Entropia cruzada do sNMF", caption = "Pontos claros: cada repetição. Linha escura: média. Tracejado: K escolhido.") +
  theme_classic()

bestK <- 6

# Entropia cruzada de cada repetição de K = 6.
ce <- cross.entropy(project.snmf, K = bestK)

# Ficar com a repetição de menor entropia cruzada.
bestrun <- which.min(ce)

bestrun

# -----------------------------------------------------------------------
# Coeficientes de ancestralidade
# -----------------------------------------------------------------------

# Matriz Q da melhor repetição de K = 6.
qmatrix <- as.data.frame(Q(project.snmf, K = bestK, run = bestrun))

colnames(qmatrix) <- paste0("cluster", 1:bestK)

rownames(qmatrix) <- rownames(genotipes_t)

head(round(qmatrix, 3))

# Posição média de cada grupo: média das coordenadas dos indivíduos, com peso igual à ancestralidade.
centro <- data.frame(cluster = colnames(qmatrix), long = NA, lat = NA)

for (i in 1:bestK) {
  centro$long[i] <- weighted.mean(kentropyx_RAD_coor$long_wgs, qmatrix[, i])
  centro$lat[i] <- weighted.mean(kentropyx_RAD_coor$lat_wgs, qmatrix[, i])
}

centro

# O grupo mais ao norte (maior latitude) fica cinza.
norte <- which.max(centro$lat)

# Os outros cinco, em ordem de longitude, de oeste para leste.
oeste_para_leste <- order(centro$long)

oeste_para_leste <- oeste_para_leste[oeste_para_leste != norte]

# Cores, na ordem das colunas da matriz Q: verde, laranja, vermelho, azul e roxo de oeste para leste.
my.colors <- rep(NA, bestK)

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

names(my.colors) <- colnames(qmatrix)

# Nome de cada grupo, na mesma lógica.
nomes_grupos <- rep(NA, bestK)

nomes_grupos[norte] <- "Norte do Amazonas"

nomes_grupos[oeste_para_leste] <- c("Madeira-Tapajós", "Tapajós-Xingu", "Tocantins-Araguaia", "Leste do Tocantins", "Mata Atlântica")

names(nomes_grupos) <- colnames(qmatrix)

# Conferir a cor e o nome que cada coluna recebeu.
data.frame(cor = my.colors, grupo = nomes_grupos)

# Nomes dos indivíduos sem o prefixo "Ken_", para caberem embaixo das barras.
indi <- gsub("Ken_", "", rownames(genotipes_t))

# Gráfico de barras do LEA. Ele reordena os indivíduos por grupo e devolve essa ordem em bp$order.
bp <- barchart(project.snmf, K = bestK, run = bestrun, border = "grey20", space = 0, col = my.colors, xlab = "Indivíduos", ylab = "Proporção de ancestralidade", main = "Matriz de ancestralidade (K = 6)")

# Escrever o nome de cada indivíduo embaixo da sua barra, na ordem em que o gráfico os colocou.
axis(1, at = 1:length(bp$order), labels = indi[bp$order], las = 3, cex.axis = 0.5)

# Dois indivíduos como exemplo: o 91 e o 86.
round(qmatrix[c("Ken_91", "Ken_86"), ], 2)

write.csv(qmatrix, file.path(out_dir, "qmatrix_Ken_calcarata.csv"))

cat("Salvo em: ", file.path(out_dir, "qmatrix_Ken_calcarata.csv"), "\n", sep = "")

# -----------------------------------------------------------------------
# A estrutura genética no mapa
# -----------------------------------------------------------------------

# aggregate() junta as linhas com o mesmo loc_id e aplica uma função a cada grupo de linhas. Aqui, a média da matriz Q por localidade.
qmatrix_pop <- aggregate(qmatrix, by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

head(qmatrix_pop)

# O mesmo para as coordenadas: indivíduos da mesma localidade podem ter coordenadas um pouco diferentes, e a pizza fica no ponto médio.
coords_pop <- aggregate(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")], by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

head(coords_pop)

# merge() junta as duas tabelas pela coluna que elas têm em comum, o loc_id. O resultado tem a posição e a ancestralidade de cada localidade.
pizzas <- merge(coords_pop, qmatrix_pop, by = "loc_id")

head(pizzas)

# Uma linha por localidade.
nrow(pizzas)

# Camadas de fundo do mapa: formações vegetais e rios.
formacoes <- st_read(file.path("dados", "mapa_base", "formacoes.gpkg"), quiet = TRUE)

formacoes$formacao

# Floresta de um lado, formações abertas e secas do outro.
floresta <- formacoes[formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

aberto <- formacoes[!formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

rios <- st_read(file.path("dados", "mapa_base", "rios.gpkg"), quiet = TRUE)

# scalerank vai de 1 (os maiores rios) a 9 (os menores). Ficamos com os maiores.
rios <- rios[rios$scalerank <= 6, ]

# As camadas são desenhadas na ordem em que aparecem: fundo, vegetação, rios, fronteiras e, por cima, as pizzas.
mapa_pizzas <- ggplot() +
  geom_sf(data = paises, fill = "grey96", colour = NA) +
  geom_sf(data = floresta, fill = "#b9d8ab", colour = NA) +
  geom_sf(data = aberto, fill = "#f2e3a1", colour = NA) +
  geom_sf(data = rios, colour = "#3f7fb5", linewidth = 0.35) +
  geom_sf(data = paises, fill = NA, colour = "grey30", linewidth = 0.25) +
  geom_scatterpie(data = pizzas, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.8), cols = colnames(qmatrix), colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = my.colors, labels = nomes_grupos, name = "Grupo genético") +
  annotation_scale(location = "br", width_hint = 0.2) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = expression(paste("Ancestralidade média por localidade de ", italic("Kentropyx calcarata"), " (K = 6)")), caption = "Verde: florestas úmidas. Amarelo: formações abertas e secas. Azul: grandes rios.") +
  theme_classic() +
  theme(panel.background = element_rect(fill = "#e4eef4"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

mapa_pizzas

ggsave(file.path(out_dir, "mapa_pizzas_K6.png"), mapa_pizzas, width = 9, height = 6.6, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_pizzas_K6.png"), "\n", sep = "")

# -----------------------------------------------------------------------
# Outra forma de ver a estrutura: PCA
# -----------------------------------------------------------------------

# A PCA não aceita dados faltantes. Para esta figura exploratória, cada dado faltante recebe a média daquele SNP entre os indivíduos.
genotipes_pca <- genotipes_t

# Média de cada SNP (coluna), ignorando os NA.
media_snp <- colMeans(genotipes_t, na.rm = TRUE)

# Linha e coluna de cada célula vazia da matriz.
faltantes <- which(is.na(genotipes_pca), arr.ind = TRUE)

head(faltantes)

# Cada célula vazia recebe a média da sua coluna.
genotipes_pca[faltantes] <- media_snp[faltantes[, "col"]]

# Não pode sobrar nenhum NA.
sum(is.na(genotipes_pca))

pca <- prcomp(genotipes_pca, center = TRUE, scale. = FALSE)

# Porcentagem da variação genética em cada eixo.
variancia <- 100 * pca$sdev^2 / sum(pca$sdev^2)

round(variancia[1:10], 1)

barplot(variancia[1:10], names.arg = 1:10, col = "grey60", border = NA, xlab = "Componente principal", ylab = "% da variação", main = "Variação explicada por eixo")

# Tabela com os três primeiros eixos, o grupo dominante de cada indivíduo (a coluna de maior valor na matriz Q) e as coordenadas.
pcs <- data.frame(Sample_ID_full = rownames(genotipes_t), pca$x[, 1:3], grupo = colnames(qmatrix)[max.col(qmatrix)], long_wgs = kentropyx_RAD_coor$long_wgs, lat_wgs = kentropyx_RAD_coor$lat_wgs)

head(pcs)

# Margem direita larga, para a legenda ficar fora do gráfico.
par(mar = c(4.5, 4.5, 2, 11), xpd = TRUE)

plot(pcs$PC1, pcs$PC2, pch = 21, bg = my.colors[pcs$grupo], cex = 1.6, xlab = paste0("PC1 (", round(variancia[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia[2], 1), "%)"), main = "PCA dos genótipos")

legend("topright", inset = c(-0.48, 0), legend = nomes_grupos, pt.bg = my.colors, pch = 21, pt.cex = 1.4, bty = "n", title = "Grupo dominante (sNMF)")

# Voltar as margens do gráfico ao padrão.
par(mar = c(5, 4, 4, 2) + 0.1, xpd = FALSE)

# Os mesmos eixos no mapa. scale() padroniza os valores de cada eixo (média 0, desvio 1), para os dois painéis usarem a mesma escala de cor.
pcs_mapa <- rbind(data.frame(pcs[, c("long_wgs", "lat_wgs")], eixo = "PC1", score = as.numeric(scale(pcs$PC1))), data.frame(pcs[, c("long_wgs", "lat_wgs")], eixo = "PC2", score = as.numeric(scale(pcs$PC2))))

head(pcs_mapa)

ggplot() +
  geom_sf(data = paises, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = pcs_mapa, aes(x = long_wgs, y = lat_wgs, fill = score), shape = 21, size = 3, colour = "grey20") +
  scale_fill_viridis_c(name = "Valor no eixo\n(padronizado)") +
  facet_wrap(~eixo) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Os dois primeiros eixos da PCA no espaço") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

# -----------------------------------------------------------------------
# O que foi gravado e o que vem depois
# -----------------------------------------------------------------------

# A matriz de genótipos filtrada, com os nomes dos indivíduos e dos loci, fica gravada para o próximo roteiro.
saveRDS(genotipes_t, file.path(out_dir, "genotipes_t.rds"))

cat("Salvo em: ", file.path(out_dir, "genotipes_t.rds"), "\n", sep = "")

list.files(out_dir, pattern = "csv$|png$|lfmm$|snmfProject$|rds$")
