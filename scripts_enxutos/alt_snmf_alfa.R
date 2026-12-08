# Alternativa: o parâmetro alfa do sNMF
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

library(LEA)       # sNMF
library(ggplot2)   # figuras

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta de resultados do roteiro 1 (de onde lemos) e desta página (onde gravamos).
dir_roteiro1 <- file.path("outputs", "01_estrutura_genetica")

out_dir <- file.path("outputs", "alt_snmf_alfa")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

# O arquivo de genótipos no formato do LEA, gravado pelo roteiro 1.
arquivo_lfmm <- file.path(dir_roteiro1, "Ken_calcarata_genotypes.lfmm")

file.exists(arquivo_lfmm)

# Os valores de alfa, os valores de K, o número de repetições de cada combinação e o número de núcleos do processador.
alfas <- c(1, 10, 100, 1000)

Ks <- 2:8

n_rep <- 5

n_cpu <- 4

# -----------------------------------------------------------------------
# Um valor de alfa
# -----------------------------------------------------------------------

# Cópia do arquivo de genótipos para alfa = 100.
arquivo_exemplo <- file.path(out_dir, "Ken_calcarata_alfa_100.lfmm")

projeto_exemplo <- sub("\\.lfmm$", ".snmfProject", arquivo_exemplo)

# Se a análise já foi rodada, só carrega o projeto. Para rodar do zero, apague os arquivos da pasta de resultados desta página.
if (file.exists(projeto_exemplo)) {
  project.snmf <- load.snmfProject(projeto_exemplo)
} else {
  file.copy(arquivo_lfmm, arquivo_exemplo, overwrite = TRUE)
  project.snmf <- snmf(arquivo_exemplo, K = Ks, alpha = 100, entropy = TRUE, repetitions = n_rep, project = "new", CPU = n_cpu, seed = 2024)
}

plot(project.snmf, cex = 1.2, col = "blue", pch = 19, main = "alfa = 100")

# -----------------------------------------------------------------------
# Os quatro valores
# -----------------------------------------------------------------------

projetos <- list()

for (alfa in alfas) {

  arquivo_alfa <- file.path(out_dir, paste0("Ken_calcarata_alfa_", alfa, ".lfmm"))

  projeto_alfa <- sub("\\.lfmm$", ".snmfProject", arquivo_alfa)

  if (file.exists(projeto_alfa)) {
    projetos[[as.character(alfa)]] <- load.snmfProject(projeto_alfa)
  } else {
    file.copy(arquivo_lfmm, arquivo_alfa, overwrite = TRUE)
    projetos[[as.character(alfa)]] <- snmf(arquivo_alfa, K = Ks, alpha = alfa, entropy = TRUE, repetitions = n_rep, project = "new", CPU = n_cpu, seed = 2024)
  }
}

names(projetos)

# -----------------------------------------------------------------------
# A entropia cruzada
# -----------------------------------------------------------------------

# Entropia cruzada de todas as repetições, para cada alfa e cada K.
entropia <- data.frame()

for (alfa in alfas) {
  for (k in Ks) {
    entropia <- rbind(entropia, data.frame(alfa = alfa, K = k, entropia = as.vector(cross.entropy(projetos[[as.character(alfa)]], K = k))))
  }
}

head(entropia)

# Média das repetições, para cada alfa e cada K.
entropia_media <- aggregate(entropia ~ alfa + K, data = entropia, FUN = mean)

# A mesma tabela com os valores de K nas linhas e os de alfa nas colunas, para ler melhor.
round(tapply(entropia_media$entropia, list(K = entropia_media$K, alfa = entropia_media$alfa), mean), 4)

# O K de menor entropia cruzada média, para cada alfa.
melhor_K <- sapply(alfas, function(alfa) {
  medias <- entropia_media[entropia_media$alfa == alfa, ]
  medias$K[which.min(medias$entropia)]
})

names(melhor_K) <- alfas

melhor_K

entropia_media$alfa <- factor(entropia_media$alfa)

ggplot(entropia_media, aes(x = K, y = entropia, colour = alfa, group = alfa)) +
  geom_line() +
  geom_point(size = 2.2) +
  scale_colour_manual(values = c("1" = "#a6cee3", "10" = "#1f78b4", "100" = "#fdbf6f", "1000" = "#e31a1c"), name = "alfa") +
  scale_x_continuous(breaks = Ks) +
  labs(x = "Número de populações ancestrais (K)", y = "Entropia cruzada (média das repetições)", title = "Entropia cruzada com quatro valores de alfa") +
  theme_classic()

# -----------------------------------------------------------------------
# A matriz de ancestralidade
# -----------------------------------------------------------------------

bestK <- 6

# A matriz Q da repetição de menor entropia cruzada, para cada alfa.
matrizes_Q <- list()

for (alfa in alfas) {
  projeto <- projetos[[as.character(alfa)]]
  bestrun <- which.min(cross.entropy(projeto, K = bestK))
  matrizes_Q[[as.character(alfa)]] <- Q(projeto, K = bestK, run = bestrun)
}

round(head(matrizes_Q[["10"]]), 3)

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

# A referência é o alfa padrão (10).
Q_ref <- matrizes_Q[["10"]]

for (alfa in alfas) {
  matrizes_Q[[as.character(alfa)]] <- alinhar(matrizes_Q[[as.character(alfa)]], Q_ref)
}

# Para cada alfa: a diferença média para a matriz de referência, e o quanto os indivíduos são atribuídos a um grupo só (média do maior coeficiente de cada indivíduo).
comparacao <- data.frame(alfa = alfas, diferenca_media = NA, maior_coeficiente_medio = NA)

for (i in 1:length(alfas)) {
  Q_alfa <- matrizes_Q[[as.character(alfas[i])]]
  comparacao$diferenca_media[i] <- mean(abs(Q_alfa - Q_ref))
  comparacao$maior_coeficiente_medio[i] <- mean(apply(Q_alfa, 1, max))
}

comparacao[, -1] <- round(comparacao[, -1], 3)

comparacao

# Ordem dos indivíduos nos gráficos: pelo grupo principal na referência e, dentro do grupo, do maior para o menor coeficiente.
ordem_ind <- order(apply(Q_ref, 1, which.max), -apply(Q_ref, 1, max))

cores <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3", "#737373")

par(mfrow = c(4, 1), mar = c(1.5, 4, 2.5, 1))

for (alfa in alfas) {
  barplot(t(matrizes_Q[[as.character(alfa)]][ordem_ind, ]), col = cores, border = "grey20", space = 0, ylab = "Ancestralidade", main = paste("alfa =", alfa))
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

