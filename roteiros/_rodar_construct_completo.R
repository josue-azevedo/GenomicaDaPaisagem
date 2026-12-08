# Roda a versão completa do conStruct para a página de alternativa "Estrutura genética com modelos espaciais": validação cruzada e modelos finais com várias cadeias.
# Não é um roteiro do tutorial. Leva muitas horas, então é rodado à parte, uma vez, e a página só lê o resumo.
# A versão rápida (uma cadeia, sem validação cruzada) é a de roteiros/_rodar_construct.R, que grava na pasta construct. Este script grava em construct_completo e não mexe na outra.
# Usa o que o roteiro 1 gravou (outputs/01_estrutura_genetica/genotipes_t.rds).
# Para rodar em segundo plano, com o R na pasta do projeto:
#   nohup Rscript -e 'source("roteiros/_rodar_construct_completo.R", encoding = "UTF-8")' > outputs/alt_estrutura_espacial/construct_completo/log.txt 2>&1 &

# Instalação (rodar só uma vez): install.packages(c("conStruct", "fields", "doParallel", "foreach"))
library(conStruct)    # conStruct
library(fields)       # distância geográfica entre pontos
library(parallel)     # núcleos do processador
library(foreach)      # laços em paralelo
library(doParallel)   # liga o foreach aos núcleos

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros").
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

out_dir <- file.path("outputs", "alt_estrutura_espacial", "construct_completo")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Validação cruzada: valores de K, repetições, proporção dos loci usada para treinar o modelo, iterações e núcleos.
Ks_xval <- 1:6

n_reps <- 8

train_prop <- 0.9

n_iter_xval <- 5000

n_nucleos <- 4

# Modelos finais: valores de K, cadeias e iterações.
Ks_final <- 1:4

n_chains <- 3

n_iter_final <- 10000

# Escreve no log a hora e o que está acontecendo.
avisar <- function(...) {
  cat("[", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), "] ", ..., "\n", sep = "")
}

avisar("Início")

# A matriz de genótipos filtrada (0, 1, 2 e NA) e as coordenadas, na mesma ordem.
genotipes_t <- readRDS(file.path("outputs", "01_estrutura_genetica", "genotipes_t.rds"))

kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

# O conStruct trabalha com a frequência dos alelos por localidade. Para cada localidade, a média dos genótipos dividida por 2, sem contar os dados faltantes.
localidades <- unique(kentropyx_RAD_coor$loc_id)

freqs <- matrix(NA, nrow = length(localidades), ncol = ncol(genotipes_t), dimnames = list(localidades, colnames(genotipes_t)))

for (loc in localidades) {
  freqs[loc, ] <- colMeans(genotipes_t[kentropyx_RAD_coor$loc_id == loc, , drop = FALSE], na.rm = TRUE) / 2
}

# Onde todos os indivíduos da localidade têm dado faltante, a média não existe: fica NA.
freqs[is.nan(freqs)] <- NA

dim(freqs)

# Coordenadas de cada localidade (média dos indivíduos) e distância geográfica entre elas, em km.
coords <- matrix(NA, nrow = length(localidades), ncol = 2, dimnames = list(localidades, c("long_wgs", "lat_wgs")))

for (loc in localidades) {
  coords[loc, ] <- colMeans(kentropyx_RAD_coor[kentropyx_RAD_coor$loc_id == loc, c("long_wgs", "lat_wgs")])
}

head(coords)

geoDist <- rdist.earth(coords, miles = FALSE)

# 1. Validação cruzada ---------------------------------------------------------------------------
# Em cada repetição, uma parte dos loci (train_prop) treina os modelos e o resto testa. Os modelos espaciais e não espaciais, para cada K, são comparados pela precisão com que preveem os loci de teste.
# As repetições rodam em paralelo, como na vinheta de comparação de modelos do pacote: o cluster é criado antes e fechado depois.
prefixo_xval <- file.path(out_dir, "xval")

arquivo_xval <- paste0(prefixo_xval, ".xval.results.Robj")

if (file.exists(arquivo_xval)) {

  avisar("Validação cruzada já rodada; carregando ", arquivo_xval)

  load(arquivo_xval)

} else {

  avisar("Validação cruzada: começou (K = ", paste(range(Ks_xval), collapse = " a "), ", ", n_reps, " repetições, ", n_iter_xval, " iterações, ", n_nucleos, " núcleos)")

  # A divisão dos loci entre treino e teste é sorteada. A semente fixa o sorteio, para o resultado ser o mesmo a cada rodada.
  set.seed(2024)

  cl <- makeCluster(n_nucleos, type = "FORK")

  registerDoParallel(cl)

  x.val <- x.validation(train.prop = train_prop, n.reps = n_reps, K = Ks_xval, freqs = freqs, data.partitions = NULL, geoDist = geoDist, coords = coords, prefix = prefixo_xval, n.iter = n_iter_xval, make.figs = FALSE, save.files = FALSE, parallel = TRUE, n.nodes = n_nucleos)

  stopCluster(cl)

  avisar("Validação cruzada: terminou")
}

# 2. Modelos finais ------------------------------------------------------------------------------
# Um modelo para cada K, com e sem o componente espacial, com várias cadeias. Modelos que já foram rodados são pulados.
for (espacial in c(TRUE, FALSE)) {
  for (k in Ks_final) {

    prefixo <- file.path(out_dir, paste0(ifelse(espacial, "sp", "nsp"), "K", k))

    if (file.exists(paste0(prefixo, "_conStruct.results.Robj"))) {
      avisar(basename(prefixo), " já rodado; pulando")
      next
    }

    avisar(basename(prefixo), ": começou")

    inicio <- Sys.time()

    conStruct(spatial = espacial, K = k, freqs = freqs, geoDist = geoDist, coords = coords, prefix = prefixo, n.chains = n_chains, n.iter = n_iter_final, make.figs = FALSE, save.files = TRUE)

    avisar(basename(prefixo), ": terminou em ", round(difftime(Sys.time(), inicio, units = "mins"), 1), " min")
  }
}

# 3. Resumo --------------------------------------------------------------------------------------
avisar("Resumo: começou")

# Validação cruzada. Os valores que o x.validation devolve já vêm padronizados dentro de cada repetição: o melhor modelo da repetição recebe 0 e os outros, valores negativos.
# Uma tabela por tipo de modelo (linhas: K; colunas: repetições), como nos arquivos xval_sp_xval_results.txt e xval_nsp_xval_results.txt.
# Em cada repetição, $sp e $nsp são listas com um valor por K; unlist() as transforma em vetores.
sp_xval <- sapply(x.val, function(repeticao) unlist(repeticao$sp))

nsp_xval <- sapply(x.val, function(repeticao) unlist(repeticao$nsp))

# Média e erro padrão da precisão preditiva por modelo e K. O erro padrão é o desvio padrão dividido pela raiz do número de repetições.
# (A vinheta do pacote divide o desvio padrão pelo número de repetições, sem a raiz; a coluna erro_padrao_vinheta reproduz essa conta para comparação.)
resumir_xval <- function(tabela, modelo) {
  tabela <- matrix(tabela, nrow = length(Ks_xval))
  data.frame(modelo = modelo, K = Ks_xval, media = rowMeans(tabela), erro_padrao = apply(tabela, 1, sd) / sqrt(ncol(tabela)), erro_padrao_vinheta = apply(tabela, 1, sd) / ncol(tabela), n_reps = ncol(tabela))
}

tabela_xval <- rbind(resumir_xval(sp_xval, "espacial"), resumir_xval(nsp_xval, "não espacial"))

tabela_xval

# Modelos finais: para cada modelo e cada cadeia, as proporções de mistura (MAP), a contribuição de cada camada e a log-posterior ao longo das iterações (para conferir a convergência).
modelos <- list()

for (espacial in c(TRUE, FALSE)) {
  for (k in Ks_final) {

    nome <- paste0(ifelse(espacial, "sp", "nsp"), "K", k)

    prefixo <- file.path(out_dir, nome)

    if (!file.exists(paste0(prefixo, "_conStruct.results.Robj"))) {
      next
    }

    # Cada arquivo guarda um objeto: conStruct.results (uma entrada por cadeia) e data.block.
    load(paste0(prefixo, "_conStruct.results.Robj"))

    load(paste0(prefixo, "_data.block.Robj"))

    cadeias <- list()

    for (cadeia in names(conStruct.results)) {
      resultado <- conStruct.results[[cadeia]]
      cadeias[[cadeia]] <- list(mistura = resultado$MAP$admix.proportions, contribuicao = calculate.layer.contribution(resultado, data.block), lpd = resultado$posterior$lpd)
    }

    modelos[[nome]] <- list(espacial = espacial, K = k, cadeias = cadeias)
  }
}

resumo <- list(coords = coords, xval = tabela_xval, xval_sp = sp_xval, xval_nsp = nsp_xval, modelos = modelos, parametros = list(Ks_xval = Ks_xval, n_reps = n_reps, train_prop = train_prop, n_iter_xval = n_iter_xval, Ks_final = Ks_final, n_chains = n_chains, n_iter_final = n_iter_final))

saveRDS(resumo, file.path(out_dir, "construct_completo_resumo.rds"))

cat("Salvo em: ", file.path(out_dir, "construct_completo_resumo.rds"), "\n", sep = "")

avisar("Resumo: terminou")

avisar("Fim")
