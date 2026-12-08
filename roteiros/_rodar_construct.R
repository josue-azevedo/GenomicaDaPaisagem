# Roda o conStruct para a página de alternativa "Estrutura genética com modelos espaciais".
# Não é um roteiro do tutorial. O conStruct leva de minutos a horas por modelo, então é rodado à parte, uma vez, e a página só lê os resultados.
# Usa o que o roteiro 1 gravou (outputs/01_estrutura_genetica/genotipes_t.rds).

# Instalação (rodar só uma vez): install.packages(c("conStruct", "fields"))
library(conStruct)   # conStruct
library(fields)      # distância geográfica entre pontos

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros").
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

out_dir <- file.path("outputs", "alt_estrutura_espacial", "construct")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Valores de K e número de iterações de cada modelo.
Ks <- 1:6

n_iter <- 3000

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

# Um modelo para cada K, com e sem o componente espacial. Modelos que já foram rodados são pulados.
for (espacial in c(TRUE, FALSE)) {
  for (k in Ks) {

    prefixo <- file.path(out_dir, paste0(ifelse(espacial, "sp", "nsp"), "K", k))

    if (file.exists(paste0(prefixo, "_conStruct.results.Robj"))) {
      next
    }

    inicio <- Sys.time()

    conStruct(spatial = espacial, K = k, freqs = freqs, geoDist = geoDist, coords = coords, prefix = prefixo, n.chains = 1, n.iter = n_iter, make.figs = FALSE, save.files = TRUE)

    cat(basename(prefixo), " pronto em ", round(difftime(Sys.time(), inicio, units = "mins"), 1), " min\n", sep = "")
  }
}

# Resumo de todos os modelos num arquivo só, para a página ler: proporções de mistura por localidade e contribuição de cada camada.
resumo <- list(coords = coords, modelos = list())

for (espacial in c(TRUE, FALSE)) {
  for (k in Ks) {

    nome <- paste0(ifelse(espacial, "sp", "nsp"), "K", k)

    prefixo <- file.path(out_dir, nome)

    if (!file.exists(paste0(prefixo, "_conStruct.results.Robj"))) {
      next
    }

    # Cada arquivo guarda um objeto: conStruct.results e data.block.
    load(paste0(prefixo, "_conStruct.results.Robj"))

    load(paste0(prefixo, "_data.block.Robj"))

    resumo$modelos[[nome]] <- list(espacial = espacial, K = k, mistura = conStruct.results[[1]]$MAP$admix.proportions, contribuicao = calculate.layer.contribution(conStruct.results[[1]], data.block), posterior = tryCatch(max(conStruct.results[[1]]$posterior$lpd), error = function(erro) NA))
  }
}

saveRDS(resumo, file.path(out_dir, "construct_resumo.rds"))

cat("Salvo em: ", file.path(out_dir, "construct_resumo.rds"), "\n", sep = "")
