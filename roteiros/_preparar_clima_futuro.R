# Prepara os rasters de clima futuro usados no roteiro de desajuste genômico, a partir das camadas globais do CHELSA V2.1.
# Não é um roteiro do tutorial. Só precisa ser rodado uma vez, por quem tem as camadas globais do CHELSA no computador.
# O resultado são arquivos pequenos, na mesma grade do raster do presente (dados/clima/bioclim_presente.tif), que vão para a pasta dados/clima.

# Instalação (rodar só uma vez): install.packages("terra")
library(terra)   # rasters

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros").
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# Pasta onde estão as camadas do CHELSA V2.1, com os nomes do servidor (CHELSA_bio04_1981-2010_V.2.1.tif no presente; CHELSA_mpi-esm1-2-hr_ssp585_bio04_2071-2100_V.2.1.tif no futuro). A busca inclui as subpastas.
pasta_chelsa <- "CAMINHO/PARA/chelsa_V2/GLOBAL/climatologies"

# As quatro variáveis do tutorial, o período e os cenários.
variaveis <- c(4, 5, 15, 18)

periodo <- "2071-2100"

cenarios <- c("ssp370", "ssp585")

# O raster do presente serve de molde: mesma projeção, mesma extensão, mesmo tamanho de célula.
molde <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

molde

# Todos os arquivos .tif da pasta do CHELSA.
arquivos <- list.files(pasta_chelsa, pattern = "\\.tif$", recursive = TRUE, full.names = TRUE)

length(arquivos)

# Função que leva uma camada global para a grade do molde.
para_a_grade <- function(arquivo) {

  camada <- rast(arquivo)

  # Recorte folgado, em graus, em volta da área do molde, para não reprojetar o mundo inteiro.
  area_graus <- ext(project(as.polygons(ext(molde), crs = crs(molde)), "EPSG:4326")) + 2

  camada <- crop(camada, area_graus)

  # Reprojetar para a grade do molde. Como a célula do molde é bem maior que a do CHELSA, cada célula nova é a média das células originais que caem dentro dela.
  camada <- project(camada, molde, method = "average")

  # Deixar sem valor as mesmas células que estão sem valor no molde.
  mask(camada, molde[[1]])
}

# Conferência com o presente: a mesma função aplicada a uma camada de 1981-2010 tem de dar quase o mesmo que o raster do tutorial.
arquivo_presente <- grep("CHELSA_bio04_1981-2010", arquivos, value = TRUE)[1]

arquivo_presente

if (!is.na(arquivo_presente)) {
  teste <- para_a_grade(arquivo_presente)
  comparacao <- na.omit(cbind(values(teste), values(molde[["bio_4"]])))
  cat("Correlação com o bio_4 do tutorial: ", round(cor(comparacao[, 1], comparacao[, 2]), 4), "\n", sep = "")
  cat("Intervalo no teste: ", paste(round(range(comparacao[, 1]), 1), collapse = " a "), "; no tutorial: ", paste(round(range(comparacao[, 2]), 1), collapse = " a "), "\n", sep = "")
}

# Para cada cenário e cada variável: levar para a grade todos os modelos climáticos disponíveis e tirar a média entre eles.
for (cenario in cenarios) {

  camadas_cenario <- list()

  for (v in variaveis) {

    # Arquivos dessa variável, desse período e desse cenário (um por modelo climático). No nome, o número da variável tem sempre dois dígitos (bio04).
    arquivos_v <- grep(paste0("CHELSA_.*_", cenario, "_bio", sprintf("%02d", v), "_", periodo, "_"), arquivos, value = TRUE)

    cat(cenario, " bio_", v, ": ", length(arquivos_v), " modelos\n", sep = "")

    if (length(arquivos_v) == 0) {
      stop("Nenhum arquivo encontrado para bio", v, ", ", periodo, ", ", cenario, ".")
    }

    modelos <- rast(lapply(arquivos_v, para_a_grade))

    media <- mean(modelos, na.rm = TRUE)

    names(media) <- paste0("bio_", v)

    camadas_cenario[[paste0("bio_", v)]] <- media
  }

  futuro <- rast(camadas_cenario)

  arquivo_saida <- file.path("dados", "clima", paste0("bioclim_", gsub("-", "_", periodo), "_", cenario, ".tif"))

  writeRaster(futuro, arquivo_saida, overwrite = TRUE)

  cat("Salvo em: ", arquivo_saida, "\n", sep = "")
}
