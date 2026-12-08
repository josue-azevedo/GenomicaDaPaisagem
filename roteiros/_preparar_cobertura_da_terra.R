# Prepara os rasters de fração de floresta, no presente e no futuro, na grade do clima do tutorial (dados/clima/bioclim_presente.tif).
# Não é um roteiro do tutorial. Só precisa ser rodado uma vez. Baixa os mapas globais de cobertura da terra (cerca de 65 MB cada) para uma pasta fora do repositório.
# O resultado são arquivos pequenos, um por cenário, que vão para a pasta dados/cobertura_da_terra.
#
# Fonte: projeções globais de cobertura da terra a 1 km de Chen, Li & Liu (2022, Scientific Data 9:125, https://doi.org/10.1038/s41597-022-01208-6),
# de 2015 a 2100, de 5 em 5 anos, nos cenários SSP-RCP. Usamos a versão reclassificada em 12 classes do projeto OneSTOP
# (Zenodo, https://doi.org/10.5281/zenodo.17655743), com um GeoTIFF por ano e cenário, em projeção de áreas iguais (EPSG:6933).
#
# Para rodar, com o R na pasta do projeto, passando a pasta onde ficam (ou vão ficar) os mapas globais:
#   Rscript roteiros/_preparar_cobertura_da_terra.R CAMINHO/PARA/cobertura_global

# Instalação (rodar só uma vez): install.packages("terra")
library(terra)   # rasters

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros").
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# Pasta dos mapas globais: o primeiro argumento do Rscript. Quem usar source() pode definir pasta_cobertura_global antes.
argumentos <- commandArgs(trailingOnly = TRUE)

if (length(argumentos) >= 1) {
  pasta_cobertura_global <- argumentos[1]
}

if (!exists("pasta_cobertura_global")) {
  stop("Informe a pasta dos mapas globais de cobertura da terra: Rscript roteiros/_preparar_cobertura_da_terra.R CAMINHO/PARA/cobertura_global")
}

dir.create(pasta_cobertura_global, recursive = TRUE, showWarnings = FALSE)

out_dir <- file.path("dados", "cobertura_da_terra")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

servidor_cobertura <- "https://zenodo.org/records/17655743/files"

# Classes de floresta na versão reclassificada: da 2 à 5 (2 = latifoliada perene; 3 = latifoliada decídua; 4 e 5 = coníferas, quase ausentes na região).
classes_floresta <- c(2, 5)

# Os cenários, com o nome que eles têm nos arquivos do Zenodo.
cenarios <- c(ssp370 = "SSP3_RCP70", ssp585 = "SSP5_RCP85")

# As quatro camadas: o presente (2015, o primeiro ano do produto) e os três períodos do clima.
# O produto tem um mapa a cada 5 anos; para cada período usamos o ano mais próximo do fim dele.
anos <- c(atual = 2015, p2011_2040 = 2040, p2041_2070 = 2070, p2071_2100 = 2100)

# O raster do presente serve de molde: mesma projeção, mesma extensão, mesmo tamanho de célula.
molde <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

molde

# Baixa um mapa global, se ainda não estiver na pasta. A conexão pode cair no meio do arquivo: o "-C -" do curl continua de onde parou.
baixar <- function(nome_zenodo) {

  arquivo_global <- file.path(pasta_cobertura_global, nome_zenodo)

  if (file.exists(arquivo_global)) {
    return(arquivo_global)
  }

  cat("Baixando o mapa global (cerca de 65 MB): ", nome_zenodo, "\n", sep = "")

  temporario <- paste0(arquivo_global, ".parcial")

  for (tentativa in 1:10) {
    resultado <- tryCatch(download.file(paste0(servidor_cobertura, "/", nome_zenodo, "?download=1"), temporario, mode = "wb", method = "curl", extra = "-L -C - --retry 5 --retry-delay 5", quiet = TRUE), error = function(e) 1, warning = function(w) 1)
    if (identical(as.integer(resultado), 0L)) break
    cat("Download interrompido; tentativa ", tentativa, " de 10. Continuando de onde parou...\n", sep = "")
  }

  if (!identical(as.integer(resultado), 0L)) {
    stop("Não foi possível baixar ", nome_zenodo, ". Confira a internet e rode de novo: o download continua de onde parou.")
  }

  # Em pastas sincronizadas (Dropbox, OneDrive), renomear às vezes falha; nesse caso, copia e apaga o temporário.
  if (!file.rename(temporario, arquivo_global)) {
    file.copy(temporario, arquivo_global, overwrite = TRUE)
    unlink(temporario)
  }

  if (!file.exists(arquivo_global)) {
    stop("O mapa ", nome_zenodo, " foi baixado, mas não ficou na pasta com o nome final. Rode de novo.")
  }

  arquivo_global
}

# Fração de floresta (0 a 1) de um mapa global, na grade do molde.
preparar_floresta <- function(nome_zenodo) {

  global <- rast(baixar(nome_zenodo))

  # O retângulo do molde, levado para a projeção do mapa global, com folga de 50 km, é usado no recorte.
  retangulo <- project(as.polygons(ext(molde) + 50000, crs = crs(molde)), crs(global))

  recorte <- crop(global, retangulo)

  # 1 = floresta; 0 = qualquer outra classe.
  floresta01 <- ifel(recorte >= classes_floresta[1] & recorte <= classes_floresta[2], 1, 0)

  # project(method = "average"): cada célula do molde recebe a média das células de 1 km que caem nela, isto é, a fração de floresta.
  fracao <- project(floresta01, molde[[1]], method = "average")

  # Deixar sem valor as mesmas células que estão sem valor no molde.
  mask(fracao, molde[[1]])
}

# Exemplo do que o laço faz, com o mapa do presente: as classes que aparecem no recorte e a fração de floresta.
exemplo <- rast(baixar("global_PFT_2015_recl.tif"))

exemplo

freq(crop(exemplo, project(as.polygons(ext(molde), crs = crs(molde)), crs(exemplo))))

floresta_2015 <- preparar_floresta("global_PFT_2015_recl.tif")

floresta_2015

# Mapa de conferência (com Rscript, vai para o arquivo Rplots.pdf, que pode ser apagado).
if (interactive()) {
  plot(floresta_2015, main = "Fração de floresta em 2015")
}

# Para cada cenário: as quatro camadas, num arquivo só.
for (cenario in names(cenarios)) {

  camadas <- list()

  for (camada in names(anos)) {

    if (anos[camada] == 2015) {
      nome_zenodo <- "global_PFT_2015_recl.tif"
    } else {
      nome_zenodo <- paste0("global_PFT_", cenarios[cenario], "_", anos[camada], "_recl.tif")
    }

    cat(cenario, " ", camada, ": ", nome_zenodo, "\n", sep = "")

    camadas[[camada]] <- preparar_floresta(nome_zenodo)
  }

  floresta <- rast(camadas)

  names(floresta) <- names(anos)

  arquivo_saida <- file.path(out_dir, paste0("fracao_floresta_", cenario, ".tif"))

  writeRaster(floresta, arquivo_saida, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")

  cat("Salvo em: ", arquivo_saida, "\n", sep = "")
}
