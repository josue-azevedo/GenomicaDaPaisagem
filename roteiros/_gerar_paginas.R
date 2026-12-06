# Gera, para cada roteiro da pasta "roteiros", duas coisas: a página (pasta "paginas"), com o texto, o código e a saída de cada comando, e a versão enxuta do script (pasta "scripts_enxutos"), sem o texto longo.
# Rode este arquivo sempre que mudar um roteiro. Assim a página e o script enxuto nunca ficam diferentes do roteiro.
# Instalação (rodar só uma vez): install.packages("rmarkdown")

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Deixe SEM # só a linha do seu computador.
base_dir <- "/Users/josue/Library/CloudStorage/Dropbox/5Professor_UFAM/INCT/GenomicaDaPaisagem"

# base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Entram os roteiros principais (nome começando com número), as páginas de alternativa (nome começando com "alt_") e a página inicial do site (index.R).
roteiros <- list.files("roteiros", pattern = "^(index|[0-9]+_.*|alt_.*)\\.R$", full.names = TRUE)

# Uma geração interrompida no meio pode deixar arquivos temporários (.spin.R) na pasta. Eles não são roteiros.
roteiros <- roteiros[!grepl("\\.spin\\.R$", roteiros)]

roteiros

dir.create("paginas", showWarnings = FALSE)

dir.create("scripts_enxutos", showWarnings = FALSE)

# Nas páginas, não mostrar as mensagens e os avisos que os pacotes soltam ao carregar. Erros continuam interrompendo a geração.
knitr::opts_chunk$set(message = FALSE, warning = FALSE)

for (roteiro in roteiros) {

  # 1. A página. O R roda o roteiro inteiro, do início ao fim, e guarda o que cada comando mostra.
  rmarkdown::render(roteiro, output_dir = "paginas", knit_root_dir = base_dir, quiet = TRUE)

  cat("Salvo em: ", file.path("paginas", sub("\\.R$", ".html", basename(roteiro))), "\n", sep = "")

  # 2. O script enxuto. No roteiro, as linhas que começam com #' são o texto da página e as que começam com #+ são ajustes de figura.
  linhas <- readLines(roteiro, encoding = "UTF-8")

  titulo <- sub("^#' title: *\"?(.*?)\"? *$", "\\1", linhas[grepl("^#' title:", linhas)][1])

  # Os títulos de seção viram comentários com barras, para o script continuar dividido em partes.
  # Linhas dentro de um bloco de código de exemplo (entre ```) não contam como título.
  dentro_de_bloco <- cumsum(grepl("^#' ```", linhas)) %% 2 == 1

  secoes <- grepl("^#' #+ ", linhas) & !dentro_de_bloco

  barra <- paste0("# ", strrep("-", 71))

  linhas[secoes] <- paste("", barra, paste0("# ", sub("^#' #+ ", "", linhas[secoes])), barra, sep = "\n")

  # Tirar o texto longo e os ajustes de figura. Cada título acima virou várias linhas dentro de um elemento só; aqui voltam a ser linhas separadas.
  linhas <- linhas[!grepl("^#'|^#\\+", linhas)]

  linhas <- unlist(strsplit(paste(linhas, collapse = "\n"), "\n"))

  # Tirar os títulos de seções que só tinham texto (nenhum comando até o título seguinte).
  eh_barra <- linhas == barra

  inicio_titulo <- which(eh_barra & c(eh_barra[-(1:2)], FALSE, FALSE))

  manter <- rep(TRUE, length(linhas))

  for (i in inicio_titulo) {
    resto <- linhas[seq_along(linhas) > i + 2]
    resto <- resto[resto != ""]
    if (length(resto) == 0 || resto[1] == barra) manter[i:(i + 2)] <- FALSE
  }

  linhas <- linhas[manter]

  # Onde sobraram várias linhas em branco seguidas, deixar uma só.
  vazia <- linhas == ""

  linhas <- linhas[!(vazia & c(TRUE, head(vazia, -1)))]

  # Páginas que só têm texto (as que ainda estão em construção) não geram script.
  if (!any(grepl("^[^#]", linhas))) next

  cabecalho <- c(paste0("# ", titulo), "# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.", "")

  writeLines(c(cabecalho, linhas), file.path("scripts_enxutos", basename(roteiro)), useBytes = TRUE)

  cat("Salvo em: ", file.path("scripts_enxutos", basename(roteiro)), "\n", sep = "")
}
