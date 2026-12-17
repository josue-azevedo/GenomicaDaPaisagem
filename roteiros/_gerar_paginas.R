# Gera, para cada roteiro da pasta "roteiros", duas coisas: a página (pasta "paginas"), com o texto, o código e a saída de cada comando, e a versão enxuta do script (pasta "scripts_enxutos"), sem o texto longo.
# Rode este arquivo sempre que mudar um roteiro. Assim a página e o script enxuto nunca ficam diferentes do roteiro.
# Instalação (rodar só uma vez): install.packages("rmarkdown")

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros"). Se não estiver, vá para ela antes, com setwd().
base_dir <- getwd()

if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# Entram os roteiros principais (nome começando com número), as páginas de alternativa (nome começando com "alt_") e a página inicial do site (index.R).
roteiros <- list.files("roteiros", pattern = "^(index|[0-9]+_.*|alt_.*)\\.R$", full.names = TRUE)

# Uma geração interrompida no meio pode deixar arquivos temporários (.spin.R) na pasta. Eles não são roteiros.
roteiros <- roteiros[!grepl("\\.spin\\.R$", roteiros)]

roteiros

dir.create("paginas", showWarnings = FALSE)

dir.create("scripts_enxutos", showWarnings = FALSE)

# Navegação entre roteiros. Juntamos o arquivo e o título de cada roteiro principal (os que começam com número) numa lista, e ela entra em todas as páginas junto com o código de roteiros/_navegacao.js. É isso que põe os roteiros no índice lateral e os links de anterior e próximo no fim da página.
principais <- roteiros[grepl("^[0-9]+_", basename(roteiros))]

itens <- character(0)

for (roteiro in principais) {
  linhas <- readLines(roteiro, encoding = "UTF-8")
  titulo <- sub("^#' title: *\"?(.*?)\"? *$", "\\1", linhas[grepl("^#' title:", linhas)][1])
  itens <- c(itens, paste0('{arquivo: "', sub("\\.R$", ".html", basename(roteiro)), '", titulo: "', titulo, '"}'))
}

navegacao <- file.path(tempdir(), "navegacao.html")

# Logo do INCT-GB para o topo do índice lateral de todas as páginas. A imagem entra embutida no próprio código, para a página não depender de um arquivo à parte.
logo_do_inct <- knitr::image_uri(file.path("roteiros", "figuras", "logo_inct_gb_pequeno.png"))

writeLines(c("<script>", paste0("var roteiros_do_tutorial = [", paste(itens, collapse = ", "), "];"), paste0('var logo_do_inct = "', logo_do_inct, '";'), readLines(file.path("roteiros", "_navegacao.js"), encoding = "UTF-8"), "</script>"), navegacao, useBytes = TRUE)

# Nas páginas, não mostrar as mensagens e os avisos que os pacotes soltam ao carregar. Erros continuam interrompendo a geração.
knitr::opts_chunk$set(message = FALSE, warning = FALSE)

# Roteiros que deram erro (por exemplo, por faltar um pacote). O gerador anota e segue para o próximo, em vez de parar.
falhas <- character(0)

for (roteiro in roteiros) {

  # 1. A página. O R roda o roteiro inteiro, do início ao fim, e guarda o que cada comando mostra.
  resultado <- tryCatch(rmarkdown::render(roteiro, output_dir = "paginas", knit_root_dir = base_dir, quiet = TRUE, output_options = list(includes = rmarkdown::includes(in_header = navegacao))), error = function(erro) erro)

  if (inherits(resultado, "error")) {
    falhas <- c(falhas, paste0(basename(roteiro), ": ", conditionMessage(resultado)))
    cat("NÃO GERADO: ", basename(roteiro), "\n", sep = "")
    next
  }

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

# Resumo do que não foi gerado, com a mensagem de erro de cada um.
if (length(falhas) > 0) {
  cat("\nRoteiros que não foram gerados:\n", paste0("- ", falhas, collapse = "\n"), "\n", sep = "")
} else {
  cat("\nTodas as páginas foram geradas.\n")
}
