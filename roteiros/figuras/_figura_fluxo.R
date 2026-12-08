# Figuras do fluxo geral do tutorial: as seis caixas com os passos, com uma delas em destaque em cada roteiro.
# Não é um roteiro do tutorial. Só precisa ser rodado de novo se os passos mudarem.
# As figuras são gravadas em formato SVG, que é um arquivo de texto com a descrição do desenho. Por isso não é preciso nenhum pacote: o desenho é escrito linha por linha.

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros"). Se não estiver, vá para ela antes, com setwd().
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# As caixas, na ordem. Cada uma tem até três linhas de título e uma linha de detalhe, em cinza. A primeira caixa não é um roteiro; as outras são os roteiros 1 a 5.
caixas <- list(
  list(titulo = "Tabela de SNPs", detalhe = "VCF, formato 012"),
  list(titulo = c("1. Estrutura", "genética"), detalhe = "sNMF, PCA"),
  list(titulo = c("2. Associação", "genoma-ambiente"), detalhe = "RDA, LFMM"),
  list(titulo = c("3. Genótipos", "adaptados ao clima"), detalhe = "RDA, k-means"),
  list(titulo = c("4. Desajuste", "genômico"), detalhe = "RDA, GF, LEA"),
  list(titulo = c("5. Distribuição,", "dispersão e", "resgate evolutivo"), detalhe = NULL)
)

# Medidas do desenho, em pixels: largura e altura de cada caixa, espaço entre elas e margem.
largura <- 132

altura <- 78

espaco <- 20

margem <- 4

topo <- 20

# Função que escreve o desenho com uma das caixas em destaque (0 = nenhuma) e grava o arquivo.
desenhar_fluxo <- function(destaque, arquivo) {

  linhas <- c(
    '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 900 118" width="900" role="img" aria-label="Fluxo geral do tutorial: da tabela de SNPs ao resgate evolutivo">',
    '  <defs>',
    '    <marker id="seta" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto">',
    '      <path d="M0,0 L10,5 L0,10 z" fill="#555"/>',
    '    </marker>',
    '  </defs>',
    '  <g font-family="Helvetica, Arial, sans-serif" font-size="13" fill="#222" text-anchor="middle">'
  )

  for (i in 1:length(caixas)) {

    # Posição da caixa: a borda esquerda e o centro, onde o texto é ancorado.
    esquerda <- margem + (i - 1) * (largura + espaco)

    centro <- esquerda + largura / 2

    # A caixa em destaque é a do roteiro: a primeira caixa é a tabela de SNPs, então o roteiro 1 é a caixa 2.
    em_destaque <- (i - 1) == destaque

    if (em_destaque) {
      linhas <- c(linhas, paste0('    <rect x="', esquerda, '" y="', topo, '" width="', largura, '" height="', altura, '" rx="6" fill="#dfeadf" stroke="#2f6b4c" stroke-width="2"/>'))
    } else {
      linhas <- c(linhas, paste0('    <rect x="', esquerda, '" y="', topo, '" width="', largura, '" height="', altura, '" rx="6" fill="#fff" stroke="#555"/>'))
    }

    # Todas as linhas de texto da caixa, uma embaixo da outra (17 pixels entre elas), com o bloco centrado na altura da caixa.
    textos <- c(caixas[[i]]$titulo, caixas[[i]]$detalhe)

    primeira <- topo + altura / 2 + 5 - 17 * (length(textos) - 1) / 2

    for (j in 1:length(textos)) {

      eh_detalhe <- j > length(caixas[[i]]$titulo)

      estilo <- ""

      if (eh_detalhe) {
        estilo <- ' fill="#555"'
      } else if (em_destaque) {
        estilo <- ' font-weight="bold"'
      }

      linhas <- c(linhas, paste0('    <text x="', centro, '" y="', primeira + 17 * (j - 1), '"', estilo, '>', textos[j], '</text>'))
    }
  }

  # As setas entre as caixas.
  linhas <- c(linhas, '  </g>', '  <g stroke="#555" stroke-width="1.5" marker-end="url(#seta)">')

  for (i in 1:(length(caixas) - 1)) {
    inicio <- margem + i * largura + (i - 1) * espaco + 1
    linhas <- c(linhas, paste0('    <line x1="', inicio, '" y1="59" x2="', inicio + espaco - 3, '" y2="59"/>'))
  }

  linhas <- c(linhas, '  </g>', '</svg>')

  # Gravar em UTF-8, para os acentos saírem certos em qualquer sistema.
  conexao <- file(arquivo, encoding = "UTF-8")

  writeLines(linhas, conexao)

  close(conexao)

  cat("Salvo em: ", arquivo, "\n", sep = "")
}

# Um exemplo: a figura sem destaque, usada na página inicial.
desenhar_fluxo(destaque = 0, arquivo = file.path("roteiros", "figuras", "fluxo_geral_0.svg"))

# Uma figura para cada roteiro, com a caixa dele em destaque. A do roteiro 1 se chama só fluxo_geral.svg.
desenhar_fluxo(destaque = 1, arquivo = file.path("roteiros", "figuras", "fluxo_geral.svg"))

for (roteiro in 2:4) {
  desenhar_fluxo(destaque = roteiro, arquivo = file.path("roteiros", "figuras", paste0("fluxo_geral_", roteiro, ".svg")))
}
