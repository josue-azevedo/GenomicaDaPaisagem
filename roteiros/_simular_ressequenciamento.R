# Simula um conjunto de dados de ressequenciamento de genoma completo, com baixa cobertura, parecido com o que se esperaria para Kentropyx calcarata.
# Não é um roteiro do tutorial. Ele inventa um genoma de referência pequeno e as leituras (arquivos FASTQ) de cada indivíduo, como as que um sequenciador entregaria. Depois dele vem o script _pipeline_ressequenciamento.sh, que leva as leituras até o arquivo VCF com os comandos do Guia de processamento de dados genômicos do INCT-GB.
# Usa o que os roteiros 1 e 2 gravaram: os mesmos 66 indivíduos, as mesmas localidades, os grupos genéticos do sNMF e o clima de cada população. Rode os roteiros 1 e 2 antes.
# As leituras gravadas aqui são inventadas. Nenhum dado real de sequenciamento entra ou sai deste script.

# Este arquivo deve ser rodado com o R já na pasta do projeto (a que contém as pastas "dados" e "roteiros").
if (!dir.exists("roteiros") | !dir.exists("dados")) {
  stop("O R não está na pasta do projeto. Use setwd() para ir até ela e rode de novo.")
}

# O que pode ser mudado -------------------------------------------------------

# Cobertura média por indivíduo: quantas leituras, em média, cobrem cada posição do genoma. Troque por 15 ou 30 para ver o que muda com mais cobertura.
cobertura_media <- 4

# Tamanho do "genoma" simulado: 20 trechos (scaffolds) de 1 milhão de bases, com 1.500 posições variáveis em cada um.
n_scaffolds <- 20

tamanho_scaffold <- 1e6

snps_por_scaffold <- 1500

# Escala, em bases, da ligação entre SNPs vizinhos: quanto maior, mais longe a associação entre eles se mantém.
escala_ligacao <- 10000

# Tamanho de cada leitura, em bases, e tamanho médio do fragmento de DNA de onde sai cada par de leituras.
tamanho_leitura <- 150

tamanho_fragmento <- 350

# Erro de sequenciamento por base lida.
erro <- 0.001

# A simulação depende de sorteios. Com a mesma semente, o resultado é sempre o mesmo.
set.seed(2024)

# O gabarito da simulação (pequeno) fica na pasta de dados do projeto.
pasta_saida <- file.path("dados", "ressequenciamento_simulado")

dir.create(pasta_saida, recursive = TRUE, showWarnings = FALSE)

# O genoma de referência e as leituras são arquivos grandes (alguns gigabytes) e passageiros. Ficam fora da pasta do projeto, numa pasta de trabalho na pasta pessoal do computador. Troque se quiser outro lugar.
pasta_trabalho <- file.path(path.expand("~"), "ressequenciamento_simulado")

dir.create(pasta_trabalho, recursive = TRUE, showWarnings = FALSE)

# O que se conhece da espécie ---------------------------------------------------

# Matriz de genótipos do roteiro 1 (RAD-seq), só para medir quanto os grupos genéticos diferem entre si.
genotipes_t <- readRDS(file.path("outputs", "01_estrutura_genetica", "genotipes_t.rds"))

# Proporções de ancestralidade de cada indivíduo nos seis grupos do sNMF.
qmatrix <- read.csv(file.path("outputs", "01_estrutura_genetica", "qmatrix_Ken_calcarata.csv"), row.names = 1)

qmatrix <- as.matrix(qmatrix[rownames(genotipes_t), ])

# Coordenadas e localidade (loc_id) de cada indivíduo, na mesma ordem.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Clima padronizado de cada população, do roteiro 2, repetido para cada indivíduo da população.
Env <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))$Env

env_ind <- as.matrix(Env[kentropyx_RAD_coor$loc_id, ])

n_ind <- nrow(qmatrix)

n_grupos <- ncol(qmatrix)

# Frequência do alelo em cada grupo genético, em cada SNP real: a combinação de frequências que melhor reproduz os genótipos dadas as proporções de ancestralidade (mínimos quadrados).
genotipes_cheia <- apply(genotipes_t, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })

freq_grupos_real <- t(solve(crossprod(qmatrix), crossprod(qmatrix, genotipes_cheia / 2)))

freq_grupos_real <- pmin(pmax(freq_grupos_real, 0), 1)

# O genoma simulado -----------------------------------------------------------

n_snps <- n_scaffolds * snps_por_scaffold

scaffold <- rep(paste0("scaffold_", 1:n_scaffolds), each = snps_por_scaffold)

# Posições sorteadas ao longo de cada scaffold, em ordem crescente.
posicao <- unlist(lapply(1:n_scaffolds, function(i) sort(sample(tamanho_scaffold, snps_por_scaffold))))

# Frequências por grupo: 70% dos SNPs simulados copiam o padrão de um SNP real sorteado (assim os grupos diferem entre si como nos dados reais); 30% são variantes raras, presentes em um grupo só, que o RAD-seq filtrado não mostra mas o genoma completo traz.
freq_grupos <- freq_grupos_real[sample(nrow(freq_grupos_real), n_snps, replace = TRUE), ]

raros <- sample(n_snps, round(0.3 * n_snps))

freq_grupos[raros, ] <- 0

freq_grupos[cbind(raros, sample(n_grupos, length(raros), replace = TRUE))] <- runif(length(raros), 0.02, 0.2)

# Regiões sob seleção pelo clima: oito, duas para cada variável climática, cada uma em um scaffold diferente.
regioes <- data.frame(scaffold = paste0("scaffold_", c(2, 4, 7, 9, 12, 14, 16, 19)), centro = sample(2e5:8e5, 8), variavel = rep(colnames(env_ind), each = 2), efeito = rep(c(2.5, 1.5), 4))

# Peso da seleção em cada SNP: 1 no centro de uma região, caindo com a distância (os vizinhos pegam carona no SNP selecionado).
peso_selecao <- rep(0, n_snps)

regiao_do_snp <- rep(NA, n_snps)

for (i in 1:nrow(regioes)) {
  no_scaffold <- which(scaffold == regioes$scaffold[i])
  # O SNP mais próximo do centro sorteado passa a ser o centro da região.
  regioes$centro[i] <- posicao[no_scaffold][which.min(abs(posicao[no_scaffold] - regioes$centro[i]))]
  peso <- exp(-abs(posicao[no_scaffold] - regioes$centro[i]) / 8000)
  peso[peso < 0.05] <- 0
  peso_selecao[no_scaffold] <- peso
  regiao_do_snp[no_scaffold[peso > 0]] <- i
}

# Falsos SNPs: 1,5% das posições não variam de verdade. Elas estão em trechos repetidos: o genoma de cada indivíduo tem outras duas cópias do trecho, que não estão no genoma de referência e diferem dele naquela posição. As leituras das cópias são mapeadas no mesmo lugar, a profundidade triplica e a diferença entre as cópias parece variação.
duplicado <- seq_len(n_snps) %in% sample(which(peso_selecao == 0), round(0.015 * n_snps))

# Os cromossomos de cada indivíduo ------------------------------------------------

# Cada grupo genético tem um pequeno número de cromossomos fundadores. Cada cromossomo da amostra é um mosaico dos fundadores do grupo de onde ele vem, com trocas ao longo do genoma, como as que a recombinação produz. É isso que cria a ligação entre SNPs vizinhos: num trecho curto existem poucas combinações de alelos.
n_fundadores <- 10

# Cada indivíduo tem dois cromossomos (haplótipos).
n_hap <- 2 * n_ind

ind_do_hap <- rep(1:n_ind, each = 2)

alelos <- matrix(0L, nrow = n_hap, ncol = n_snps)

# Para metade dos SNPs, o alelo alternativo fica nos fundadores do começo da fila; para a outra metade, nos do fim.
lado <- sample(c(TRUE, FALSE), n_snps, replace = TRUE)

for (s in 1:n_snps) {

  if (s == 1 || scaffold[s] != scaffold[s - 1]) {
    # Começo de um scaffold: tudo sorteado de novo.
    # Um valor por fundador, que define a fila dos fundadores dentro de cada grupo e muda devagar ao longo do genoma.
    fila_fundadores <- matrix(rnorm(n_grupos * n_fundadores), nrow = n_grupos)
    # De que grupo vem cada cromossomo neste trecho, sorteado conforme as proporções de ancestralidade do indivíduo, e qual fundador ele copia.
    ancestral <- sapply(ind_do_hap, function(i) sample(n_grupos, 1, prob = qmatrix[i, ]))
    fundador <- sample(n_fundadores, n_hap, replace = TRUE)
    # Um valor por cromossomo, usado só nas regiões sob seleção.
    escondido <- rnorm(n_hap)
  } else {
    distancia <- posicao[s] - posicao[s - 1]
    # Quanto do estado do SNP anterior se mantém: quase tudo se o SNP está perto, quase nada se está longe.
    rho <- exp(-distancia / escala_ligacao)
    fila_fundadores <- rho * fila_fundadores + sqrt(1 - rho^2) * rnorm(n_grupos * n_fundadores)
    escondido <- rho * escondido + sqrt(1 - rho^2) * rnorm(n_hap)
    # Recombinação: o cromossomo passa a copiar outro fundador do mesmo grupo.
    troca <- which(runif(n_hap) > rho)
    fundador[troca] <- sample(n_fundadores, length(troca), replace = TRUE)
    # A ancestralidade troca de bloco, em média, a cada 200 mil bases.
    troca <- which(runif(n_hap) < distancia / 2e5)
    if (length(troca) > 0) {
      ancestral[troca] <- sapply(ind_do_hap[troca], function(i) sample(n_grupos, 1, prob = qmatrix[i, ]))
    }
  }

  # Quantos fundadores de cada grupo carregam o alelo alternativo: a frequência do grupo vezes o número de fundadores, arredondada por sorteio.
  n_com_alelo <- floor(freq_grupos[s, ] * n_fundadores + runif(n_grupos))

  # Quem carrega: os primeiros (ou os últimos) da fila de cada grupo. SNPs vizinhos têm filas parecidas e, por isso, alelos associados.
  ordem <- t(apply(fila_fundadores, 1, rank))

  if (lado[s]) {
    carrega <- ordem <= n_com_alelo
  } else {
    carrega <- ordem > n_fundadores - n_com_alelo
  }

  alelos[, s] <- as.integer(carrega[cbind(ancestral, fundador)])

  # Nas regiões sob seleção, a frequência passa a seguir o clima do lugar onde o indivíduo vive, tanto mais quanto mais perto do centro da região.
  if (peso_selecao[s] > 0) {
    i <- regiao_do_snp[s]
    freq <- pmin(pmax(freq_grupos[s, ancestral], 0.001), 0.999)
    freq <- plogis((1 - peso_selecao[s]) * qlogis(freq) + peso_selecao[s] * regioes$efeito[i] * env_ind[ind_do_hap, regioes$variavel[i]])
    alelos[, s] <- as.integer(pnorm(escondido) < freq)
  }
}

# Nas posições dos trechos repetidos ninguém carrega o alelo alternativo de verdade.
alelos[, duplicado] <- 0L

# Uma inversão ------------------------------------------------------------------

# Um trecho de 500 mil bases do scaffold 10 existe em dois arranjos: o do genoma de referência e o invertido. A frequência do arranjo invertido acompanha a sazonalidade da temperatura (bio_4) do lugar onde o indivíduo vive.
inversao <- data.frame(scaffold = "scaffold_10", inicio = 300001, fim = 800000, variavel = "bio_4", efeito = 1.8)

# Arranjo de cada cromossomo: 1 = invertido, 0 = como no genoma de referência.
arranjo <- rbinom(n_hap, 1, plogis(inversao$efeito * env_ind[ind_do_hap, inversao$variavel]))

# Os dois arranjos não recombinam entre si e por isso acumularam diferenças: em um terço das posições variáveis do trecho, o alelo alternativo existe em todos os cromossomos invertidos e em nenhum dos outros.
na_inversao <- which(scaffold == inversao$scaffold & posicao >= inversao$inicio & posicao <= inversao$fim & !duplicado)

diagnostico <- seq_len(n_snps) %in% sample(na_inversao, round(length(na_inversao) / 3))

alelos[, diagnostico] <- arranjo

# Número de cópias variável -------------------------------------------------------

# Quatro trechos de 5 mil bases aparecem duplicados em parte dos cromossomos (duas cópias seguidas em vez de uma). Em dois deles, a frequência da duplicação acompanha o clima; nos outros dois, acompanha os grupos genéticos.
cnv <- data.frame(scaffold = paste0("scaffold_", c(3, 17, 6, 13)), inicio = c(400001, 620001, 150001, 880001), tipo = c("clima", "clima", "estrutura", "estrutura"), variavel = c("bio_5", "bio_15", NA, NA))

cnv$fim <- cnv$inicio + 5000 - 1

# Uma coluna por trecho: 1 se o cromossomo carrega a duplicação.
duplicacao <- matrix(0L, nrow = n_hap, ncol = nrow(cnv))

for (j in 1:nrow(cnv)) {
  if (cnv$tipo[j] == "clima") {
    freq <- plogis(1.8 * env_ind[ind_do_hap, cnv$variavel[j]])
  } else {
    # Frequência da duplicação em cada grupo genético, sorteada, e a do cromossomo conforme a ancestralidade do indivíduo.
    freq <- as.vector(qmatrix[ind_do_hap, ] %*% sample(c(0.9, 0.7, 0.3, 0.05, 0.05, 0.05)))
  }
  duplicacao[, j] <- rbinom(n_hap, 1, freq)
}

# Genótipo verdadeiro: número de cópias do alelo alternativo (0, 1 ou 2) em cada indivíduo.
genotipo_verdadeiro <- alelos[seq(1, n_hap, 2), ] + alelos[seq(2, n_hap, 2), ]

rownames(genotipo_verdadeiro) <- rownames(qmatrix)

id_snp <- paste0(scaffold, "_", posicao)

colnames(genotipo_verdadeiro) <- id_snp

# O genoma de referência --------------------------------------------------------

# As quatro bases, guardadas como bytes, que é a forma mais rápida de o R lidar com sequências longas.
bases <- charToRaw("ACGT")

# Tabela para achar a base complementar (A com T, C com G).
complemento <- raw(256)

complemento[as.integer(bases) + 1] <- charToRaw("TGCA")

# Cada scaffold é uma sequência sorteada de bases, com um pouco mais de A e T que de C e G.
referencia <- lapply(1:n_scaffolds, function(i) sample(bases, tamanho_scaffold, replace = TRUE, prob = c(0.29, 0.21, 0.21, 0.29)))

# Em cada posição variável, o alelo de referência é a base que está no genoma de referência e o alternativo é uma das outras três.
n_do_scaffold <- rep(1:n_scaffolds, each = snps_por_scaffold)

ref <- unlist(lapply(1:n_scaffolds, function(i) referencia[[i]][posicao[n_do_scaffold == i]]))

alt <- bases[(match(ref, bases) - 1 + sample(1:3, n_snps, replace = TRUE)) %% 4 + 1]

# Gravar o genoma de referência em formato FASTA, com 60 bases por linha.
arquivo_referencia <- file.path(pasta_trabalho, "referencia_simulada.fasta")

conexao <- file(arquivo_referencia, "w")

for (i in 1:n_scaffolds) {
  writeLines(paste0(">scaffold_", i), conexao)
  # As linhas completas, de 60 bases, e depois o que sobrar no fim do scaffold.
  n_completas <- tamanho_scaffold %/% 60
  writeLines(apply(matrix(referencia[[i]][1:(n_completas * 60)], ncol = 60, byrow = TRUE), 1, rawToChar), conexao)
  if (tamanho_scaffold > n_completas * 60) {
    writeLines(rawToChar(referencia[[i]][(n_completas * 60 + 1):tamanho_scaffold]), conexao)
  }
}

close(conexao)

cat("Salvo em: ", arquivo_referencia, "\n", sep = "")

# O gabarito ------------------------------------------------------------------

# Como os dados são simulados, sabemos a resposta certa: o genótipo verdadeiro de cada indivíduo, onde estão as regiões sob seleção e quais posições são falsos SNPs.
sitios <- data.frame(id = id_snp, scaffold = scaffold, posicao = posicao, ref = rawToChar(ref, multiple = TRUE), alt = rawToChar(alt, multiple = TRUE), tipo = ifelse(duplicado, "duplicado", ifelse(diagnostico, "inversao", ifelse(peso_selecao > 0, "selecao", "neutro"))), regiao = regiao_do_snp)

# Cobertura de cada indivíduo: varia em torno da média, como acontece numa corrida real.
cobertura_ind <- exp(rnorm(n_ind, log(cobertura_media), 0.35))

names(cobertura_ind) <- rownames(qmatrix)

# Número de cópias do arranjo invertido (0, 1 ou 2) e número de cópias de cada trecho duplicável (2, 3 ou 4) em cada indivíduo.
arranjo_ind <- arranjo[seq(1, n_hap, 2)] + arranjo[seq(2, n_hap, 2)]

names(arranjo_ind) <- rownames(qmatrix)

copias_ind <- 2 + duplicacao[seq(1, n_hap, 2), ] + duplicacao[seq(2, n_hap, 2), ]

rownames(copias_ind) <- rownames(qmatrix)

gabarito <- list(genotipo_verdadeiro = genotipo_verdadeiro, sitios = sitios, regioes = regioes, inversao = inversao, arranjo_ind = arranjo_ind, cnv = cnv, copias_ind = copias_ind, cobertura_ind = cobertura_ind, cobertura_media = cobertura_media)

arquivo_gabarito <- file.path(pasta_saida, "gabarito_simulacao.rds")

saveRDS(gabarito, arquivo_gabarito)

cat("Salvo em: ", arquivo_gabarito, "\n", sep = "")

# As leituras -------------------------------------------------------------------

# Tira pares de leituras de uma sequência. Cada par vem de um fragmento: uma leitura é o começo do fragmento, a outra é o fim, lido na fita oposta (por isso o complemento, de trás para frente).
tirar_leituras <- function(sequencia, inicio, comprimento) {
  n <- length(inicio)
  frente <- matrix(sequencia[outer(inicio, 0:(tamanho_leitura - 1), "+")], nrow = n)
  verso <- matrix(complemento[as.integer(sequencia[outer(inicio + comprimento - 1, 0:(tamanho_leitura - 1), "-")]) + 1], nrow = n)
  # Em metade dos fragmentos, a primeira leitura do par vem da outra fita.
  troca <- runif(n) < 0.5
  leitura_1 <- frente
  leitura_1[troca, ] <- verso[troca, ]
  leitura_2 <- verso
  leitura_2[troca, ] <- frente[troca, ]
  rbind(leitura_1, leitura_2)
}

# Põe erros de sequenciamento: algumas bases, sorteadas, são trocadas por outra.
por_erros <- function(leituras) {
  onde <- sample(length(leituras), rbinom(1, length(leituras), erro))
  leituras[onde] <- bases[(match(leituras[onde], bases) - 1 + sample(1:3, length(onde), replace = TRUE)) %% 4 + 1]
  leituras
}

# Grava leituras num arquivo FASTQ: para cada leitura, uma linha com o nome, uma com as bases, uma com "+" e uma com a qualidade de cada base (a letra F quer dizer qualidade 37, alta).
gravar_fastq <- function(conexao, nomes, leituras) {
  n <- nrow(leituras)
  linha_nome <- matrix(charToRaw(paste(nomes, collapse = "")), nrow = n, byrow = TRUE)
  nova_linha <- matrix(charToRaw("\n"), nrow = n, ncol = 1)
  mais <- matrix(charToRaw("+"), nrow = n, ncol = 1)
  qualidade <- matrix(charToRaw("F"), nrow = n, ncol = ncol(leituras))
  writeBin(as.vector(t(cbind(linha_nome, nova_linha, leituras, nova_linha, mais, nova_linha, qualidade, nova_linha))), conexao)
}

# Posição das variantes e dos trechos repetidos em cada scaffold, para não procurar de novo a cada indivíduo.
snps_do_scaffold <- split(seq_len(n_snps), n_do_scaffold)

# As cópias extras dos trechos repetidos: o genoma de referência com a base alternativa nas posições duplicadas. Só os 500 pares de bases de cada lado dessas posições são usados.
copia_repetida <- lapply(1:n_scaffolds, function(i) {
  copia <- referencia[[i]]
  dup <- snps_do_scaffold[[i]][duplicado[snps_do_scaffold[[i]]]]
  copia[posicao[dup]] <- alt[dup]
  copia
})

pasta_leituras <- file.path(pasta_trabalho, "leituras")

dir.create(pasta_leituras, showWarnings = FALSE)

for (ind in 1:n_ind) {

  nome <- rownames(qmatrix)[ind]

  # Dois arquivos por indivíduo, como o sequenciador entrega: a primeira e a segunda leitura de cada par.
  conexao_1 <- gzfile(file.path(pasta_leituras, paste0(nome, "_1.fastq.gz")), "wb", compression = 1)

  conexao_2 <- gzfile(file.path(pasta_leituras, paste0(nome, "_2.fastq.gz")), "wb", compression = 1)

  n_gravadas <- 0

  for (i in 1:n_scaffolds) {

    snps <- snps_do_scaffold[[i]]

    leituras <- NULL

    for (k in 1:2) {

      # Um dos dois cromossomos do indivíduo neste scaffold: o genoma de referência com a base alternativa onde o cromossomo carrega o alelo alternativo.
      hap <- 2 * ind - 2 + k
      cromossomo <- referencia[[i]]
      cromossomo[posicao[snps[alelos[hap, snps] == 1]]] <- alt[snps[alelos[hap, snps] == 1]]

      # Se o cromossomo tem o arranjo invertido, o trecho da inversão fica de trás para frente, na fita complementar.
      if (inversao$scaffold == paste0("scaffold_", i) & arranjo[hap] == 1) {
        cromossomo[inversao$inicio:inversao$fim] <- complemento[as.integer(rev(cromossomo[inversao$inicio:inversao$fim])) + 1]
      }

      # Fragmentos do cromossomo inteiro, em número suficiente para chegar à cobertura do indivíduo, com começo e comprimento sorteados.
      n_fragmentos <- rpois(1, cobertura_ind[ind] * tamanho_scaffold / (4 * tamanho_leitura))
      comprimento <- pmax(tamanho_leitura, round(rnorm(n_fragmentos, tamanho_fragmento, 30)))
      inicio <- ceiling(runif(n_fragmentos) * (tamanho_scaffold - comprimento + 1))
      pares <- tirar_leituras(cromossomo, inicio, comprimento)
      leituras <- list(rbind(leituras[[1]], pares[1:n_fragmentos, , drop = FALSE]), rbind(leituras[[2]], pares[n_fragmentos + 1:n_fragmentos, , drop = FALSE]))

      # Se o cromossomo carrega a duplicação de um trecho deste scaffold, o trecho rende leituras em dobro.
      for (j in which(cnv$scaffold == paste0("scaffold_", i) & duplicacao[hap, ] == 1)) {
        n_fragmentos <- rpois(1, cobertura_ind[ind] * (cnv$fim[j] - cnv$inicio[j] + 1) / (4 * tamanho_leitura))
        if (n_fragmentos > 0) {
          comprimento <- pmax(tamanho_leitura, round(rnorm(n_fragmentos, tamanho_fragmento, 30)))
          inicio <- cnv$inicio[j] + floor(runif(n_fragmentos) * (cnv$fim[j] - cnv$inicio[j] + 1 - comprimento))
          pares <- tirar_leituras(cromossomo, inicio, comprimento)
          leituras <- list(rbind(leituras[[1]], pares[1:n_fragmentos, , drop = FALSE]), rbind(leituras[[2]], pares[n_fragmentos + 1:n_fragmentos, , drop = FALSE]))
        }
      }
    }

    # Fragmentos das duas cópias extras de cada trecho repetido (mil bases em volta de cada posição duplicada).
    dup <- posicao[snps[duplicado[snps]]]

    dup <- dup[dup > 600 & dup < tamanho_scaffold - 600]

    n_fragmentos <- rpois(1, length(dup) * cobertura_ind[ind] * 1000 / tamanho_leitura)

    if (n_fragmentos > 0) {
      comprimento <- pmax(tamanho_leitura, round(rnorm(n_fragmentos, tamanho_fragmento, 30)))
      inicio <- dup[sample(length(dup), n_fragmentos, replace = TRUE)] - 500 + floor(runif(n_fragmentos) * (1000 - comprimento))
      pares <- tirar_leituras(copia_repetida[[i]], inicio, comprimento)
      leituras <- list(rbind(leituras[[1]], pares[1:n_fragmentos, , drop = FALSE]), rbind(leituras[[2]], pares[n_fragmentos + 1:n_fragmentos, , drop = FALSE]))
    }

    # Embaralhar a ordem dos pares, pôr os erros e gravar. As duas leituras de um par têm o mesmo nome, uma em cada arquivo.
    n_pares <- nrow(leituras[[1]])

    ordem <- sample(n_pares)

    nomes <- sprintf("@%s.%08d", nome, n_gravadas + 1:n_pares)

    gravar_fastq(conexao_1, nomes, por_erros(leituras[[1]][ordem, , drop = FALSE]))

    gravar_fastq(conexao_2, nomes, por_erros(leituras[[2]][ordem, , drop = FALSE]))

    n_gravadas <- n_gravadas + n_pares
  }

  close(conexao_1)

  close(conexao_2)

  cat(ind, " de ", n_ind, ": ", nome, ", ", n_gravadas, " pares de leituras\n", sep = "")
}

cat("Leituras salvas em: ", pasta_leituras, "\n", sep = "")
