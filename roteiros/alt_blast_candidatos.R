#' ---
#' title: "Alternativa: procurar os SNPs candidatos em genomas de referência"
#' subtitle: "Genômica da paisagem em organismos terrestres"
#' author: "Josué A. R. Azevedo"
#' date: "`r format(Sys.Date(), '%d/%m/%Y')`"
#' lang: pt-BR
#' output:
#'   html_document:
#'     toc: true
#'     toc_float: true
#'     toc_depth: 2
#'     css: estilo.css
#' ---
#'
#' ::: {.em-construcao}
#' **Página em revisão.** Este passo não foi feito no artigo. Por enquanto a página traz só o método; os resultados estão sendo refeitos.
#' :::
#'
#' # Introdução
#'
#' O [roteiro 2](02_associacao_genoma_ambiente.html) termina com uma lista de SNPs candidatos, identificados só por um nome: `RAD_1162`, `RAD_1501` e assim por diante. O nome não diz onde o SNP fica no genoma nem se há algum gene por perto. Esta página mostra como procurar essa informação quando a espécie não tem genoma de referência, que é o caso de *Kentropyx calcarata*.
#'
#' A ideia é comparar a sequência de cada loco candidato com o genoma de parentes próximos que já foram sequenciados, usando o BLAST. Se a sequência é encontrada num lugar só do genoma do parente, e esse genoma tem os genes anotados, dá para saber se o loco cai dentro de um gene ou perto de um.
#'
#' O caminho tem quatro passos:
#'
#' 1. Tirar do arquivo `.loci` do iPyrad a sequência de cada loco candidato.
#' 2. Fazer a busca por BLAST contra os genomas dos parentes, no servidor do NCBI, sem baixar nenhum genoma.
#' 3. Filtrar os acertos e ver quais loci têm um lugar único no genoma.
#' 4. Cruzar a posição de cada acerto com a anotação dos genes.
#'
#' Os passos 1 e 2 dependem de arquivos que não fazem parte deste repositório, e aparecem aqui como código de exemplo, sem ser rodado.
#'
#' ::: {.alternativa}
#' **Sobre os dados.** Os arquivos de saída do iPyrad deste estudo (`.loci`, VCF completo) não são públicos. Quem tem os próprios arquivos do iPyrad pode adaptar o código de exemplo.
#' ::: {.alternativa}
#' **Sobre os dados.** Os arquivos de saída do iPyrad deste estudo (`.loci`, VCF completo) não são públicos. O que o repositório traz é a tabela `dados/kentropyx/blast_candidatos.csv`, com uma linha por loco candidato e o resumo da busca. Quem tem os próprios arquivos do iPyrad pode adaptar o código de exemplo.
#' :::
#'
#' # De onde vem o nome de um SNP
#'
#' O iPyrad monta os fragmentos de RAD em loci, e numera os loci a partir de zero. No VCF, cada SNP recebe o nome do loco em que está: `RAD_1162` é um SNP do loco 1162. A tabela de SNPs do tutorial tem um SNP por loco, então o nome do SNP identifica o loco sem ambiguidade.
#'
#' A sequência de cada loco, com todos os indivíduos alinhados, está no arquivo `.loci`. Os loci aparecem um depois do outro. Cada loco é um bloco de linhas, uma por indivíduo, e termina numa linha que começa com `//` e traz o número do loco entre barras verticais no fim. Um bloco tem esta forma (o exemplo é inventado, com três indivíduos e sequências encurtadas):
#'
#' ```
#' Ind_01      ACGTTGCAAGGCTTACCGATGGTCAAGTCCATGA...
#' Ind_02      ACGTTGCAAGGCTTACCGATGGTCAAGTCCATGA...
#' Ind_03      ACGTTGCAAGGCTTACCGATGGTCAAGTYCATGA...
#' //                                       -      |1162|
#' ```
#'
#' Na linha final, os sinais `-` e `*` marcam as posições que variam entre os indivíduos. Os loci deste estudo têm de 85 a 89 pares de bases.
#'
#' ::: {.alternativa}
#' **Atenção: o número do loco só vale dentro de uma montagem.** Cada vez que o iPyrad monta os dados, mesmo com as mesmas amostras e os mesmos parâmetros, os loci podem sair numerados em outra ordem. O loco 1162 de uma rodada não é o loco 1162 de outra. O arquivo `.loci` tem de ser o da mesma rodada que gerou o VCF e a tabela de SNPs. Se houver mais de uma rodada guardada, confira antes de seguir, como mostra o fim do passo 1.
#' :::
#'
#' # Passo 1: a sequência de cada loco candidato
#'
#' Para a busca, cada loco é representado por uma sequência só, a sequência consenso: em cada posição, a base mais comum entre os indivíduos. O código abaixo lê o arquivo `.loci`, localiza o bloco de cada loco candidato, calcula o consenso e grava tudo num arquivo FASTA. Ele não é rodado nesta página.
#'
#' ```r
#' # Caminho do arquivo .loci do iPyrad e nomes dos SNPs candidatos (os do roteiro 2).
#' arquivo_loci <- "CAMINHO/PARA/ipyrad_outfiles/meu_projeto.loci"
#'
#' snp_cand <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))$cand_snp_lfmm_rda
#'
#' # O número do loco é o que vem depois de "RAD_" no nome do SNP.
#' loci_cand <- as.numeric(sub("RAD_", "", snp_cand))
#'
#' # Ler o arquivo inteiro, uma linha por elemento. Para arquivos de centenas de megabytes, leva um ou dois minutos.
#' linhas <- readLines(arquivo_loci)
#'
#' # As linhas que fecham cada loco começam com "//". O número do loco está entre barras, no fim da linha.
#' separadores <- grep("^//", linhas)
#'
#' numero_locus <- as.numeric(sub(".*\\|([0-9]+)\\|\\s*$", "\\1", linhas[separadores]))
#'
#' # A primeira linha de cada loco é a linha seguinte ao separador do loco anterior.
#' inicio <- c(1, separadores[-length(separadores)] + 1)
#'
#' # Função que devolve a sequência consenso de um loco.
#' consenso_locus <- function(n) {
#'
#'   i <- which(numero_locus == n)
#'
#'   # As linhas do loco, sem o nome do indivíduo.
#'   bloco <- linhas[inicio[i]:(separadores[i] - 1)]
#'
#'   sequencias <- sub("^\\S+\\s+", "", bloco)
#'
#'   # Uma matriz com um indivíduo por linha e uma posição por coluna.
#'   bases <- do.call(rbind, strsplit(sequencias, ""))
#'
#'   # Em cada posição, a base mais comum. Códigos de ambiguidade, N e lacunas não contam.
#'   consenso <- apply(bases, 2, function(coluna) {
#'     coluna <- coluna[coluna %in% c("A", "C", "G", "T")]
#'     if (length(coluna) == 0) "N" else names(which.max(table(coluna)))
#'   })
#'
#'   paste(consenso, collapse = "")
#' }
#'
#' # Um exemplo com um loco, e depois todos, no formato FASTA: uma linha com ">" e o nome, e a sequência na linha seguinte.
#' consenso_locus(loci_cand[1])
#'
#' fasta <- c()
#'
#' for (n in loci_cand) {
#'   fasta <- c(fasta, paste0(">RAD_", n), consenso_locus(n))
#' }
#'
#' writeLines(fasta, "loci_candidatos.fasta")
#' ```
#'
#' ## Conferir se o arquivo é o da montagem certa
#'
#' Antes de usar as sequências, vale um teste simples. O arquivo de posições que acompanha a tabela de SNPs (`.012.pos`) diz em que posição do loco está cada SNP. Se o `.loci` é o da mesma montagem, a coluna do alinhamento nessa posição tem de variar entre os indivíduos. Se todos os indivíduos têm a mesma base ali, o arquivo é de outra rodada, e as sequências são de outros loci.
#'
#' ```r
#' # As posições dos SNPs do tutorial: o nome do loco e a posição do SNP dentro dele.
#' posicoes <- read.table(file.path("dados", "kentropyx", "ken_calcarata090_1SNP-locus.012.pos"), col.names = c("SNP", "posicao"))
#'
#' # Função que devolve as bases de todos os indivíduos numa posição de um loco.
#' coluna_locus <- function(n, posicao) {
#'
#'   i <- which(numero_locus == n)
#'
#'   sequencias <- sub("^\\S+\\s+", "", linhas[inicio[i]:(separadores[i] - 1)])
#'
#'   substr(sequencias, posicao, posicao)
#' }
#'
#' # Para cada loco candidato: as bases que aparecem na posição do SNP. Tem de haver mais de uma base (ou um código de heterozigoto, como R ou Y).
#' for (n in loci_cand) {
#'   posicao <- posicoes$posicao[posicoes$SNP == paste0("RAD_", n)]
#'   cat("RAD_", n, ", posição ", posicao, ": ", sep = "")
#'   print(table(coluna_locus(n, posicao)))
#' }
#' ```
#'
#' Quando o arquivo certo não existe mais, ainda dá para achar o mesmo loco em outra montagem das mesmas amostras: procura-se, no VCF da outra montagem, um SNP na mesma posição, com os mesmos alelos e com exatamente os mesmos genótipos em todos os indivíduos. Foi o que precisou ser feito neste estudo.
#'
#' # Passo 2: a busca por BLAST
#'
#' ## Com que genomas comparar
#'
#' Quanto mais próximo o parente, mais parecidas as sequências e mais fácil achar o loco. *Kentropyx* é um teiídeo da subfamília Teiinae. Usamos quatro montagens de genomas de teiídeos disponíveis no NCBI:
#'
#' | Espécie | Montagem | Nível | Genes anotados |
#' |---|---|---|---|
#' | *Aspidoscelis tigris stejnegeri* | GCA_023333525.2 | cromossomos | sim |
#' | *Aspidoscelis marmoratus* | GCA_014337955.2 | cromossomos | não |
#' | *Aspidoscelis inornatus arizonae* | GCA_053572275.1 | cromossomos | não |
#' | *Salvator merianae* | GCA_003586115.2 | *scaffolds* | não |
#'
#' *Aspidoscelis* é da mesma subfamília que *Kentropyx*; *Salvator*, o teiú, é de outra (Tupinambinae) e, portanto, um parente mais distante. Só a montagem de *A. tigris* tem a anotação dos genes, e é com ela que o passo 4 é feito. As outras três servem para conferir se o loco aparece no mesmo lugar em mais de um genoma.
#'
#' ## Como fazer a busca
#'
#' Não é preciso baixar genomas. O jeito mais simples é a página do BLAST no NCBI ([blast.ncbi.nlm.nih.gov](https://blast.ncbi.nlm.nih.gov)): escolher *Nucleotide BLAST*, colar ou enviar o arquivo FASTA, e restringir a busca à montagem desejada (a página de cada genoma, no NCBI, tem um atalho para o BLAST que já abre a busca limitada a ele). Em *Program Selection*, escolher **blastn**, e não o megablast, que é o padrão: o megablast é feito para sequências quase idênticas, e aqui as espécies são de gêneros diferentes.
#'
#' Com muitas sequências ou muitos genomas, vale fazer a busca por linha de comando, que foi o que fizemos. O NCBI aceita buscas enviadas por endereço (a *BLAST URL API*). O exemplo abaixo envia o arquivo FASTA contra uma montagem, indicada pelo código do projeto de sequenciamento (WGS) dela, e devolve o identificador da busca (RID):
#'
#' ```bash
#' curl -s -X POST https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi \
#'   --data-urlencode "CMD=Put" \
#'   --data-urlencode "PROGRAM=blastn" \
#'   --data-urlencode "DATABASE=WGS_VDB://JALMGA02" \
#'   --data-urlencode "QUERY@loci_candidatos.fasta" \
#'   --data-urlencode "WORD_SIZE=11" \
#'   --data-urlencode "EXPECT=10" \
#'   --data-urlencode "HITLIST_SIZE=50" | grep -oE 'RID = [A-Z0-9]+'
#' ```
#'
#' Alguns minutos depois, o resultado é baixado em formato de tabela, com o RID no lugar indicado:
#'
#' ```bash
#' curl -s "https://blast.ncbi.nlm.nih.gov/blast/Blast.cgi?CMD=Get&RID=COLOQUE_O_RID_AQUI&FORMAT_TYPE=Text&ALIGNMENT_VIEW=Tabular&DESCRIPTIONS=50&ALIGNMENTS=50" > resultado_blast.txt
#' ```
#'
#' Os códigos WGS das quatro montagens são JALMGA02 (*A. tigris*), MTQE02 (*A. marmoratus*), JBNTBA01 (*A. inornatus*) e QVOM02 (*S. merianae*). O NCBI pede que se envie no máximo uma busca a cada dez segundos e que o resultado de cada busca seja consultado no máximo uma vez por minuto. Cada busca levou de três a sete minutos.
#'
#' # Passo 3: o que conta como acerto
#'
#' O BLAST devolve, para cada sequência enviada, todos os trechos do genoma parecidos com ela. Cada trecho vem com três números que interessam aqui:
#'
#' - **Identidade**: a porcentagem de bases iguais no trecho alinhado.
#' - **Cobertura**: a porcentagem da sequência enviada que entrou no alinhamento.
#' - **Valor E**: quantos alinhamentos tão bons quanto esse se esperariam por acaso num banco daquele tamanho. Quanto menor, melhor.
#'
#' Com sequências de 85 pares de bases, acertos curtos e por acaso são comuns: um trecho de 25 bases com identidade de 92% não quer dizer nada. Por isso um acerto só foi aceito quando cumpria três condições ao mesmo tempo: **valor E de no máximo 10⁻⁵, identidade de pelo menos 80% e cobertura de pelo menos 70%**. São limiares provisórios, razoáveis para espécies de gêneros diferentes da mesma subfamília, e mudar um pouco esses números muda o resultado de alguns loci.
#'
#' Depois do filtro, o que importa é **quantos** acertos cada loco tem em cada genoma:
#'
#' - **Um acerto**: o loco tem um lugar único no genoma, e dá para seguir para o passo 4.
#' - **Nenhum acerto**: a região não existe no genoma do parente, mudou demais para ser reconhecida, ou está numa parte que a montagem não cobre.
#' - **Dezenas, centenas ou milhares de acertos**: a sequência é de um elemento repetitivo, como um transpóson. Não dá para dizer em qual das cópias o loco está.
#'
#' # Passo 4: os genes
#'
#' A anotação de um genoma é uma tabela (formato GFF) com a posição de início e de fim de cada gene em cada cromossomo. Com a posição do acerto e essa tabela, a pergunta é simples: o acerto cai entre o início e o fim de algum gene? Se sim, o loco está dentro do gene. Se não, anota-se o gene mais próximo e a distância até ele. A anotação de *A. tigris* tem 19.975 genes.
#'
#' "Dentro do gene" não quer dizer dentro da parte que codifica a proteína. A maior parte de um gene de vertebrado é formada por íntrons, que são retirados antes de a proteína ser feita. Um loco dentro de um gene está, quase sempre, num íntron.
#'
#' # Os resultados
#'
#' ::: {.em-construcao}
#' **Em preparação.** A busca para os candidatos do tutorial está sendo refeita. Uma primeira rodada usou, por engano, sequências tiradas de uma montagem do iPyrad diferente da que gerou a tabela de SNPs, e foi descartada: é exatamente o erro descrito acima, no aviso sobre os nomes dos loci. Os resultados entram aqui quando a busca com as sequências certas estiver conferida.
#' :::
#'
#' # Para ir mais fundo
#'
#' Alguns passos seguintes, em ordem de esforço:
#'
#' - Separar, na anotação, éxons de íntrons, e ver em qual dos dois cai cada loco.
#' - Localizar o SNP dentro do loco (a posição está no VCF) e, se ele estiver num éxon, ver se a troca de base muda o aminoácido.
#' - Repetir a busca para algumas centenas de loci não candidatos, para ter a proporção esperada por acaso.
#' - Repetir a busca quando houver genomas públicos de parentes mais próximos, ou do próprio gênero. Um genoma de *Kentropyx* mudaria tudo: os loci seriam localizados diretamente, sem depender de outra espécie.
#'
#' [Voltar ao roteiro 2](02_associacao_genoma_ambiente.html)
#'
#' # Referências
#'
#' Altschul, S. F., Gish, W., Miller, W., Myers, E. W., & Lipman, D. J. (1990). Basic local alignment search tool. *Journal of Molecular Biology*, 215(3), 403-410. <https://doi.org/10.1016/S0022-2836(05)80360-2>
#'
#' Eaton, D. A. R., & Overcast, I. (2020). ipyrad: Interactive assembly and analysis of RADseq datasets. *Bioinformatics*, 36(8), 2592-2594. <https://doi.org/10.1093/bioinformatics/btz966>
#'
