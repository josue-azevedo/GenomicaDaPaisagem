#' ---
#' title: "Alternativa: genomas de referência e ressequenciamento"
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
#' **Roteiro em estágio muito inicial de preparação.** Nem os dados nem os resultados desta página foram conferidos e revisados pelo autor. O autor ainda está aprendendo a trabalhar com dados de ressequenciamento, e o conteúdo desta página ainda não foi testado nem validado por ele com dados reais. Os dados são simulados, inventados para se parecerem com os de *Kentropyx calcarata*, e os números que aparecem aqui não são resultados. Pode haver erros, e tudo ainda precisa de revisão. A última parte, [além dos SNPs](#além-dos-snps), não é tutorial: é um experimento em andamento.
#' :::
#'
#' # Introdução
#'
#' O tutorial principal parte de SNPs de RAD-seq. Esta página responde a outra pergunta: e se os dados forem genomas inteiros de muitos indivíduos, lidos poucas vezes cada um (ressequenciamento de baixa cobertura) e mapeados num genoma de referência da espécie? Para onde dá para ir?
#'
#' Dá para ir a dois lugares.
#'
#' **O primeiro é o mesmo do tutorial.** Dos genomas saem as duas tabelas de que os roteiros precisam: a matriz de genótipos do [roteiro 1](01_estrutura_genetica.html) e a tabela de frequências por população do [roteiro 2](02_associacao_genoma_ambiente.html). Daí em diante o caminho é igual, com dois cuidados novos. Com poucas leituras por posição, o genótipo de cada indivíduo fica incerto, e parte das análises troca o genótipo fechado por probabilidades ([Lou et al. 2021](https://doi.org/10.1111/mec.16077)). E os SNPs passam a ter endereço no genoma: vizinhos são herdados juntos, o que pede um cuidado a mais nas análises de estrutura e, em troca, deixa ver os resultados ao longo do genoma.
#'
#' **O segundo é o que os SNPs soltos não mostram.** A adaptação local muitas vezes não está num SNP, e sim em pedaços maiores do genoma:
#'
#' - **Blocos que não recombinam**, como as inversões. Na mosca-das-algas *Coelopa frigida*, 1.446 indivíduos de 16 localidades foram sequenciados a cerca de 1,4 vez cada um, e as inversões separaram as populações ao longo dos gradientes ambientais com muito mais força que o resto do genoma ([Mérot et al. 2021](https://doi.org/10.1093/molbev/msab143)). Em girassóis, os ecótipos diferem por haplótipos de milhões de bases, ligados a variantes estruturais e associados ao clima e ao solo ([Todesco et al. 2020](https://doi.org/10.1038/s41586-020-2467-6)).
#' - **Número de cópias.** Na lagosta americana, a associação com a temperatura do mar apareceu em trechos cujo número de cópias varia entre indivíduos, e não nos SNPs ([Dorant et al. 2020](https://doi.org/10.1111/mec.15565)). No capelim, a estrutura genética contada pelo número de cópias acompanhou a temperatura e foi diferente da que os SNPs mostravam ([Cayuela et al. 2021](https://doi.org/10.1111/mec.15835)).
#'
#' Essas variantes estruturais são comuns e ainda pouco estudadas fora dos casos mais vistosos ([Mérot et al. 2020](https://doi.org/10.1016/j.tree.2020.03.002)).
#'
#' A página segue essa ordem. Primeiro, das leituras até o arquivo de variantes, com os comandos do [Guia de processamento de dados genômicos do INCT-GB](https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB). Depois, do arquivo de variantes até as duas tabelas do tutorial e uma análise de associação com o clima. Por fim, a parte experimental: uma inversão e trechos com número de cópias variável, no espaço e contra o clima.
#'
#' # Antes de começar
#'
#' Tudo o que roda nesta página roda no R. Entra um pacote novo, o vcfR ([Knaus & Grünwald 2017](https://doi.org/10.1111/1755-0998.12549)), que lê arquivos VCF. Os outros são os dos roteiros 1 e 2. Esta página usa o que os roteiros 1 e 2 gravaram. Rode os dois antes.

# Instalação (rodar só uma vez): install.packages(c("vcfR", "vegan", "robust", "sf", "ggplot2", "scatterpie")); BiocManager::install("qvalue")
library(vcfR)        # leitura de arquivos VCF
library(vegan)       # RDA e PCA
library(robust)      # distância de Mahalanobis robusta
library(qvalue)      # correção para testes múltiplos
library(sf)          # camadas dos mapas
library(ggplot2)     # mapas
library(scatterpie)  # pizzas nos mapas

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

# Pasta com os dados simulados e pasta de resultados desta página.
pasta_dados <- file.path("dados", "ressequenciamento_simulado")

out_dir <- file.path("outputs", "alt_genomas_completos")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

#' # Os dados simulados
#'
#' Ainda não existem genomas ressequenciados de *Kentropyx calcarata*. Os dados daqui foram inventados por dois scripts que ficam na pasta `roteiros`. O primeiro, [`_simular_ressequenciamento.R`](https://github.com/josue-azevedo/GenomicaDaPaisagem/blob/main/roteiros/_simular_ressequenciamento.R), cria um genoma de referência pequeno e as leituras de cada indivíduo, como as que um sequenciador entregaria. O segundo, [`_pipeline_ressequenciamento.sh`](https://github.com/josue-azevedo/GenomicaDaPaisagem/blob/main/roteiros/_pipeline_ressequenciamento.sh), leva as leituras até o arquivo de variantes. A simulação parte do que se conhece da espécie:
#'
#' - Os mesmos 66 indivíduos, nas mesmas localidades.
#' - Os mesmos seis grupos genéticos do roteiro 1, com as mesmas proporções de ancestralidade em cada indivíduo e diferenças entre grupos do mesmo tamanho das observadas nos dados de RAD-seq.
#' - Um genoma pequeno: 20 trechos (*scaffolds*) de 1 milhão de bases, com cerca de 1.500 posições variáveis em cada um. SNPs vizinhos são herdados juntos, e essa associação se desfaz com a distância.
#' - Cobertura baixa: em média, 4 leituras por posição em cada indivíduo, com leituras de 150 bases em pares.
#' - Oito regiões sob seleção pelo clima, duas para cada uma das quatro variáveis climáticas do roteiro 2. Nelas, a frequência do alelo acompanha o clima da localidade.
#' - Uma inversão de 500 mil bases, cuja frequência acompanha a sazonalidade da temperatura (bio_4).
#' - Quatro trechos de 5 mil bases que aparecem duplicados em parte dos cromossomos. Em dois, a duplicação acompanha o clima; nos outros dois, os grupos genéticos.
#' - Um defeito comum em dados reais: 1,5% das posições estão em trechos repetidos do genoma, que o genoma de referência traz uma vez só. Leituras de vários lugares são mapeadas num lugar só e criam falsos SNPs.
#'
#' Por ser uma simulação, existe um gabarito: o genótipo verdadeiro de cada indivíduo e a posição de tudo o que foi posto no genoma. Com dados reais esse gabarito não existe. Aqui ele serve para conferir o quanto cada passo acerta.
#'
#' # Do sequenciador ao arquivo de variantes
#'
#' Esta parte roda no terminal, fora do R, e é a mais pesada: com dezenas de indivíduos, pede um computador com bastante memória e espaço em disco, ou um cluster. Os passos e os comandos são os do guia do INCT-GB, onde cada opção está explicada.
#'
#' | Passo | O que faz | Onde está no guia do INCT-GB |
#' |:--|:--|:--|
#' | Controle de qualidade | Avalia a qualidade das leituras que o sequenciador entrega | [Controle de qualidade](https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB/blob/main/QC_Mapeamento_ChamadadeVariantes/QC.md) |
#' | Limpeza e mapeamento | Tira adaptadores e bases ruins, acha o lugar de cada leitura no genoma de referência e marca as leituras duplicadas | [Mapeamento](https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB/blob/main/QC_Mapeamento_ChamadadeVariantes/Mapeamento.md) |
#' | Chamada de variantes e filtros | Compara os indivíduos posição por posição, grava o VCF e filtra | [Chamada de variantes](https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB/blob/main/QC_Mapeamento_ChamadadeVariantes/ChamadadeVariantes.md) |
#'
#' Os comandos abaixo são os que o script do pipeline rodou com os dados simulados. Aqui aparecem para um indivíduo, o `Ken_120`; o script repete os mesmos passos para os 66.
#'
#' ## Limpeza e mapeamento
#'
#' ```bash
#' # Limpar as leituras (os arquivos _1 e _2 são as duas leituras de cada par)
#' fastp -i Ken_120_1.fastq.gz -I Ken_120_2.fastq.gz -o Ken_120_1_trimmed.fq.gz -O Ken_120_2_trimmed.fq.gz --qualified_quality_phred 15 --unqualified_percent_limit 40 --length_required 0 -h Ken_120_fastp.html -w 4
#'
#' # Indexar o genoma de referência (uma vez só) e mapear as leituras; o samtools ordena e grava o arquivo BAM
#' bwa-mem2 index referencia_simulada.fasta
#' bwa-mem2 mem referencia_simulada.fasta Ken_120_1_trimmed.fq.gz Ken_120_2_trimmed.fq.gz | samtools sort -O bam -o Ken_120_ref.bam
#'
#' # Marcar as leituras duplicadas, indexar o BAM e pedir o relatório do mapeamento
#' sambamba markdup Ken_120_ref.bam dupmark_Ken_120_ref.bam
#' samtools index dupmark_Ken_120_ref.bam
#' samtools flagstat dupmark_Ken_120_ref.bam
#' ```
#'
#' Há uma diferença para o guia: lá o índice do genoma é feito com `bwa index`. O bwa-mem2, usado no mapeamento, procura o índice feito por ele mesmo e para com erro se não o encontra, então aqui a linha é `bwa-mem2 index`.

# O relatório de mapeamento (samtools flagstat) de todos os indivíduos, gravado pelo pipeline.
flagstat <- readLines(file.path(pasta_dados, "flagstat_todos.txt"))

# O relatório do primeiro indivíduo: as linhas até o começo do segundo.
cat(flagstat[1:(grep("^==", flagstat)[2] - 1)], sep = "\n")

#' O relatório diz quantas leituras o indivíduo tem (`in total`), quantas foram mapeadas (`mapped`) e quantas ficaram com o par mapeado na distância e na orientação esperadas (`properly paired`). Aqui quase tudo é 100%, porque as leituras foram simuladas a partir do próprio genoma de referência. Com dados reais esses números são menores, e um indivíduo com mapeamento muito abaixo dos outros merece ser olhado antes de seguir. As poucas leituras duplicadas (`duplicates`) e partidas em dois pedaços (`supplementary`) voltam a aparecer na última parte da página.
#'
#' ## Chamada de variantes
#'
#' ```bash
#' # Lista com o caminho do BAM de cada indivíduo
#' ls mapeadas/dupmark_*_ref.bam > bamlist
#'
#' # Chamar as variantes de todos os indivíduos ao mesmo tempo
#' bcftools mpileup -b bamlist -C50 -f referencia_simulada.fasta -d 100 -Q30 -q30 --threads 7 -a FORMAT/AD,FORMAT/DP,INFO/AD -I | bcftools call -o kentropyx_simulado_bruto.vcf.gz -Oz -f GQ,GP -v -V indels -m --threads 7
#'
#' # Estatísticas básicas: qualidade e profundidade de cada posição, profundidade média por indivíduo e por posição
#' bcftools query -f'%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AN\t%DP\n' kentropyx_simulado_bruto.vcf.gz | gzip -c > report_de_qualidade.tab.gz
#' vcftools --gzvcf kentropyx_simulado_bruto.vcf.gz --depth --out report_de_profundidade_por_ind
#' vcftools --gzvcf kentropyx_simulado_bruto.vcf.gz --site-mean-depth --out report_de_profundidade_por_sitio
#'
#' # Manter só os SNPs com dois alelos
#' bcftools view -m2 -M2 -v snps -Oz -o kentropyx_simulado.vcf.gz kentropyx_simulado_bruto.vcf.gz
#' ```
#'
#' Os filtros de dados faltantes e de frequência do alelo, que o guia faz com o BCFtools, ficam aqui para o R, mais abaixo, onde dá para ver o efeito de cada um contra o gabarito.

# O relatório de qualidade: uma linha por posição variável, com o scaffold, a posição, as duas bases, a qualidade da variante, o número de alelos genotipados e o total de leituras.
report_qualidade <- read.table(gzfile(file.path(pasta_dados, "report_de_qualidade.tab.gz")), col.names = c("scaffold", "posicao", "ref", "alt", "qualidade", "n_alelos", "profundidade"))

dim(report_qualidade)

head(report_qualidade)

# O relatório de profundidade por indivíduo: o nome que o BCFtools dá a cada indivíduo é o caminho do arquivo BAM.
report_ind <- read.table(file.path(pasta_dados, "report_de_profundidade_por_ind.idepth"), header = TRUE)

head(report_ind)

#' O pipeline tem ainda um passo que não está no guia e que só é usado na última parte da página: a profundidade em janelas de mil bases ao longo do genoma, contada direto dos arquivos BAM.
#'
#' ```bash
#' # Janelas de mil bases ao longo de cada scaffold e a soma das bases lidas em cada janela, por indivíduo
#' awk '{ for (inicio = 0; inicio < $2; inicio += 1000) { fim = inicio + 1000; if (fim > $2) fim = $2; print $1 "\t" inicio "\t" fim } }' referencia_simulada.fasta.fai > janelas_1kb.bed
#' samtools bedcov janelas_1kb.bed mapeadas/dupmark_*_ref.bam
#' ```
#'
#' # Ler o VCF

arquivo_vcf <- file.path(pasta_dados, "kentropyx_simulado.vcf.gz")

vcf <- read.vcfR(arquivo_vcf, verbose = FALSE)

vcf

# As primeiras colunas de um VCF descrevem cada posição variável: em que scaffold ela está (CHROM), em que base (POS), a base do genoma de referência (REF), a base alternativa (ALT) e a qualidade da variante (QUAL).
head(getFIX(vcf))

# Depois vem uma coluna por indivíduo. A coluna FORMAT diz o que há em cada célula e em que ordem.
vcf@gt[1:4, 1:3]

#' Cada célula tem vários campos, separados por dois-pontos. Usamos três. `GT` é o genótipo chamado: `0/0` e `1/1` são os dois homozigotos, `0/1` é o heterozigoto e `./.` é dado faltante. `DP` (de *depth*) é o número de leituras daquele indivíduo naquela posição. `AD` (de *allelic depth*) é quantas dessas leituras trazem o alelo de referência e quantas trazem o alternativo. O campo `PL` guarda a verossimilhança de cada genótipo, assunto de uma seção mais abaixo.

# O BCFtools deixa vazio o nome das posições (coluna ID). addID() dá a cada uma um nome com o scaffold e a posição.
vcf <- addID(vcf)

# extract.gt() separa um campo de cada vez. Primeiro o genótipo chamado.
GT <- extract.gt(vcf, element = "GT")

GT[1:5, 1:2]

# O número de leituras, já como número, e as leituras com o alelo alternativo (o segundo número do campo AD).
DP <- extract.gt(vcf, element = "DP", as.numeric = TRUE)

AD_alt <- masplit(extract.gt(vcf, element = "AD"), record = 2, sort = 0)

#' No VCF as posições estão nas linhas e os indivíduos nas colunas. Nos roteiros é o contrário, então viramos as matrizes. Os genótipos passam para o formato do tutorial: o número de cópias do alelo alternativo (0, 1 ou 2), com NA nos dados faltantes. E os nomes dos indivíduos voltam a ser só o código de cada um.

# t() troca linhas por colunas. Onde o genótipo é faltante, o ifelse() devolve NA.
genotipes <- t(ifelse(GT == "0/0", 0, ifelse(GT == "0/1", 1, 2)))

DP <- t(DP)

AD_alt <- t(AD_alt)

# Onde não há leitura nenhuma, o número de leituras é zero.
DP[is.na(DP)] <- 0

AD_alt[is.na(AD_alt)] <- 0

# Tirar do nome o caminho e o resto do nome do arquivo BAM.
rownames(genotipes) <- sub("_ref\\.bam$", "", sub("^.*dupmark_", "", rownames(genotipes)))

rownames(DP) <- rownames(genotipes)

rownames(AD_alt) <- rownames(genotipes)

# Linhas = indivíduos, colunas = SNPs.
dim(genotipes)

genotipes[1:6, 1:4]

# Quantas células há de cada valor.
table(genotipes, useNA = "ifany")

# Onde fica cada SNP no genoma, na ordem das colunas da matriz, e a qualidade de cada um.
posicoes <- data.frame(id = colnames(genotipes), scaffold = getCHROM(vcf), posicao = getPOS(vcf), qualidade = as.numeric(getQUAL(vcf)))

head(posicoes)

#' São `r nrow(genotipes)` indivíduos e `r format(ncol(genotipes), big.mark = ".", decimal.mark = ",")` SNPs, um número parecido com o da matriz de RAD-seq. A diferença é que aqui cada SNP tem endereço: um scaffold e uma posição dentro dele.
#'
#' ## O gabarito
#'
#' O gabarito tem todas as posições que a simulação fez variar. O VCF tem as posições que o BCFtools chamou como variantes. As duas listas não são iguais, e a diferença já ensina alguma coisa.

gabarito <- readRDS(file.path(pasta_dados, "gabarito_simulacao.rds"))

names(gabarito)

# Em que linha do gabarito está cada posição do VCF (NA = a simulação não pôs variação ali).
no_gabarito <- match(colnames(genotipes), gabarito$sitios$id)

# O tipo de cada posição do VCF, segundo o gabarito.
tipo_posicao <- ifelse(is.na(no_gabarito), "nao_simulada", gabarito$sitios$tipo[no_gabarito])

table(tipo_posicao)

# Genótipo verdadeiro de cada indivíduo em cada posição do VCF. Nas posições que a simulação não fez variar, o verdadeiro é 0 para todos.
genotipo_verdadeiro <- matrix(0, nrow = nrow(genotipes), ncol = ncol(genotipes), dimnames = dimnames(genotipes))

genotipo_verdadeiro[, !is.na(no_gabarito)] <- gabarito$genotipo_verdadeiro[rownames(genotipes), no_gabarito[!is.na(no_gabarito)]]

#' A maioria das posições é neutra (`neutro`). As de tipo `selecao` estão nas oito regiões sob seleção pelo clima, as de tipo `inversao` são as que diferem entre os dois arranjos da inversão e as de tipo `duplicado` estão nos trechos repetidos. As `r sum(tipo_posicao == "nao_simulada")` posições de tipo `nao_simulada` são variantes que não existem: erros de sequenciamento que, somados entre os indivíduos, foram chamados como SNP. Elas são o primeiro motivo para filtrar.
#'
#' # Onde estão os indivíduos
#'
#' Antes de qualquer conta, o mapa. As localidades são as do roteiro 2: os indivíduos de uma mesma célula do raster climático (coluna `loc_id`).

# Coordenadas e localidade de cada indivíduo, na ordem das linhas da matriz.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes), kentropyx_RAD_coor$Sample_ID_full), ]

# Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes))

loc_id <- kentropyx_RAD_coor$loc_id

populacoes <- sort(unique(loc_id))

# Uma linha por localidade: a posição média dos indivíduos e quantos são.
localidades <- data.frame(loc_id = populacoes, long_wgs = as.vector(tapply(kentropyx_RAD_coor$long_wgs, loc_id, mean)[populacoes]), lat_wgs = as.vector(tapply(kentropyx_RAD_coor$lat_wgs, loc_id, mean)[populacoes]), n_ind = as.vector(table(loc_id)[populacoes]))

head(localidades)

# Quantas localidades têm 1, 2, 3 ou 4 indivíduos.
table(localidades$n_ind)

# Cobertura de cada indivíduo, do relatório do pipeline, na ordem das linhas da matriz.
cobertura_ind <- report_ind$MEAN_DEPTH

names(cobertura_ind) <- sub("_ref\\.bam$", "", sub("^.*dupmark_", "", report_ind$INDV))

cobertura_ind <- cobertura_ind[rownames(genotipes)]

summary(cobertura_ind)

localidades$cobertura <- as.vector(tapply(cobertura_ind, loc_id, mean)[populacoes])

# Camadas de fundo dos mapas, as mesmas do roteiro 1: países, formações vegetais e grandes rios.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

formacoes <- st_read(file.path("dados", "mapa_base", "formacoes.gpkg"), quiet = TRUE)

floresta <- formacoes[formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

aberto <- formacoes[!formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

rios <- st_read(file.path("dados", "mapa_base", "rios.gpkg"), quiet = TRUE)

rios <- rios[rios$scalerank <= 6, ]

# O fundo de todos os mapas desta página, guardado numa função para não repetir o código: verde para florestas úmidas, amarelo para formações abertas e secas, azul para os rios.
mapa_fundo <- function() {
  ggplot() +
    geom_sf(data = paises, fill = "grey96", colour = NA) +
    geom_sf(data = floresta, fill = "#b9d8ab", colour = NA) +
    geom_sf(data = aberto, fill = "#f2e3a1", colour = NA) +
    geom_sf(data = rios, colour = "#3f7fb5", linewidth = 0.35) +
    geom_sf(data = paises, fill = NA, colour = "grey30", linewidth = 0.25) +
    labs(x = NULL, y = NULL) +
    theme_classic() +
    theme(panel.background = element_rect(fill = "#e4eef4"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))
}

#+ fig.width=9, fig.height=6.4
mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, size = n_ind, fill = cobertura), shape = 21, colour = "grey20") +
  scale_fill_viridis_c(name = "Cobertura média\n(leituras por posição)") +
  scale_size_continuous(name = "Indivíduos", range = c(2.5, 7), breaks = 1:4) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = expression(paste("Localidades de ", italic("Kentropyx calcarata"), " e cobertura do sequenciamento simulado")))

#' Cada círculo é uma localidade. O tamanho mostra quantos indivíduos ela tem e a cor, a cobertura média deles. São `r nrow(localidades)` localidades para `r nrow(genotipes)` indivíduos, e quase todas têm um ou dois. A cobertura nunca sai igual para todos: aqui ela vai de cerca de `r round(min(cobertura_ind))` a `r round(max(cobertura_ind))` leituras por posição, sem relação com a geografia. Num conjunto real vale conferir isso, porque se os indivíduos menos sequenciados estiverem todos numa região, parte do que parecer padrão geográfico pode ser só diferença de cobertura.
#'
#' # Qualidade e cobertura das posições
#'
#' ## Qualidade
#'
#' A coluna QUAL do VCF mede a confiança de que a posição varia mesmo. O gabarito mostra o que ela separa.

# Qualidade das posições que a simulação fez variar e das que não fez, em escala logarítmica.
#+ fig.width=7, fig.height=4.2
boxplot(log10(posicoes$qualidade) ~ ifelse(tipo_posicao == "nao_simulada", "Não existem (erro)", "Existem"), col = c("grey70", "tomato"), xlab = "", ylab = "Qualidade da variante (log10)", main = "Qualidade das variantes")

abline(h = log10(30), col = "red", lty = 2)

# Quantas posições de cada tipo ficam abaixo (FALSE) e acima (TRUE) de qualidade 30.
table(tipo_posicao, qualidade_30_ou_mais = posicoes$qualidade >= 30)

#' A linha vermelha marca qualidade 30, um corte usual. Quase todas as variantes que não existem ficam abaixo dela. O corte também leva algumas variantes verdadeiras, em geral alelos raros vistos em poucas leituras.
#'
#' ## Cobertura
#'
#' A cobertura de cada posição é a média do número de leituras entre os indivíduos. O guia do INCT-GB sugere manter as posições entre um terço e duas vezes a média.

#+ fig.width=9, fig.height=3.8
barplot(sort(cobertura_ind), las = 2, cex.names = 0.5, col = "grey60", border = NA, ylab = "Leituras por posição (média)", main = "Cobertura por indivíduo")

# Cobertura média de cada posição, entre os indivíduos.
cobertura_sitio <- colMeans(DP)

summary(cobertura_sitio)

# Os dois limites: um terço e duas vezes a cobertura média das posições.
limite_min <- mean(cobertura_sitio) / 3

limite_max <- 2 * mean(cobertura_sitio)

round(c(minimo = limite_min, maximo = limite_max), 2)

# Proporção de indivíduos heterozigotos em cada SNP.
het_snp <- colMeans(genotipes == 1, na.rm = TRUE)

#+ fig.width=6.5, fig.height=4.5
plot(cobertura_sitio, het_snp, pch = 19, cex = 0.3, col = rgb(0, 0, 0, 0.2), xlab = "Leituras por indivíduo (média da posição)", ylab = "Proporção de indivíduos heterozigotos", main = "Cobertura e heterozigotos por posição")

abline(v = c(limite_min, limite_max), col = "red", lty = 2)

#' Cada ponto é uma posição. A grande maioria fica entre as duas linhas vermelhas. À direita há um grupo separado, com várias vezes a cobertura normal e quase todos os indivíduos heterozigotos. São as duas marcas de um trecho repetido: leituras de vários lugares do genoma empilhadas num só, e as diferenças entre as cópias aparecendo em todo mundo como se fossem heterozigose. Os pontos com cobertura alta e poucos heterozigotos são posições verdadeiras que ficam ao lado de um trecho repetido.

# Conferência com o gabarito: de que tipo são as posições abaixo, dentro e acima dos limites.
table(tipo_posicao, cobertura = ifelse(cobertura_sitio > limite_max, "acima", ifelse(cobertura_sitio < limite_min, "abaixo", "dentro")))

#' O limite de cima tira todos os falsos SNPs dos trechos repetidos. Tira também algumas posições verdadeiras, vizinhas deles. Com dados reais não há gabarito, mas o raciocínio é o mesmo: cobertura muito acima do normal e excesso de heterozigotos são motivos para descartar uma posição.

# Posições que passam nos filtros de qualidade e de cobertura.
posicao_ok <- posicoes$qualidade >= 30 & cobertura_sitio >= limite_min & cobertura_sitio <= limite_max

sum(posicao_ok)

#' # O problema da cobertura baixa
#'
#' Um indivíduo heterozigoto tem dois alelos diferentes numa posição, um em cada cópia do cromossomo. Cada leitura vem de uma das duas cópias, ao acaso. Com uma leitura só, vê-se um alelo. Com duas, a chance de as duas virem da mesma cópia é de 50%. Só com várias leituras os dois alelos aparecem quase sempre.
#'
#' O gabarito permite medir o que isso faz com os genótipos chamados. Separamos as células pelo número de leituras e vemos em que proporção o genótipo chamado é o verdadeiro, para os heterozigotos e para os homozigotos.

# Um exemplo: células com genótipo verdadeiro heterozigoto e exatamente duas leituras, nas posições que passaram nos filtros.
exemplo <- genotipo_verdadeiro[, posicao_ok] == 1 & DP[, posicao_ok] == 2

# Que genótipo foi chamado nessas células.
round(prop.table(table(genotipes[, posicao_ok][exemplo])), 2)

# O mesmo para cada número de leituras, de 1 a 10: proporção de acerto nos heterozigotos e nos homozigotos verdadeiros.
acerto <- matrix(NA, nrow = 2, ncol = 10, dimnames = list(c("Heterozigotos", "Homozigotos"), 1:10))

for (n_leituras in 1:10) {
  celulas <- DP[, posicao_ok] == n_leituras & !is.na(genotipes[, posicao_ok])
  certo <- genotipes[, posicao_ok] == genotipo_verdadeiro[, posicao_ok]
  acerto["Heterozigotos", n_leituras] <- mean(certo[celulas & genotipo_verdadeiro[, posicao_ok] == 1])
  acerto["Homozigotos", n_leituras] <- mean(certo[celulas & genotipo_verdadeiro[, posicao_ok] != 1])
}

round(acerto, 2)

#+ fig.width=7, fig.height=4.2
barplot(acerto, beside = TRUE, col = c("darkorange", "grey60"), border = NA, ylim = c(0, 1.15), xlab = "Número de leituras na posição", ylab = "Proporção de genótipos certos", main = "Acerto dos genótipos chamados", legend.text = TRUE, args.legend = list(x = "top", horiz = TRUE, bty = "n"))

#' Com uma ou duas leituras, cerca de metade a dois terços dos heterozigotos são chamados certo, e só a partir de cinco ou seis o acerto passa de 95%. O BCFtools não decide olhando só as leituras do indivíduo: ele leva em conta a frequência do alelo na amostra toda. É por isso que acerta alguns heterozigotos mesmo com uma leitura, e é por isso também que erra alguns homozigotos, chamando heterozigoto onde o alelo é comum.

# Proporção de genótipos certos em cada indivíduo.
acerto_ind <- rowMeans(genotipes[, posicao_ok] == genotipo_verdadeiro[, posicao_ok], na.rm = TRUE)

#+ fig.width=6, fig.height=4.5
plot(cobertura_ind, acerto_ind, pch = 19, col = "grey40", xlab = "Cobertura do indivíduo", ylab = "Proporção de genótipos certos", main = "Acerto dos genótipos e cobertura")

#' Cada ponto é um indivíduo. Nos mais sequenciados quase todos os genótipos estão certos; nos menos sequenciados, o erro passa de 10%. Qualquer medida que dependa do genótipo de cada indivíduo (heterozigosidade, parentesco, proporções de ancestralidade) carrega esse erro, e ele é maior justamente em quem foi menos sequenciado.
#'
#' # Verossimilhança de genótipo
#'
#' A saída é não fechar o genótipo. Para cada indivíduo e cada posição, calcula-se a verossimilhança de cada um dos três genótipos: a probabilidade de ver aquelas leituras se o genótipo fosse 0, 1 ou 2. As leituras de um homozigoto trazem todas o mesmo alelo, a não ser por erro de sequenciamento; as de um heterozigoto trazem cada alelo com chance de 50%. Programas como o ANGSD ([Korneliussen et al. 2014](https://doi.org/10.1186/s12859-014-0356-4)) trabalham só com essas verossimilhanças, e o VCF do BCFtools também as guarda, no campo `PL`. Aqui a conta é feita à mão, para ver de onde ela vem.

# Erro de sequenciamento por base lida.
erro <- 0.001

# Um exemplo: 3 leituras, 1 delas com o alelo alternativo. dbinom() dá a probabilidade de ver 1 leitura alternativa em 3 quando a chance de cada leitura ser alternativa é quase 0 (genótipo 0), 0,5 (genótipo 1) ou quase 1 (genótipo 2).
round(dbinom(1, size = 3, prob = c(erro, 0.5, 1 - erro)), 4)

# Outro exemplo: uma leitura só, com o alelo alternativo.
round(dbinom(1, size = 1, prob = c(erro, 0.5, 1 - erro)), 4)

#' No primeiro exemplo o heterozigoto é de longe o mais provável. No segundo, o genótipo 2 é o mais provável, mas o heterozigoto tem metade da verossimilhança dele: a leitura única não permite descartá-lo. A verossimilhança guarda essa dúvida, e o genótipo chamado a joga fora.

# O mesmo cálculo para todas as células: uma matriz de verossimilhança para cada genótipo.
vero_0 <- dbinom(AD_alt, DP, erro)

vero_1 <- dbinom(AD_alt, DP, 0.5)

vero_2 <- dbinom(AD_alt, DP, 1 - erro)

# As três verossimilhanças do primeiro indivíduo nos cinco primeiros SNPs, ao lado das leituras.
round(data.frame(leituras = DP[1, 1:5], alternativas = AD_alt[1, 1:5], vero_0 = vero_0[1, 1:5], vero_1 = vero_1[1, 1:5], vero_2 = vero_2[1, 1:5]), 3)

#' Numa célula sem nenhuma leitura as três verossimilhanças valem 1: qualquer genótipo é igualmente compatível com não ter visto nada.
#'
#' # Frequência dos alelos por população
#'
#' O roteiro 2 não usa o genótipo de cada indivíduo, e sim a frequência do alelo em cada população. Essa frequência pode ser estimada direto das verossimilhanças, sem decidir o genótipo de ninguém: procura-se a frequência que melhor explica as leituras de todos os indivíduos da população. A conta é feita por aproximações sucessivas. Parte-se de uma frequência qualquer; com ela, calcula-se quantas cópias do alelo se espera em cada indivíduo, pesando cada genótipo pela sua verossimilhança; a média dessas cópias dá uma frequência melhor, e repete-se.

frequencia_por_verossimilhanca <- function(v0, v1, v2, n_passos = 30) {
  # Ponto de partida: 0,5 em todos os SNPs.
  p <- rep(0.5, ncol(v0))
  for (passo in 1:n_passos) {
    # Peso de cada genótipo em cada indivíduo: a verossimilhança vezes a proporção esperada daquele genótipo quando a frequência do alelo é p.
    peso_0 <- t(t(v0) * (1 - p)^2)
    peso_1 <- t(t(v1) * 2 * p * (1 - p))
    peso_2 <- t(t(v2) * p^2)
    # Número esperado de cópias do alelo em cada indivíduo; a média, dividida por 2, é a nova frequência.
    p <- colMeans((peso_1 + 2 * peso_2) / (peso_0 + peso_1 + peso_2)) / 2
  }
  p
}

# Um exemplo: a população com mais indivíduos.
pop_exemplo <- names(which.max(table(loc_id)))

linhas <- which(loc_id == pop_exemplo)

rownames(genotipes)[linhas]

freq_exemplo <- frequencia_por_verossimilhanca(vero_0[linhas, ], vero_1[linhas, ], vero_2[linhas, ])

# Em oito SNPs que passaram nos filtros: as leituras alternativas e o total de leituras somados na população, a frequência estimada pelas verossimilhanças, a calculada com os genótipos chamados e a verdadeira.
oito <- which(posicao_ok)[1:8]

round(data.frame(alternativas = colSums(AD_alt[linhas, oito]), leituras = colSums(DP[linhas, oito]), verossimilhanca = freq_exemplo[oito], chamados = colMeans(genotipes[linhas, oito], na.rm = TRUE) / 2, verdadeira = colMeans(genotipo_verdadeiro[linhas, oito]) / 2), 2)

#' Agora todas as populações, guardando as duas estimativas e a frequência verdadeira.

# Três tabelas vazias: populações nas linhas, SNPs nas colunas.
AllFreq <- matrix(NA, nrow = length(populacoes), ncol = ncol(genotipes), dimnames = list(populacoes, colnames(genotipes)))

freq_chamados <- AllFreq

freq_verdadeira <- AllFreq

for (pop in populacoes) {

  linhas <- which(loc_id == pop)

  AllFreq[pop, ] <- frequencia_por_verossimilhanca(vero_0[linhas, , drop = FALSE], vero_1[linhas, , drop = FALSE], vero_2[linhas, , drop = FALSE])

  # Onde a população não tem nenhuma leitura, não há o que estimar.
  AllFreq[pop, colSums(DP[linhas, , drop = FALSE]) == 0] <- NA

  freq_chamados[pop, ] <- colMeans(genotipes[linhas, , drop = FALSE], na.rm = TRUE) / 2

  freq_verdadeira[pop, ] <- colMeans(genotipo_verdadeiro[linhas, , drop = FALSE]) / 2
}

dim(AllFreq)

# Proporção de células sem estimativa.
round(mean(is.na(AllFreq)), 3)

# Correlação de cada estimativa com a frequência verdadeira, nas posições que passaram nos filtros.
cor_verossimilhanca <- cor(as.vector(AllFreq[, posicao_ok]), as.vector(freq_verdadeira[, posicao_ok]), use = "complete.obs")

cor_chamados <- cor(as.vector(freq_chamados[, posicao_ok]), as.vector(freq_verdadeira[, posicao_ok]), use = "complete.obs")

round(c(verossimilhanca = cor_verossimilhanca, chamados = cor_chamados), 3)

# Erro médio da frequência estimada pelas verossimilhanças (raiz do erro quadrático médio), conforme o número de indivíduos da população.
erro_freq <- sapply(1:max(localidades$n_ind), function(n) sqrt(mean((AllFreq[localidades$n_ind == n, posicao_ok] - freq_verdadeira[localidades$n_ind == n, posicao_ok])^2, na.rm = TRUE)))

names(erro_freq) <- 1:max(localidades$n_ind)

round(erro_freq, 3)

#+ fig.width=6, fig.height=5.2
# Um sorteio de 20 mil células, para o gráfico não ficar carregado. set.seed() faz o sorteio sair igual toda vez.
set.seed(1)

sorteio <- sample(which(!is.na(AllFreq) & col(AllFreq) %in% which(posicao_ok)), 20000)

plot(jitter(freq_verdadeira[sorteio], amount = 0.02), AllFreq[sorteio], pch = 19, cex = 0.3, col = rgb(0, 0, 0, 0.15), xlab = "Frequência verdadeira na população", ylab = "Frequência estimada pelas verossimilhanças", main = "Frequência dos alelos por população")

abline(0, 1, col = "red", lty = 2)

#' Cada ponto é um SNP numa população. A estimativa acompanha a frequência verdadeira, com um espalhamento que vem de haver poucas leituras e poucos indivíduos por população: o erro médio cai conforme a população tem mais indivíduos (tabela acima). A estimativa pelas verossimilhanças fica um pouco mais perto da verdade que a feita com os genótipos chamados (correlações de `r format(round(cor_verossimilhanca, 3), decimal.mark = ",")` e `r format(round(cor_chamados, 3), decimal.mark = ",")`). A diferença é pequena porque, na média de uma população, os erros dos genótipos chamados em parte se compensam. O que mais limita a precisão aqui é ter um ou dois indivíduos por localidade.
#'
#' # Filtros
#'
#' Às posições que passaram nos filtros de qualidade e de cobertura aplicamos os dois filtros do tutorial: até 20% de dados faltantes e MAF de pelo menos 0,05. No guia do INCT-GB os mesmos filtros são feitos com o BCFtools (`bcftools view -i 'F_MISSING <= 0.2'` e `bcftools view -q 0.05:minor`).

# Proporção de indivíduos sem genótipo em cada SNP.
faltantes_snp <- colMeans(is.na(genotipes))

# Frequência do alelo alternativo no conjunto todo e a do alelo menos comum (MAF).
freq_geral <- colMeans(genotipes, na.rm = TRUE) / 2

maf <- pmin(freq_geral, 1 - freq_geral)

# Quantos SNPs passam em cada filtro, e em todos juntos.
c(total = ncol(genotipes), qualidade = sum(posicoes$qualidade >= 30), cobertura = sum(cobertura_sitio >= limite_min & cobertura_sitio <= limite_max), faltantes = sum(faltantes_snp <= 0.2), maf = sum(maf >= 0.05), todos = sum(posicao_ok & faltantes_snp <= 0.2 & maf >= 0.05))

SNP_to_keep <- which(posicao_ok & faltantes_snp <= 0.2 & maf >= 0.05)

# De que tipo são os SNPs que ficaram.
table(tipo_posicao[SNP_to_keep])

#+ fig.width=6, fig.height=4
hist(maf[posicao_ok], breaks = 50, col = "grey60", border = "white", xlab = "Frequência do alelo menos comum (MAF)", ylab = "Número de SNPs", main = "Alelos raros")

abline(v = 0.05, col = "red", lty = 2)

#' Depois dos filtros de qualidade e de cobertura, o que mais tira SNPs é o de MAF. No genoma completo há muitas variantes raras, várias delas restritas a um grupo genético, que o RAD-seq já filtrado do tutorial não mostra. Nenhuma variante falsa passa pelos filtros todos.
#'
#' # Desequilíbrio de ligação
#'
#' SNPs vizinhos no cromossomo são herdados juntos, e por isso os alelos de um ajudam a prever os do outro. A medida usual dessa associação é o r²: o quadrado da correlação entre os genótipos de dois SNPs, que vai de 0 (independentes) a 1 (um prevê o outro por completo). A associação se desfaz com a distância, porque a recombinação separa trechos distantes.
#'
#' Num conjunto com estrutura genética forte há uma complicação. Alelos de SNPs distantes, até de cromossomos diferentes, também aparecem associados, só porque os grupos genéticos têm frequências diferentes em muitos SNPs. Para ver a ligação física entre vizinhos, o mais simples é medir dentro de um grupo genético. Usamos o grupo com mais indivíduos do roteiro 1.

# Proporções de ancestralidade do roteiro 1, na ordem das linhas da matriz.
qmatrix <- as.matrix(read.csv(file.path("outputs", "01_estrutura_genetica", "qmatrix_Ken_calcarata.csv"), row.names = 1))

qmatrix <- qmatrix[rownames(genotipes), ]

# Grupo dominante de cada indivíduo e quantos indivíduos têm mais de 70% de ancestralidade em cada grupo.
grupo <- colnames(qmatrix)[max.col(qmatrix)]

table(grupo[apply(qmatrix, 1, max) > 0.7])

maior_grupo <- names(which.max(table(grupo[apply(qmatrix, 1, max) > 0.7])))

ind_grupo <- which(grupo == maior_grupo & apply(qmatrix, 1, max) > 0.7)

length(ind_grupo)

# SNPs filtrados que variam dentro desse grupo (MAF de pelo menos 0,1 no grupo) e têm poucos dados faltantes nele.
freq_no_grupo <- colMeans(genotipes[ind_grupo, ], na.rm = TRUE) / 2

snps_ld <- SNP_to_keep[pmin(freq_no_grupo, 1 - freq_no_grupo)[SNP_to_keep] >= 0.1 & colMeans(is.na(genotipes[ind_grupo, SNP_to_keep])) <= 0.2]

length(snps_ld)

# Um exemplo: o r² entre os dois primeiros SNPs dessa lista, que são vizinhos no scaffold 1.
posicoes[snps_ld[1:2], ]

cor(genotipes[ind_grupo, snps_ld[1]], genotipes[ind_grupo, snps_ld[2]], use = "complete.obs")^2

#' Para ver como o r² muda com a distância, calculamos o r² de todos os pares de SNPs do mesmo scaffold, nos cinco primeiros scaffolds, e tiramos a média por faixa de distância. Fazemos a conta duas vezes: dentro do grupo e com todos os indivíduos.

r2_por_distancia <- function(matriz, snps) {
  resultado <- NULL
  for (s in unique(posicoes$scaffold[snps])) {
    do_scaffold <- snps[posicoes$scaffold[snps] == s]
    # r² entre todos os pares de SNPs do scaffold, e a distância entre eles em bases.
    r2 <- cor(matriz[, do_scaffold], use = "pairwise.complete.obs")^2
    distancia <- abs(outer(posicoes$posicao[do_scaffold], posicoes$posicao[do_scaffold], "-"))
    # Cada par uma vez só (a metade de cima da matriz).
    resultado <- rbind(resultado, data.frame(distancia = distancia[upper.tri(distancia)], r2 = r2[upper.tri(r2)]))
  }
  resultado
}

cinco_scaffolds <- posicoes$scaffold %in% paste0("scaffold_", 1:5)

ld_grupo <- r2_por_distancia(genotipes[ind_grupo, ], snps_ld[cinco_scaffolds[snps_ld]])

ld_todos <- r2_por_distancia(genotipes, SNP_to_keep[cinco_scaffolds[SNP_to_keep]])

# Faixas de distância, em bases, e o r² médio em cada uma.
faixas <- c(0, 1000, 2000, 5000, 10000, 20000, 30000, 50000, 100000, 200000)

r2_grupo <- tapply(ld_grupo$r2, cut(ld_grupo$distancia, faixas), mean, na.rm = TRUE)

r2_todos <- tapply(ld_todos$r2, cut(ld_todos$distancia, faixas), mean, na.rm = TRUE)

round(rbind(grupo = r2_grupo, todos = r2_todos), 3)

#+ fig.width=7, fig.height=4.5
# No eixo horizontal, o meio de cada faixa de distância, em milhares de bases (kb), em escala logarítmica.
meio_faixa <- (faixas[-1] + faixas[-length(faixas)]) / 2000

plot(meio_faixa, r2_grupo, type = "b", pch = 19, log = "x", ylim = c(0, max(r2_grupo) * 1.1), xlab = "Distância entre os SNPs (kb)", ylab = "r² médio", main = "Desequilíbrio de ligação e distância")

lines(meio_faixa, r2_todos, type = "b", pch = 1, lty = 2)

legend("topright", legend = c("Dentro do maior grupo genético", "Todos os indivíduos"), pch = c(19, 1), lty = c(1, 2), bty = "n")

#' Dentro do grupo, SNPs a menos de mil bases um do outro têm r² médio perto de `r format(round(r2_grupo[1], 2), decimal.mark = ",")`, e a associação cai até se estabilizar a partir de umas 20 mil bases. O valor em que ela se estabiliza não é zero porque, com poucos indivíduos, sempre sobra alguma correlação por acaso. Com todos os indivíduos juntos a curva quase não cai: o que domina é a associação criada pela estrutura genética, que não depende da distância.
#'
#' ## Um SNP a cada 10 mil bases
#'
#' Os métodos de estrutura genética (sNMF, PCA) supõem SNPs independentes. No RAD-seq, o tutorial resolveu isso ficando com um SNP por locus. O equivalente aqui é o desbaste: percorrer cada scaffold e ficar com um SNP a cada tantas bases. Pela curva acima, 10 mil bases bastam para tirar a maior parte da ligação entre vizinhos. Programas como o PLINK e o ngsLD ([Fox et al. 2019](https://doi.org/10.1093/bioinformatics/btz200)) fazem um desbaste mais fino, olhando o r² de cada par. No guia do INCT-GB este passo ("obtenção de sítios independentes") ainda está por escrever.

# Percorre os SNPs na ordem do genoma e mantém um SNP sempre que ele está a pelo menos distancia_minima bases do último mantido no mesmo scaffold.
desbastar <- function(scaffold, posicao, distancia_minima) {
  manter <- rep(FALSE, length(posicao))
  ultimo_scaffold <- ""
  ultima_posicao <- -Inf
  for (i in seq_along(posicao)) {
    if (scaffold[i] != ultimo_scaffold | posicao[i] - ultima_posicao >= distancia_minima) {
      manter[i] <- TRUE
      ultimo_scaffold <- scaffold[i]
      ultima_posicao <- posicao[i]
    }
  }
  manter
}

SNP_estrutura <- SNP_to_keep[desbastar(posicoes$scaffold[SNP_to_keep], posicoes$posicao[SNP_to_keep], distancia_minima = 10000)]

# Antes e depois do desbaste.
c(filtrados = length(SNP_to_keep), desbastados = length(SNP_estrutura))

# Os primeiros SNPs mantidos: as posições ficam a pelo menos 10 mil bases umas das outras.
head(posicoes[SNP_estrutura, 1:3])

#' # As duas tabelas do tutorial
#'
#' Com isso temos o que os roteiros pedem.
#'
#' A primeira tabela é a matriz de genótipos do roteiro 1: indivíduos nas linhas, SNPs desbastados nas colunas, valores 0, 1 e 2, NA nos dados faltantes.

genotipes_t <- genotipes[, SNP_estrutura]

dim(genotipes_t)

genotipes_t[1:6, 1:4]

#' A segunda é a tabela de frequências por população do roteiro 2, com todos os SNPs filtrados. Aqui o desbaste não entra: na associação com o clima, cada SNP é testado, e os vizinhos ajudam a ver o sinal. Como a RDA não aceita células vazias, as poucas que ficaram sem estimativa recebem a frequência média do SNP entre as populações. O roteiro 2 faz um preenchimento mais cuidadoso, com os grupos do sNMF.

AllFreq <- AllFreq[, SNP_to_keep]

for (snp in which(colSums(is.na(AllFreq)) > 0)) {
  AllFreq[is.na(AllFreq[, snp]), snp] <- mean(AllFreq[, snp], na.rm = TRUE)
}

# Como no roteiro 2, ficam os SNPs com frequência média entre populações entre 0,05 e 0,95.
freq_mean <- colMeans(AllFreq)

AllFreq <- AllFreq[, freq_mean >= 0.05 & freq_mean <= 0.95]

dim(AllFreq)

round(AllFreq[1:5, 1:5], 2)

#' ## A estrutura genética reaparece?
#'
#' Uma conferência rápida: a PCA dos genótipos, como no fim do roteiro 1, feita com os genótipos chamados e com os verdadeiros. As cores são as dos grupos do roteiro 1.

# As mesmas cores do roteiro 1: o grupo mais ao norte em cinza e os outros de oeste para leste.
centro_long <- apply(qmatrix, 2, function(q) weighted.mean(kentropyx_RAD_coor$long_wgs, q))

centro_lat <- apply(qmatrix, 2, function(q) weighted.mean(kentropyx_RAD_coor$lat_wgs, q))

norte <- which.max(centro_lat)

oeste_para_leste <- setdiff(order(centro_long), norte)

my.colors <- rep(NA, ncol(qmatrix))

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

names(my.colors) <- colnames(qmatrix)

# A PCA não aceita NA: cada célula vazia recebe a média do SNP.
genotipes_pca <- apply(genotipes_t, 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })

pca_chamados <- prcomp(genotipes_pca, center = TRUE, scale. = FALSE)

pca_verdadeiros <- prcomp(genotipo_verdadeiro[, SNP_estrutura], center = TRUE, scale. = FALSE)

# Porcentagem da variação nos três primeiros eixos, nas duas PCAs.
variancia_chamados <- 100 * pca_chamados$sdev^2 / sum(pca_chamados$sdev^2)

variancia_verdadeiros <- 100 * pca_verdadeiros$sdev^2 / sum(pca_verdadeiros$sdev^2)

round(rbind(chamados = variancia_chamados[1:3], verdadeiros = variancia_verdadeiros[1:3]), 1)

#+ fig.width=9, fig.height=4.6
par(mfrow = c(1, 2))

plot(pca_chamados$x[, 1], pca_chamados$x[, 2], pch = 21, bg = my.colors[grupo], cex = 1.4, xlab = paste0("PC1 (", round(variancia_chamados[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_chamados[2], 1), "%)"), main = "Genótipos chamados")

plot(pca_verdadeiros$x[, 1], pca_verdadeiros$x[, 2], pch = 21, bg = my.colors[grupo], cex = 1.4, xlab = paste0("PC1 (", round(variancia_verdadeiros[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_verdadeiros[2], 1), "%)"), main = "Genótipos verdadeiros")

par(mfrow = c(1, 1))

#' Os grupos do roteiro 1 aparecem separados nos dois gráficos, e na mesma disposição (o sinal de um eixo de PCA é arbitrário, então um gráfico pode sair espelhado em relação ao outro). Com os genótipos chamados, os dois primeiros eixos guardam uma parte um pouco menor da variação: o resto é o ruído dos genótipos errados. Com estrutura forte como a desta espécie, 4 leituras por posição bastam para recuperar os grupos. Para estimar proporções de ancestralidade com cobertura baixa, o caminho mais seguro são os programas que partem das verossimilhanças, como o PCAngsd ([Meisner & Albrechtsen 2018](https://doi.org/10.1534/genetics.118.301336)) e o NGSadmix ([Skotte et al. 2013](https://doi.org/10.1534/genetics.113.154138)).

# O primeiro eixo da PCA no mapa: a média dos indivíduos de cada localidade.
localidades$PC1 <- as.vector(tapply(pca_chamados$x[, 1], loc_id, mean)[populacoes])

#+ fig.width=9, fig.height=6.4
mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = PC1), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "PC1") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = "Primeiro eixo da PCA dos genótipos simulados, por localidade")

#' No mapa, o primeiro eixo separa as localidades do oeste das do leste da Amazônia e da Mata Atlântica, o mesmo contraste principal do roteiro 1. É o esperado: a simulação copiou os grupos genéticos dos dados reais.
#'
#' # De volta ao caminho principal
#'
#' A tabela `AllFreq` entra no roteiro 2 no lugar da tabela de RAD-seq. Para mostrar o que o genoma completo acrescenta, rodamos aqui só o modelo final daquele roteiro: a RDA das frequências contra as quatro variáveis climáticas, descontada a estrutura neutra. As explicações estão no [roteiro 2](02_associacao_genoma_ambiente.html#o-modelo-final). A função `rdadapt` é a de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722).

# O clima de cada população, já padronizado, do roteiro 2.
Env <- readRDS(file.path("outputs", "02_associacao_genoma_ambiente", "resultados_GEA.rds"))$Env

# Tem que dar TRUE: as populações estão na mesma ordem nas duas tabelas.
all(rownames(Env) == rownames(AllFreq))

# A estrutura neutra: os três primeiros eixos de uma PCA das frequências, feita só com os SNPs desbastados.
pca <- rda(AllFreq[, colnames(AllFreq) %in% colnames(genotipes_t)], scale = TRUE)

PCs <- scores(pca, choices = 1:3, display = "sites", scaling = 0)

Variables <- data.frame(PCs, Env)

head(round(Variables, 2))

rdadapt <- function(rda, K) {
  # Posição de cada SNP nos K primeiros eixos, padronizada.
  zscores <- apply(rda$CCA$v[, 1:K], 2, scale)
  # Distância robusta de cada SNP ao centro da nuvem.
  distancia <- covRob(zscores, distance = TRUE, na.action = na.omit, estim = "pairwiseGK")$dist
  # Fator de inflação genômica: quanto as distâncias estão infladas em relação ao esperado por acaso.
  gif <- median(distancia) / qchisq(0.5, df = K)
  # Valor de p de cada SNP, depois de corrigir a inflação.
  p.values <- pchisq(distancia / gif, df = K, lower.tail = FALSE)
  list(gif = gif, resultado = data.frame(p.values = p.values, q.values = qvalue(p.values)$qvalues))
}

# O modelo do roteiro 2, guardado numa função porque vai ser usado de novo mais abaixo: a RDA, o número de eixos que somam pelo menos 80% da variação explicada pelo clima, e o valor de p de cada SNP.
rodar_rda <- function(frequencias) {
  modelo <- rda(frequencias ~ bio_4 + bio_5 + bio_15 + bio_18 + Condition(PC1 + PC2 + PC3), data = Variables)
  K <- max(2, which(summary(modelo)$concont$importance[3, ] >= 0.8)[1])
  saida <- rdadapt(modelo, K)
  data.frame(posicoes[match(colnames(frequencias), posicoes$id), 1:3], logp = -log10(saida$resultado$p.values))
}

resultado <- rodar_rda(AllFreq)

head(resultado)

# Limite de Bonferroni, como no roteiro 2, na escala do gráfico, e os SNPs candidatos.
thres_env <- -log10(0.01 / nrow(resultado))

round(thres_env, 1)

outliers_RDA <- resultado$id[resultado$logp > thres_env]

length(outliers_RDA)

#' ## O resultado ao longo do genoma
#'
#' No roteiro 2, o gráfico de Manhattan põe os SNPs na ordem das colunas da tabela, que não quer dizer nada. Aqui a ordem é a do genoma: scaffold por scaffold, posição por posição.

# Número do scaffold e posição ao longo do genoma inteiro, em milhões de bases (os scaffolds postos em fila, 1 Mb cada).
resultado$n_scaffold <- as.numeric(sub("scaffold_", "", resultado$scaffold))

resultado$posicao_genoma <- (resultado$n_scaffold - 1) + resultado$posicao / 1e6

# As regiões sob seleção da simulação, com a posição na mesma escala.
regioes <- gabarito$regioes

regioes$posicao_genoma <- as.numeric(sub("scaffold_", "", regioes$scaffold)) - 1 + regioes$centro / 1e6

regioes

# O gráfico de Manhattan, numa função: scaffolds em tons alternados de cinza, candidatos em laranja, triângulos nas regiões sob seleção da simulação e uma barra preta na inversão.
manhattan <- function(resultado, candidatos, titulo) {
  topo <- max(resultado$logp) * 1.12
  plot(resultado$posicao_genoma, resultado$logp, pch = 19, cex = 0.4, col = ifelse(resultado$id %in% candidatos, "darkorange", ifelse(resultado$n_scaffold %% 2 == 1, "grey45", "grey75")), xaxt = "n", xlab = "Scaffold", ylab = "-log10(p)", ylim = c(0, topo), main = titulo)
  axis(1, at = 1:20 - 0.5, labels = 1:20, cex.axis = 0.8)
  abline(h = thres_env, col = "red", lty = 2)
  points(regioes$posicao_genoma, rep(topo * 0.98, nrow(regioes)), pch = 25, bg = "black", cex = 0.9)
  n_inversao <- as.numeric(sub("scaffold_", "", gabarito$inversao$scaffold)) - 1
  segments(n_inversao + gabarito$inversao$inicio / 1e6, topo * 0.98, n_inversao + gabarito$inversao$fim / 1e6, topo * 0.98, lwd = 4)
}

#+ fig.width=10, fig.height=4.5
manhattan(resultado, outliers_RDA, "RDA: associação com o clima ao longo do genoma")

#' Cada ponto é um SNP, e quanto mais alto, menor o valor de p. A linha vermelha é o limite de Bonferroni. No alto, os triângulos marcam as oito regiões em que a simulação pôs seleção e a barra preta marca a inversão. Duas coisas aparecem que o gráfico do roteiro 2 não tem como mostrar. Onde há sinal, ele não é um ponto isolado: vários SNPs vizinhos sobem juntos e formam um pico. E um dos sinais não é um pico, e sim um platô de meio milhão de bases no scaffold 10.

# Quantos candidatos há em cada scaffold.
table(factor(resultado$scaffold[resultado$id %in% outliers_RDA], levels = paste0("scaffold_", 1:20)))

# O scaffold com mais candidatos, e o SNP de menor valor de p fora dele.
scaffold_plato <- names(which.max(table(resultado$scaffold[resultado$id %in% outliers_RDA])))

melhor <- which(resultado$logp == max(resultado$logp[resultado$scaffold != scaffold_plato]))[1]

resultado[melhor, ]

perto <- resultado$scaffold == resultado$scaffold[melhor] & abs(resultado$posicao - resultado$posicao[melhor]) <= 150000

#+ fig.width=10, fig.height=4.4
par(mfrow = c(1, 2))

plot(resultado$posicao[perto] / 1000, resultado$logp[perto], pch = 19, col = "grey40", xlab = paste0("Posição no ", sub("_", " ", resultado$scaffold[melhor]), " (kb)"), ylab = "-log10(p)", main = "Um pico, de perto")

abline(h = thres_env, col = "red", lty = 2)

plot(resultado$posicao[resultado$scaffold == scaffold_plato] / 1000, resultado$logp[resultado$scaffold == scaffold_plato], pch = 19, col = "grey40", xlab = paste0("Posição no ", sub("_", " ", scaffold_plato), " (kb)"), ylab = "-log10(p)", main = "O platô, de perto")

abline(h = thres_env, col = "red", lty = 2)

par(mfrow = c(1, 1))

#' À esquerda, um pico: o sinal sobe e desce em poucas dezenas de milhares de bases, que é a distância em que a ligação entre vizinhos se desfaz. À direita, o platô: centenas de SNPs com valor de p parecido ao longo de 500 mil bases, com bordas abruptas. Um pico aponta para um ponto do genoma. Um platô com essas bordas diz que o trecho inteiro é herdado como uma coisa só, e é o assunto da [última parte](#um-bloco-que-não-recombina).

# O alelo do pico no mapa: a frequência do SNP de menor valor de p fora do platô, em cada localidade.
localidades$freq_pico <- AllFreq[, resultado$id[melhor]]

#+ fig.width=9, fig.height=6.4
mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = freq_pico), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_viridis_c(name = "Frequência\ndo alelo", limits = c(0, 1)) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = paste0("Frequência do alelo do SNP ", resultado$id[melhor], " por localidade"))

#' O mapa mostra o que está por trás de um ponto alto no gráfico de Manhattan: um alelo comum numa parte da distribuição e raro na outra. Com um ou dois indivíduos por localidade, a frequência só pode valer poucos números (0, 0,25, 0,5, 0,75 ou 1), e o gradiente aparece no conjunto das localidades, não em cada uma.
#'
#' ## Quantas regiões foram encontradas
#'
#' Com o gabarito dá para fazer a conta que em dados reais não se faz: de cada região simulada, qual foi o maior valor no gráfico e quantos SNPs passaram do limite.

# De que tipo é, e a que região da simulação pertence, cada SNP da tabela de resultados.
resultado$tipo <- gabarito$sitios$tipo[match(resultado$id, gabarito$sitios$id)]

resultado$regiao <- gabarito$sitios$regiao[match(resultado$id, gabarito$sitios$id)]

# Os candidatos, por tipo.
table(resultado$tipo[resultado$id %in% outliers_RDA])

resumo_regioes <- function(resultado, candidatos) {
  tabela <- regioes[, c("scaffold", "variavel", "efeito")]
  tabela$maior_logp <- round(as.vector(tapply(resultado$logp, factor(resultado$regiao, levels = 1:nrow(regioes)), max)), 1)
  tabela$n_candidatos <- as.vector(table(factor(resultado$regiao[resultado$id %in% candidatos], levels = 1:nrow(regioes))))
  tabela
}

regioes_rda <- resumo_regioes(resultado, outliers_RDA)

regioes_rda

# Candidatos neutros: falsos positivos.
falsos_rda <- sum(resultado$tipo[resultado$id %in% outliers_RDA] == "neutro")

falsos_rda

#' Dos `r length(outliers_RDA)` candidatos, `r sum(resultado$tipo[resultado$id %in% outliers_RDA] == "inversao")` estão no platô do scaffold 10. Contados como SNPs, eles são a grande maioria do resultado; contados como o que são, um trecho herdado em bloco, são um candidato só. Das `r nrow(regioes)` regiões pequenas sob seleção, `r sum(regioes_rda$n_candidatos > 0)` têm pelo menos um SNP acima do limite, e `r falsos_rda` candidatos são neutros, isto é, falsos positivos. Os efeitos simulados são fortes (na coluna `efeito`, 2,5 quer dizer um alelo que vai de raro a quase fixado ao longo do gradiente da variável), e ainda assim nem toda região é encontrada. O genoma inteiro muda o que se vê, mas não muda o que limita o teste: as populações são as mesmas 35 do tutorial principal, com poucos indivíduos em cada uma.
#'
#' # Além dos SNPs
#'
#' ::: {.em-construcao}
#' **Parte experimental.** Daqui para a frente não é tutorial. São primeiras tentativas, com dados simulados, de olhar para o que o genoma inteiro tem além de SNPs soltos. Os métodos são versões simples do que os artigos citados fazem, e nada aqui foi validado.
#' :::
#'
#' ## Um bloco que não recombina
#'
#' O platô do gráfico de Manhattan sugere um trecho herdado em bloco. Um jeito de procurar trechos assim sem olhar para o clima é a PCA em janelas ([Li & Ralph 2019](https://doi.org/10.1534/genetics.118.301747)): cortar o genoma em pedaços, fazer uma PCA dos genótipos em cada pedaço e ver onde o padrão destoa do resto do genoma. Num trecho comum, o primeiro eixo guarda a mesma estrutura genética de sempre. Num bloco que não recombina, quase toda a variação do trecho se resume a quantas cópias de cada versão do bloco o indivíduo tem.

# Genótipos chamados dos SNPs filtrados, com a média do SNP no lugar dos dados faltantes.
genotipes_cheia <- apply(genotipes[, SNP_to_keep], 2, function(x) { x[is.na(x)] <- mean(x, na.rm = TRUE); x })

# Janelas de 100 mil bases: dez por scaffold.
janelas_pca <- data.frame(scaffold = rep(paste0("scaffold_", 1:20), each = 10), inicio = rep(seq(0, 900000, 100000), 20))

janelas_pca$fim <- janelas_pca$inicio + 100000

# Um exemplo: a primeira janela. Quantos SNPs ela tem e que porcentagem da variação fica no primeiro eixo da PCA.
na_janela <- which(posicoes$scaffold[SNP_to_keep] == janelas_pca$scaffold[1] & posicoes$posicao[SNP_to_keep] > janelas_pca$inicio[1] & posicoes$posicao[SNP_to_keep] <= janelas_pca$fim[1])

length(na_janela)

pca_janela <- prcomp(genotipes_cheia[, na_janela])

round(100 * pca_janela$sdev[1]^2 / sum(pca_janela$sdev^2), 1)

# Agora todas as janelas.
janelas_pca$n_snps <- NA

janelas_pca$pc1 <- NA

for (j in 1:nrow(janelas_pca)) {
  na_janela <- which(posicoes$scaffold[SNP_to_keep] == janelas_pca$scaffold[j] & posicoes$posicao[SNP_to_keep] > janelas_pca$inicio[j] & posicoes$posicao[SNP_to_keep] <= janelas_pca$fim[j])
  pca_janela <- prcomp(genotipes_cheia[, na_janela])
  janelas_pca$n_snps[j] <- length(na_janela)
  janelas_pca$pc1[j] <- 100 * pca_janela$sdev[1]^2 / sum(pca_janela$sdev^2)
}

summary(janelas_pca$pc1)

# Janelas que destoam: mais de cinco desvios (medidos de forma robusta, pela mediana) acima da mediana do genoma.
limite_pc1 <- median(janelas_pca$pc1) + 5 * mad(janelas_pca$pc1)

janelas_pca[janelas_pca$pc1 > limite_pc1, ]

#+ fig.width=10, fig.height=4
plot(1:nrow(janelas_pca) / 10 - 0.05, janelas_pca$pc1, type = "h", lwd = 3, col = ifelse(janelas_pca$pc1 > limite_pc1, "darkorange", ifelse(as.numeric(sub("scaffold_", "", janelas_pca$scaffold)) %% 2 == 1, "grey45", "grey75")), xaxt = "n", xlab = "Scaffold", ylab = "Variação no primeiro eixo (%)", main = "PCA em janelas de 100 mil bases")

axis(1, at = 1:20 - 0.5, labels = 1:20, cex.axis = 0.8)

abline(h = limite_pc1, col = "red", lty = 2)

#' Cada barra é uma janela de 100 mil bases. Na maior parte do genoma, o primeiro eixo guarda perto de `r round(median(janelas_pca$pc1))`% da variação. Cinco janelas seguidas do scaffold 10 passam muito disso, e são as mesmas do platô.

# O bloco: da primeira à última janela que destoa.
bloco <- janelas_pca[janelas_pca$pc1 > limite_pc1, ]

bloco_scaffold <- bloco$scaffold[1]

bloco_inicio <- min(bloco$inicio)

bloco_fim <- max(bloco$fim)

c(bloco_scaffold, bloco_inicio, bloco_fim)

# A PCA só dos SNPs do bloco.
no_bloco <- which(posicoes$scaffold[SNP_to_keep] == bloco_scaffold & posicoes$posicao[SNP_to_keep] > bloco_inicio & posicoes$posicao[SNP_to_keep] <= bloco_fim)

length(no_bloco)

pca_bloco <- prcomp(genotipes_cheia[, no_bloco])

variancia_bloco <- 100 * pca_bloco$sdev^2 / sum(pca_bloco$sdev^2)

# Separar os indivíduos em três grupos ao longo do primeiro eixo. set.seed() faz o agrupamento sair igual toda vez.
set.seed(1)

grupos_bloco <- kmeans(pca_bloco$x[, 1], centers = 3, nstart = 20)

# Numerar os grupos na ordem do eixo: 0, 1 e 2.
arranjo <- as.vector(rank(grupos_bloco$centers)[grupos_bloco$cluster]) - 1

names(arranjo) <- rownames(genotipes)

table(arranjo)

# Proporção de posições heterozigotas de cada indivíduo dentro do bloco.
het_bloco <- rowMeans(genotipes[, SNP_to_keep][, no_bloco] == 1, na.rm = TRUE)

round(tapply(het_bloco, arranjo, mean), 2)

#' Os indivíduos caem em três grupos, e o do meio tem muito mais posições heterozigotas no bloco que os outros dois. É a assinatura de um trecho com duas versões que não recombinam entre si: os grupos das pontas são os indivíduos com duas cópias da mesma versão, e o do meio, os que têm uma de cada.
#'
#' Só com SNPs não dá para afirmar que o bloco é uma inversão, nem dizer qual das duas versões é a invertida. Um trecho de recombinação muito baixa por outro motivo deixaria um padrão parecido. A prova de uma inversão está nas leituras que atravessam as bordas dela: num cromossomo com o arranjo invertido, essas leituras não se encaixam inteiras no genoma de referência e são mapeadas em dois pedaços. O relatório do samtools flagstat conta essas leituras partidas (`supplementary`).

# Número de leituras partidas de cada indivíduo, tirado do relatório de mapeamento (quarta linha depois do nome).
linhas_ind <- grep("^==", flagstat)

partidas <- as.numeric(sub(" .*", "", flagstat[linhas_ind + 4]))

names(partidas) <- sub("^== ", "", flagstat[linhas_ind])

partidas <- partidas[rownames(genotipes)]

# Para comparar indivíduos com coberturas diferentes: leituras partidas por unidade de cobertura, em média, em cada grupo.
round(tapply(partidas / cobertura_ind, arranjo, mean), 2)

# O grupo das pontas com mais leituras partidas é o que tem duas cópias do arranjo invertido. Se ele saiu com o número 0, a numeração é invertida, para que o número seja sempre o de cópias do arranjo invertido.
if (mean((partidas / cobertura_ind)[arranjo == 0]) > mean((partidas / cobertura_ind)[arranjo == 2])) {
  arranjo <- 2 - arranjo
}

table(arranjo)

cores_arranjo <- c("#2166ac", "#b2abd2", "#b2182b")

#+ fig.width=10, fig.height=4.2
par(mfrow = c(1, 3))

plot(pca_bloco$x[, 1], pca_bloco$x[, 2], pch = 21, bg = cores_arranjo[arranjo + 1], cex = 1.5, xlab = paste0("PC1 (", round(variancia_bloco[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_bloco[2], 1), "%)"), main = "PCA só do bloco")

boxplot(het_bloco ~ arranjo, col = cores_arranjo, xlab = "Cópias do arranjo invertido", ylab = "Proporção de posições heterozigotas no bloco", main = "Heterozigotos no bloco")

boxplot(partidas / cobertura_ind ~ arranjo, col = cores_arranjo, xlab = "Cópias do arranjo invertido", ylab = "Leituras partidas / cobertura", main = "Leituras partidas")

par(mfrow = c(1, 1))

#' Os três gráficos usam as mesmas cores: azul para quem tem duas cópias do arranjo do genoma de referência, vermelho para quem tem duas do invertido, lilás para quem tem uma de cada. À esquerda, os três grupos bem separados ao longo do primeiro eixo. No meio, o excesso de heterozigotos do grupo intermediário. À direita, as leituras partidas: quase nenhuma em quem só tem o arranjo de referência, mais em quem tem uma cópia do invertido, mais ainda em quem tem duas. As cores dos grupos genéticos do roteiro 1 não aparecem aqui de propósito: dentro do bloco, o que organiza os indivíduos é a versão do bloco que cada um carrega. Com dados reais haveria leituras partidas por muitos outros motivos, e a conta teria de ser feita só nas bordas do bloco. Aqui ela serve para mostrar onde está a evidência.

# Conferência com o gabarito: o número de cópias do arranjo invertido em cada indivíduo, estimado e verdadeiro.
table(estimado = arranjo, verdadeiro = gabarito$arranjo_ind[rownames(genotipes)])

#' ### O arranjo no espaço e contra o clima
#'
#' O bloco passa a ser tratado como uma variante só, com um genótipo por indivíduo (0, 1 ou 2 cópias do arranjo invertido) e uma frequência por localidade.

# Frequência do arranjo invertido em cada localidade.
localidades$invertido <- as.vector(tapply(arranjo, loc_id, mean)[populacoes]) / 2

localidades$referencia <- 1 - localidades$invertido

#+ fig.width=9, fig.height=6.4
mapa_fundo() +
  geom_scatterpie(data = localidades, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.75), cols = c("referencia", "invertido"), colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c(referencia = "#2166ac", invertido = "#b2182b"), labels = c(referencia = "Como no genoma de referência", invertido = "Invertido"), name = "Arranjo") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = "Frequência dos dois arranjos do bloco por localidade")

#' Cada pizza é uma localidade, e as fatias mostram a frequência dos dois arranjos entre os indivíduos coletados ali. O arranjo invertido domina numa parte da distribuição e o de referência na outra, com localidades mistas entre elas.

# A frequência do arranjo invertido contra cada variável climática: a correlação simples e o teste descontando a estrutura neutra (os três eixos da PCA), como na RDA.
teste_clima <- function(frequencia) {
  saida <- data.frame(variavel = colnames(Env), correlacao = NA, p_com_estrutura = NA)
  for (v in 1:ncol(Env)) {
    saida$correlacao[v] <- cor(frequencia, Env[, v])
    modelo <- lm(frequencia ~ PCs + Env[, v])
    saida$p_com_estrutura[v] <- summary(modelo)$coefficients[5, 4]
  }
  saida$correlacao <- round(saida$correlacao, 2)
  saida$p_com_estrutura <- signif(saida$p_com_estrutura, 2)
  saida
}

teste_arranjo <- teste_clima(localidades$invertido)

teste_arranjo

# A variável de maior correlação.
variavel_arranjo <- teste_arranjo$variavel[which.max(abs(teste_arranjo$correlacao))]

#+ fig.width=6, fig.height=4.6
plot(Env[, variavel_arranjo], localidades$invertido, pch = 21, bg = "#b2182b", cex = 1.3, xlab = paste0(variavel_arranjo, " (padronizada)"), ylab = "Frequência do arranjo invertido", main = "O arranjo e o clima")

abline(lm(localidades$invertido ~ Env[, variavel_arranjo]), lty = 2)

#' Cada ponto é uma localidade. A frequência do arranjo invertido acompanha a `r variavel_arranjo`, a variável que a simulação usou, e a associação se mantém quando a estrutura neutra é descontada (coluna `p_com_estrutura`). Um teste, uma variante, um mapa: é uma resposta bem mais simples de ler que centenas de SNPs candidatos.
#'
#' ### A RDA sem o bloco
#'
#' Os SNPs do bloco são centenas de cópias do mesmo sinal, e pesam na RDA como se fossem centenas de sinais. Vale ver o que acontece com o resto do genoma quando eles saem.

# Os SNPs de fora do bloco.
fora_do_bloco <- !(posicoes$scaffold[match(colnames(AllFreq), posicoes$id)] == bloco_scaffold & posicoes$posicao[match(colnames(AllFreq), posicoes$id)] > bloco_inicio & posicoes$posicao[match(colnames(AllFreq), posicoes$id)] <= bloco_fim)

sum(!fora_do_bloco)

resultado_sem_bloco <- rodar_rda(AllFreq[, fora_do_bloco])

resultado_sem_bloco$n_scaffold <- as.numeric(sub("scaffold_", "", resultado_sem_bloco$scaffold))

resultado_sem_bloco$posicao_genoma <- (resultado_sem_bloco$n_scaffold - 1) + resultado_sem_bloco$posicao / 1e6

resultado_sem_bloco$tipo <- gabarito$sitios$tipo[match(resultado_sem_bloco$id, gabarito$sitios$id)]

resultado_sem_bloco$regiao <- gabarito$sitios$regiao[match(resultado_sem_bloco$id, gabarito$sitios$id)]

outliers_sem_bloco <- resultado_sem_bloco$id[resultado_sem_bloco$logp > thres_env]

length(outliers_sem_bloco)

#+ fig.width=10, fig.height=4.5
manhattan(resultado_sem_bloco, outliers_sem_bloco, "RDA sem os SNPs do bloco")

regioes_sem_bloco <- resumo_regioes(resultado_sem_bloco, outliers_sem_bloco)

# As duas rodadas lado a lado: o maior valor de cada região e o número de candidatos, com o bloco e sem ele.
data.frame(regioes_rda[, 1:3], logp_com_bloco = regioes_rda$maior_logp, logp_sem_bloco = regioes_sem_bloco$maior_logp, candidatos_com_bloco = regioes_rda$n_candidatos, candidatos_sem_bloco = regioes_sem_bloco$n_candidatos)

falsos_sem_bloco <- sum(resultado_sem_bloco$tipo[resultado_sem_bloco$id %in% outliers_sem_bloco] == "neutro")

falsos_sem_bloco

# Regiões encontradas em cada rodada.
achadas_com <- regioes_rda$n_candidatos > 0

achadas_sem <- regioes_sem_bloco$n_candidatos > 0

#' Com o bloco, a RDA encontrou `r sum(achadas_com)` das `r nrow(regioes)` regiões pequenas; sem ele, `r sum(achadas_sem)`, e `r ifelse(sum(achadas_com & achadas_sem) == 0, 'nenhuma aparece', paste('só', sum(achadas_com & achadas_sem), 'aparecem'))` nas duas rodadas. Os falsos positivos passam de `r falsos_rda` para `r falsos_sem_bloco`. A tabela mostra o que mudou: as regiões ligadas à variável do bloco (`r gabarito$inversao$variavel`) aparecem com ele e somem sem ele, e regiões de outras variáveis aparecem no lugar. Uma explicação provável é que a `rdadapt` só olha os primeiros eixos da RDA, e centenas de SNPs com o mesmo padrão decidem qual direção do clima vem primeiro. Com o bloco, essa direção é a da variável dele, e os SNPs de outras regiões ligadas à mesma variável sobem junto; sem ele, a ordem dos eixos muda e o teste passa a enxergar outras regiões. Nenhuma das duas rodadas encontra todas. Tratar o bloco como uma variante à parte e testar os SNPs sem ele parece um caminho mais limpo que deixar tudo junto, mas o resultado mostra também o quanto uma varredura por RDA depende do que mais está no genoma.
#'
#' ## Número de cópias
#'
#' A segunda coisa que os SNPs não mostram é quantas vezes um trecho aparece no genoma de cada indivíduo. Quem tem uma cópia a mais de um trecho rende mais leituras ali, e o sinal está na profundidade, não nos genótipos. O pipeline gravou a profundidade em janelas de mil bases ao longo do genoma.

# Uma linha por janela: scaffold, começo, fim e a soma das bases lidas de cada indivíduo.
janelas <- read.table(gzfile(file.path(pasta_dados, "profundidade_janelas.txt.gz")), header = TRUE)

dim(janelas)

janelas[1:4, 1:6]

# Profundidade média por base em cada janela: indivíduos nas linhas, janelas nas colunas, na ordem da matriz de genótipos.
profundidade <- t(as.matrix(janelas[, rownames(genotipes)]) / (janelas$fim - janelas$inicio))

dim(profundidade)

# Para comparar indivíduos com coberturas diferentes, dividimos a profundidade de cada um pela mediana dele. Um trecho normal fica perto de 1; um trecho com uma cópia a mais num dos dois cromossomos, perto de 1,5.
profundidade_relativa <- profundidade / apply(profundidade, 1, median)

round(profundidade_relativa[1:4, 1:6], 2)

# Dois resumos por janela: a média entre os indivíduos e o quanto eles diferem entre si. A diferença é medida pelo desvio padrão dividido pela raiz quadrada da média: o ruído de uma contagem cresce com a raiz do número de leituras, e sem essa divisão uma janela com mais leituras pareceria variar mais só por isso.
media_janela <- colMeans(profundidade_relativa)

variacao_janela <- apply(profundidade_relativa, 2, sd) / sqrt(media_janela)

summary(media_janela)

# Um scaffold como exemplo.
no_scaffold <- which(janelas$scaffold == "scaffold_3")

#+ fig.width=10, fig.height=6.5
par(mfrow = c(2, 1), mar = c(4, 4, 2.5, 1))

plot(janelas$inicio[no_scaffold] / 1000, media_janela[no_scaffold], type = "h", col = "grey40", xlab = "Posição no scaffold 3 (kb)", ylab = "Profundidade relativa (média)", main = "Profundidade média entre os indivíduos")

abline(h = 1, col = "red", lty = 2)

plot(janelas$inicio[no_scaffold] / 1000, variacao_janela[no_scaffold], type = "h", col = "grey40", xlab = "Posição no scaffold 3 (kb)", ylab = "Desvio padrão / raiz da média", main = "Diferença entre os indivíduos")

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

#' Os dois gráficos mostram o mesmo scaffold. No de cima, a profundidade média fica em 1 quase sempre, com picos espalhados onde todos os indivíduos têm muito mais leituras: são os trechos repetidos, os mesmos que criaram os falsos SNPs. No de baixo está o quanto os indivíduos diferem entre si em cada janela. O ruído é alto, porque com cobertura 4 uma janela de mil bases tem poucas dezenas de leituras, mas num ponto, perto de 400 kb, várias janelas seguidas se destacam. E ali a profundidade média mal sai de 1. A diferença entre os dois sinais é o que importa: profundidade alta em todo mundo é defeito do mapeamento; profundidade que varia entre indivíduos é dado.
#'
#' ### Procurar os trechos que variam
#'
#' Uma janela sozinha é ruidosa demais. Um trecho de verdade ocupa várias janelas seguidas, então suavizamos a medida de variação com a mediana de cinco janelas vizinhas e procuramos onde ela passa do normal.

# Mediana móvel de cinco janelas, dentro de cada scaffold.
variacao_suave <- unlist(tapply(variacao_janela, factor(janelas$scaffold, levels = paste0("scaffold_", 1:20)), runmed, k = 5))

# Limite: oito desvios (medidos de forma robusta, pela mediana) acima da mediana do genoma.
limite_variacao <- median(variacao_suave) + 8 * mad(variacao_suave)

round(limite_variacao, 3)

#+ fig.width=10, fig.height=4
plot(1:nrow(janelas) / 1000, variacao_suave, type = "l", col = "grey40", xaxt = "n", xlab = "Scaffold", ylab = "Variação entre indivíduos (suavizada)", main = "Onde os indivíduos diferem em profundidade")

axis(1, at = 1:20 - 0.5, labels = 1:20, cex.axis = 0.8)

abline(h = limite_variacao, col = "red", lty = 2)

# Juntar as janelas seguidas acima do limite em trechos.
acima <- which(variacao_suave > limite_variacao)

novo_trecho <- c(TRUE, diff(acima) > 1 | janelas$scaffold[acima][-1] != janelas$scaffold[acima][-length(acima)])

trechos <- data.frame(scaffold = janelas$scaffold[acima][novo_trecho], inicio = janelas$inicio[acima][novo_trecho], fim = tapply(janelas$fim[acima], cumsum(novo_trecho), max), n_janelas = as.vector(table(cumsum(novo_trecho))))

rownames(trechos) <- NULL

trechos

# Os trechos que a simulação pôs.
gabarito$cnv

#' Os trechos encontrados são os quatro que a simulação pôs. Em dois deles ficou faltando uma janela numa das bordas, e as posições diferem em uma base das do gabarito porque as janelas contam a partir do zero. Cada trecho vira uma variante: o número de cópias em cada indivíduo.

# Número de cópias estimado: duas vezes a profundidade relativa média nas janelas do trecho.
copias <- matrix(NA, nrow = nrow(genotipes), ncol = nrow(trechos), dimnames = list(rownames(genotipes), paste0(trechos$scaffold, "_", trechos$inicio)))

for (j in 1:nrow(trechos)) {
  do_trecho <- which(janelas$scaffold == trechos$scaffold[j] & janelas$inicio >= trechos$inicio[j] & janelas$fim <= trechos$fim[j])
  copias[, j] <- 2 * rowMeans(profundidade_relativa[, do_trecho, drop = FALSE])
}

round(head(copias), 2)

#+ fig.width=10, fig.height=6.5
par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))

for (j in 1:min(4, ncol(copias))) {
  hist(copias[, j], breaks = seq(0, max(copias) + 0.25, 0.25), col = "grey60", border = "white", xlab = "Número de cópias estimado", ylab = "Indivíduos", main = colnames(copias)[j])
  abline(v = 2:4, col = "red", lty = 3)
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

#' Cada histograma é um trecho. Os indivíduos se juntam em torno de 2, 3 e 4 cópias (linhas pontilhadas): nenhuma, uma ou duas duplicações. Os grupos não são nítidos, porque a estimativa de cada indivíduo vem de poucas leituras, mas estão lá.

# Conferência com o gabarito. Cada trecho encontrado é comparado com o trecho simulado do mesmo scaffold: correlação entre o número de cópias estimado e o verdadeiro, e proporção de acerto arredondando a estimativa.
conferencia <- data.frame(trecho = colnames(copias), correlacao = NA, acerto = NA)

for (j in 1:ncol(copias)) {
  simulado <- which(gabarito$cnv$scaffold == trechos$scaffold[j])
  if (length(simulado) == 1) {
    verdadeiro <- gabarito$copias_ind[rownames(genotipes), simulado]
    conferencia$correlacao[j] <- round(cor(copias[, j], verdadeiro), 2)
    conferencia$acerto[j] <- round(mean(pmin(pmax(round(copias[, j]), 2), 4) == verdadeiro), 2)
  }
}

conferencia

#' ### O número de cópias no espaço e contra o clima

# Número médio de cópias por localidade, em cada trecho.
copias_pop <- apply(copias, 2, function(x) tapply(x, loc_id, mean)[populacoes])

round(head(copias_pop), 2)

# O mesmo teste usado para o arranjo, para cada trecho: correlação com cada variável climática e teste descontando a estrutura neutra.
testes_copias <- NULL

for (j in 1:ncol(copias_pop)) {
  testes_copias <- rbind(testes_copias, data.frame(trecho = colnames(copias_pop)[j], teste_clima(copias_pop[, j])))
}

testes_copias

# O trecho e a variável de menor valor de p.
melhor_teste <- testes_copias[which.min(testes_copias$p_com_estrutura), ]

melhor_teste

localidades$copias <- copias_pop[, melhor_teste$trecho]

#+ fig.width=9, fig.height=6.4
mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = copias), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Cópias\n(média)") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = paste0("Número médio de cópias do trecho ", melhor_teste$trecho, " por localidade"))

#+ fig.width=6, fig.height=4.6
plot(Env[, melhor_teste$variavel], localidades$copias, pch = 21, bg = "#b2182b", cex = 1.3, xlab = paste0(melhor_teste$variavel, " (padronizada)"), ylab = "Número médio de cópias", main = "Número de cópias e clima")

abline(lm(localidades$copias ~ Env[, melhor_teste$variavel]), lty = 2)

#' No mapa, cada círculo é uma localidade e a cor é o número médio de cópias do trecho entre os indivíduos dali. No gráfico, o mesmo número contra a variável climática de associação mais forte. Na tabela dos testes, os dois trechos em que a simulação ligou a duplicação ao clima (`r paste(sub("scaffold_", "scaffold ", gabarito$cnv$scaffold[gabarito$cnv$tipo == "clima"]), collapse = " e ")`) têm os menores valores de p, cada um com a variável que a simulação usou (`r paste(gabarito$cnv$variavel[gabarito$cnv$tipo == "clima"], collapse = " e ")`). Nos outros dois, em que a duplicação segue os grupos genéticos, nenhuma variável se destaca depois de descontada a estrutura. É a mesma lógica dos SNPs: uma variante que acompanha o clima além do que a estrutura neutra explica é candidata; uma que só acompanha a estrutura, não.
#'
#' # O que esta página não cobre
#'
#' - **Dados reais.** Nada aqui foi testado com leituras de verdade. O próximo passo é refazer esta página com um conjunto público de ressequenciamento.
#' - **Estrutura genética a partir das verossimilhanças.** Aqui a PCA usou genótipos chamados, o que funcionou porque a estrutura é forte. O PCAngsd e o NGSadmix fazem a PCA e as proporções de ancestralidade direto das verossimilhanças.
#' - **Desequilíbrio de ligação com cobertura baixa.** O r² calculado com genótipos chamados fica um pouco abaixo do verdadeiro. O ngsLD estima a ligação a partir das verossimilhanças.
#' - **A detecção de variantes estruturais como ela é feita de verdade.** A PCA em janelas e a profundidade em janelas são versões simples. Inversões pequenas, inserções, deleções e trocas entre cromossomos pedem leituras longas ou cobertura alta, e programas próprios. O número de cópias estimado com cobertura 4 é ruidoso, e em dados reais a profundidade também varia com a composição de bases e com a qualidade do mapeamento.
#' - **O que a simulação deixa de fora.** Cromossomos sexuais, erros de mapeamento que dependem da distância genética para o genoma de referência, diferenças entre corridas de sequenciamento e leituras duplicadas de verdade existem em dados reais e não estão aqui. A simulação tem uma inversão só e poucos trechos duplicados, todos com efeito forte.
#' - **Outra cobertura.** No começo do script de simulação há uma linha com a cobertura média. Trocar o 4 por 15 e rodar de novo a simulação e o pipeline mostra o quanto os genótipos chamados e o número de cópias melhoram.
#'
#' # O que foi gravado

# A matriz de genótipos no formato do roteiro 1 (SNPs desbastados).
saveRDS(genotipes_t, file.path(out_dir, "genotipes_t_simulado.rds"))

cat("Salvo em: ", file.path(out_dir, "genotipes_t_simulado.rds"), "\n", sep = "")

# A tabela de frequências por população no formato do roteiro 2 (todos os SNPs filtrados) e o endereço de cada SNP.
saveRDS(list(AllFreq = AllFreq, posicoes = posicoes[match(colnames(AllFreq), posicoes$id), ]), file.path(out_dir, "AllFreq_simulado.rds"))

cat("Salvo em: ", file.path(out_dir, "AllFreq_simulado.rds"), "\n", sep = "")

# As variantes estruturais por indivíduo: o número de cópias do arranjo invertido e o número de cópias de cada trecho.
write.csv(data.frame(individuo = rownames(genotipes), loc_id = loc_id, arranjo_invertido = arranjo, round(copias, 2)), file.path(out_dir, "variantes_estruturais_simuladas.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "variantes_estruturais_simuladas.csv"), "\n", sep = "")

#' [Voltar ao roteiro 1](01_estrutura_genetica.html)
#'
#' # Referências
#'
#' Capblancq, T. & Forester, B. R. (2021). Redundancy analysis: a Swiss Army Knife for landscape genomics. *Methods in Ecology and Evolution*, 12(12), 2298-2309. <https://doi.org/10.1111/2041-210X.13722>
#'
#' Cayuela, H., Dorant, Y., Mérot, C., Laporte, M., Normandeau, E., Gagnon-Harvey, S., Clément, M., Sirois, P. & Bernatchez, L. (2021). Thermal adaptation rather than demographic history drives genetic structure inferred by copy number variants in a marine fish. *Molecular Ecology*, 30(7), 1624-1641. <https://doi.org/10.1111/mec.15835>
#'
#' Dorant, Y., Cayuela, H., Wellband, K., Laporte, M., Rougemont, Q., Mérot, C., Normandeau, E., Rochette, R. & Bernatchez, L. (2020). Copy number variants outperform SNPs to reveal genotype-temperature association in a marine species. *Molecular Ecology*, 29(24), 4765-4782. <https://doi.org/10.1111/mec.15565>
#'
#' Fox, E. A., Wright, A. E., Fumagalli, M. & Vieira, F. G. (2019). ngsLD: evaluating linkage disequilibrium using genotype likelihoods. *Bioinformatics*, 35(19), 3855-3856. <https://doi.org/10.1093/bioinformatics/btz200>
#'
#' Knaus, B. J. & Grünwald, N. J. (2017). vcfR: a package to manipulate and visualize variant call format data in R. *Molecular Ecology Resources*, 17(1), 44-53. <https://doi.org/10.1111/1755-0998.12549>
#'
#' Korneliussen, T. S., Albrechtsen, A. & Nielsen, R. (2014). ANGSD: Analysis of Next Generation Sequencing Data. *BMC Bioinformatics*, 15, 356. <https://doi.org/10.1186/s12859-014-0356-4>
#'
#' Li, H. & Ralph, P. (2019). Local PCA shows how the effect of population structure differs along the genome. *Genetics*, 211(1), 289-304. <https://doi.org/10.1534/genetics.118.301747>
#'
#' Lou, R. N., Jacobs, A., Wilder, A. P. & Therkildsen, N. O. (2021). A beginner's guide to low-coverage whole genome sequencing for population genomics. *Molecular Ecology*, 30(23), 5966-5993. <https://doi.org/10.1111/mec.16077>
#'
#' Meisner, J. & Albrechtsen, A. (2018). Inferring population structure and admixture proportions in low-depth NGS data. *Genetics*, 210(2), 719-731. <https://doi.org/10.1534/genetics.118.301336>
#'
#' Mérot, C., Berdan, E. L., Cayuela, H., Djambazian, H., Ferchaud, A.-L., Laporte, M., Normandeau, E., Ragoussis, J., Wellenreuther, M. & Bernatchez, L. (2021). Locally adaptive inversions modulate genetic variation at different geographic scales in a seaweed fly. *Molecular Biology and Evolution*, 38(9), 3953-3971. <https://doi.org/10.1093/molbev/msab143>
#'
#' Mérot, C., Oomen, R. A., Tigano, A. & Wellenreuther, M. (2020). A roadmap for understanding the evolutionary significance of structural genomic variation. *Trends in Ecology & Evolution*, 35(7), 561-572. <https://doi.org/10.1016/j.tree.2020.03.002>
#'
#' Skotte, L., Korneliussen, T. S. & Albrechtsen, A. (2013). Estimating individual admixture proportions from next generation sequencing data. *Genetics*, 195(3), 693-702. <https://doi.org/10.1534/genetics.113.154138>
#'
#' Todesco, M., Owens, G. L., Bercovich, N., Légaré, J.-S., Soudi, S., Burge, D. O., Huang, K., Ostevik, K. L., Drummond, E. B. M., Imerovski, I., Lande, K., Pascual-Robles, M. A., Nanavati, M., Jahani, M., Cheung, W., Staton, S. E., Muños, S., Nielsen, R., Donovan, L. A., Burke, J. M., Yeaman, S. & Rieseberg, L. H. (2020). Massive haplotypes underlie ecotypic differentiation in sunflowers. *Nature*, 584, 602-607. <https://doi.org/10.1038/s41586-020-2467-6>
