#' ---
#' title: "1. Estrutura genética a partir de SNPs"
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
#' **Roteiro em revisão.** O código roda do início ao fim, mas o texto e as escolhas ainda estão sendo conferidos.
#' :::
#'
#' # Introdução
#'
#' Este tutorial começa onde o [guia de dados genômicos do INCT-GB](https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB) termina: você já tem uma tabela de SNPs (que podem ter vindo do sequenciamento de genomas completos ou de métodos de representação reduzida, como o RAD-seq) e quer saber o que ela diz sobre a relação da espécie com a paisagem e o clima. A pergunta final é se as populações têm variação genética que permita persistir frente a diferentes cenários de mudanças climáticas.
#'
#' O exemplo é *Kentropyx calcarata*, um lagarto da família Teiidae que vive em florestas das terras baixas da Amazônia e do norte da Mata Atlântica. Os dados e o pipeline analítico são os de Azevedo et al. (2024, *Diversity and Distributions*, [doi:10.1111/ddi.13860](https://doi.org/10.1111/ddi.13860)), que eu adapto neste tutorial.
#'
#' ![](figuras/introducao_amostragem.png)
#'
#' No mapa, os pontos cinza são os registros conhecidos da espécie ([Sheu et al. 2020](https://doi.org/10.1002/ece3.6091); Ribeiro-Júnior & Amaral 2016, *Zootaxa* 4205: 401-430) e os pontos laranja são os 66 indivíduos com dados genômicos. O esquema à direita resume o caminho desses indivíduos até a tabela que usamos aqui. O DNA foi sequenciado por RAD-seq, uma técnica de representação reduzida do genoma, que sequencia apenas os trechos vizinhos aos pontos de corte de uma enzima de restrição (no nosso caso, a SbfI). Como esses pontos de corte são os mesmos em todos os indivíduos, os mesmos trechos são sequenciados em todos eles. As leituras foram montadas no iPyrad ([Eaton & Overcast 2020](https://doi.org/10.1093/bioinformatics/btz966)), que agrupa as leituras parecidas em loci e procura neles as posições que variam entre indivíduos: os SNPs.
#'
#' ::: {.alternativa}
#' **Alternativa.** Este tutorial segue o caminho de quem tem SNPs de representação reduzida do genoma (RAD-seq, ddRAD, GBS). Para quem tem um genoma de referência e indivíduos ressequenciados, o caminho até a tabela de genótipos é outro: [genomas de referência e ressequenciamento](alt_genomas_completos.html).
#' :::
#'
#' A partir da tabela de SNPs, o tutorial segue esta sequência:
#'
#' ![](figuras/fluxo_geral.svg)
#'
#' Cada caixa é um roteiro, e este é o primeiro (em destaque). Aqui descrevemos a estrutura genética da espécie: quantos grupos genéticos existem, onde estão e quanto se misturam. Isso vem antes de tudo porque populações separadas por rios ou por distância acumulam diferenças genéticas que não têm relação com o clima. **Se essa estrutura "neutra" não for descrita e descontada, ela aparece depois como falsa associação entre genótipo e ambiente** ([Excoffier et al. 2009](https://doi.org/10.1038/hdy.2009.74); [Coop et al. 2010](https://doi.org/10.1534/genetics.110.114819); [Meirmans 2012](https://doi.org/10.1111/j.1365-294X.2012.05578.x)).
#'
#' # Os arquivos
#'
#' Todos os roteiros usam a mesma pasta de projeto, com esta organização:
#'
#' ```
#' GenomicaDaPaisagem/
#' ├── dados/
#' │   ├── kentropyx/     tabela de SNPs e coordenadas dos indivíduos
#' │   └── mapa_base/     camadas de fundo dos mapas (países, vegetação, rios)
#' ├── roteiros/          este roteiro e os seguintes
#' └── outputs/           tudo o que os roteiros gravam, uma subpasta por roteiro
#' ```
#'
#' A tabela de SNPs e as coordenadas estão no repositório Dryad ([doi:10.5061/dryad.wm37pvmtx](https://doi.org/10.5061/dryad.wm37pvmtx)). Baixe o conjunto de dados, descompacte e coloque os arquivos em `dados/kentropyx/`. São quatro arquivos:
#'
#' | Arquivo | O que é |
#' |---|---|
#' | `ken_calcarata090_1SNP-locus.012` | matriz de genótipos: uma linha por indivíduo, uma coluna por SNP |
#' | `ken_calcarata090_1SNP-locus.012.indv` | nome de cada indivíduo, na ordem das linhas da matriz |
#' | `ken_calcarata090_1SNP-locus.012.pos` | nome de cada locus e posição do SNP, na ordem das colunas |
#' | `coordinates.csv` | coordenadas de cada indivíduo |
#'
#' ## De onde vem a matriz 012
#'
#' O iPyrad entrega os SNPs num arquivo VCF (*variant call format*), o formato padrão para guardar variantes genéticas: uma linha por posição variável, com o genótipo de cada indivíduo naquela posição. Antes de entrar no R, esse VCF passou por três operações no programa VCFtools ([Danecek et al. 2011](https://doi.org/10.1093/bioinformatics/btr330)), que roda no terminal, fora do R.
#'
#' Não vamos rodar esta parte, porque partimos da matriz já pronta. Mas é o que você faria com os seus dados. No exemplo, `ken_calcarata.vcf` é o arquivo VCF que saiu do iPyrad; troque pelo nome do seu.
#'
#' ```bash
#' # 1. Manter só SNPs bialélicos em que o alelo menos comum tem frequência (MAF) de pelo menos 0,05
#' vcftools --vcf ken_calcarata.vcf --recode --out ken_calcarata_filtered --min-alleles 2 --max-alleles 2 --maf 0.05
#'
#' # 2. Ficar com um único SNP por locus de RAD, para reduzir o desequilíbrio de ligação
#' grep "#" ken_calcarata_filtered.recode.vcf > ken_calcarata_1SNP-locus.vcf
#' grep -v "#" ken_calcarata_filtered.recode.vcf | sort -u -k1,1 >> ken_calcarata_1SNP-locus.vcf
#'
#' # 3. Exportar no formato 012: cada genótipo vira o número de cópias do alelo alternativo (0, 1 ou 2)
#' vcftools --vcf ken_calcarata_1SNP-locus.vcf --out ken_calcarata_1SNP-locus --012
#'
#' # 4. Trocar o código de dado faltante de -1 para 9, que é o que o pacote LEA espera
#' sed -e 's/-1/9/g' ken_calcarata_1SNP-locus.012 > tmp.012
#' mv tmp.012 ken_calcarata_1SNP-locus.012
#' ```
#'
#' O filtro de MAF tira alelos raros, que em amostras pequenas se confundem com erro de sequenciamento. Ficar com um SNP por locus evita contar várias vezes a mesma informação, já que SNPs do mesmo fragmento são herdados juntos (com um genoma de referência também é possível medir o desequilíbrio de ligação diretamente e ficar com um SNP por janela ou por bloco de ligação). Ao exportar, o VCFtools separa a matriz dos nomes: os genótipos vão para o arquivo `.012`, os nomes dos indivíduos para o `.012.indv` e os nomes dos loci para o `.012.pos`. Por isso lemos os três e juntamos de novo dentro do R.
#'
#' # Antes de começar
#'
#' Daqui em diante tudo acontece no R. O roteiro usa cinco pacotes. O LEA faz a análise de estrutura genética e lê e grava os formatos de arquivo. O sf lê e desenha dados espaciais, como contornos de países e rios. O ggplot2 faz as figuras mais trabalhadas, o scatterpie desenha os gráficos de pizza sobre o mapa e o ggspatial acrescenta a barra de escala.

# Instalação (rodar só uma vez). O LEA vem do Bioconductor: install.packages("BiocManager"); BiocManager::install("LEA")
# Os demais: install.packages(c("sf", "ggplot2", "scatterpie", "ggspatial"))
library(LEA)          # sNMF e os formatos .geno e .lfmm
library(sf)           # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)      # figuras
library(scatterpie)   # gráficos de pizza sobre mapas
library(ggspatial)    # barra de escala

#' O R precisa saber onde está a pasta do projeto no seu computador. Esse é o único caminho que você precisa trocar: todos os outros são escritos a partir dele.

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

# A partir daqui o R trabalha dentro da pasta do projeto, e todos os caminhos são escritos a partir dela.
setwd(base_dir)

#+ eval=TRUE

# Conferir se o R está na pasta certa: precisam aparecer "kentropyx" e "mapa_base".
list.files("dados")

#' Cada roteiro grava os seus resultados (tabelas, figuras, arquivos intermediários) em uma subpasta própria dentro de `outputs`, com o mesmo nome do roteiro. Assim os dados originais nunca são alterados e fica fácil achar o que cada roteiro produziu.

# Pasta de resultados deste roteiro.
out_dir <- file.path("outputs", "01_estrutura_genetica")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

#' # Ler a tabela de SNPs
#'
#' Abaixo vamos começar lendo a tabela de SNPs e vendo a quantidade de indivíduos e de SNPs.

# file.path() monta o caminho de um arquivo juntando os nomes das pastas com a barra certa para cada sistema (Mac, Windows ou Linux).
arquivo_012 <- file.path("dados", "kentropyx", "ken_calcarata090_1SNP-locus.012")

arquivo_012

# Ler a matriz. A primeira coluna do arquivo é só um contador de linhas; row.names = 1 tira essa coluna da matriz.
genotipes <- as.matrix(read.table(arquivo_012, row.names = 1))

# Linhas = indivíduos, colunas = SNPs.
dim(genotipes)

#' São `r nrow(genotipes)` indivíduos e `r format(ncol(genotipes), big.mark = ".", decimal.mark = ",")` SNPs. Como ficou um SNP por locus, cada coluna vem de um fragmento diferente do genoma.

# Um canto da matriz: os seis primeiros indivíduos e os oito primeiros SNPs.
genotipes[1:6, 1:8]

# Quantas células há de cada valor na matriz inteira.
table(genotipes)

#' Cada célula é o genótipo de um indivíduo num SNP, escrito como o número de cópias do alelo alternativo. Como organismo diploide, cada indivíduo tem duas cópias do genoma, então só há três possibilidades: 0 (nenhuma cópia: as duas são do alelo de referência), 1 (heterozigoto, uma cópia de cada alelo) e 2 (as duas cópias com o alelo alternativo). O 9 não é genótipo: é o código de dado faltante, usado quando aquele locus não foi recuperado naquele indivíduo. Nesta matriz o 0 é, de longe, o valor mais comum.

# Trocar o 9 por NA, que é como o R entende dado faltante. Assim as contas ignoram essas células em vez de tratá-las como o número 9.
genotipes[genotipes == 9] <- NA

# Nomes dos indivíduos, que o VCFtools gravou num arquivo separado, na mesma ordem das linhas da matriz.
individuals <- read.table(paste0(arquivo_012, ".indv"))

head(individuals)

# Tem que ser igual ao número de linhas da matriz.
nrow(individuals)

# Colocar os nomes dos indivíduos nas linhas da matriz.
rownames(genotipes) <- individuals$V1

# Nomes dos loci, também num arquivo separado, na mesma ordem das colunas da matriz.
loci <- read.table(paste0(arquivo_012, ".pos"))

names(loci) <- c("locus.name", "SNP.position")

head(loci)

#' Cada linha desta tabela descreve uma coluna da matriz: o nome do locus de RAD e a posição do SNP dentro dele, em pares de base.

# Cada locus aparece uma vez só (um SNP por locus)? O número abaixo tem que ser igual ao número de colunas da matriz.
length(unique(loci$locus.name))

# Colocar os nomes dos loci nas colunas da matriz.
colnames(genotipes) <- loci$locus.name

# A matriz agora tem nomes nas linhas e nas colunas, e NA onde havia 9.
genotipes[1:6, 1:5]

#' # Dados faltantes
#'
#' Em dados de RAD-seq nem todo locus é recuperado em todo indivíduo. Vale olhar o problema dos dois lados: indivíduos com muitos loci faltando (amostra ruim) e SNPs que faltam em muitos indivíduos (locus pouco informativo).

# Proporção de SNPs faltantes em cada indivíduo: is.na() marca as células vazias e rowMeans() tira a média por linha.
faltantes_ind <- rowMeans(is.na(genotipes))

summary(faltantes_ind)

#' O resumo mostra a distribuição desse valor entre os `r nrow(genotipes)` indivíduos. No indivíduo mediano faltam cerca de `r round(100 * median(faltantes_ind))`% dos SNPs, e em três quartos deles faltam menos de `r ceiling(100 * quantile(faltantes_ind, 0.75))`%. O máximo, porém, é de `r round(100 * max(faltantes_ind))`%: há pelo menos um indivíduo muito pior que os outros.

# Os cinco indivíduos com mais dados faltantes.
round(sort(faltantes_ind, decreasing = TRUE)[1:5], 2)

#+ fig.width=9, fig.height=3.8
barplot(sort(faltantes_ind), las = 2, cex.names = 0.5, col = "grey60", border = NA, ylab = "Proporção de SNPs faltantes", main = "Dados faltantes por indivíduo")

#' Cada barra é um indivíduo, do que tem menos para o que tem mais dados faltantes. Um deles (Ken_126) se destaca dos demais. No estudo original a estrutura genética foi estimada com e sem ele e o resultado não mudou, então ele foi mantido.

# Agora o outro lado: a proporção de indivíduos em que cada SNP falta (colMeans() tira a média por coluna).
faltantes_snp <- colMeans(is.na(genotipes))

summary(faltantes_snp)

#+ fig.width=10, fig.height=4
# Dois painéis lado a lado: à esquerda a contagem de SNPs como ela é, à direita a mesma contagem em escala logarítmica.
par(mfrow = c(1, 2))

histograma <- hist(faltantes_snp, breaks = 40, col = "grey60", border = "white", xlab = "Proporção de indivíduos sem o SNP", ylab = "Número de SNPs", main = "Dados faltantes por SNP")

abline(v = 0.2, col = "red", lty = 2)

# hist() devolve os limites e a contagem de cada faixa. Com eles redesenhamos as mesmas barras em escala logarítmica, em que as faixas com poucos SNPs também aparecem. Faixas sem nenhum SNP ficam sem barra.
com_snps <- histograma$counts > 0

plot(range(histograma$breaks), c(1, max(histograma$counts)), type = "n", log = "y", frame.plot = FALSE, xlab = "Proporção de indivíduos sem o SNP", ylab = "Número de SNPs (escala logarítmica)", main = "A mesma contagem em escala logarítmica")

rect(histograma$breaks[-length(histograma$breaks)][com_snps], 0.5, histograma$breaks[-1][com_snps], histograma$counts[com_snps], col = "grey60", border = "white")

abline(v = 0.2, col = "red", lty = 2)

par(mfrow = c(1, 1))

#' O eixo horizontal é a proporção de indivíduos em que o SNP falta, e a altura de cada barra é o número de SNPs naquela faixa. Quase todos os SNPs estão à esquerda, ou seja, faltam em poucos indivíduos. A linha vermelha marca 20% e os poucos SNPs à direita dela faltam em mais de um quinto dos indivíduos e serão retirados. No painel da direita a mesma contagem está em escala logarítmica, o que deixa visíveis as barras à direita da linha vermelha, pequenas demais para aparecer no painel da esquerda.

# Posição dos SNPs presentes em pelo menos 80% dos indivíduos (até 20% de dados faltantes).
SNP_to_keep <- which(faltantes_snp <= 0.2)

# Ficar só com essas colunas da matriz.
genotipes_t <- genotipes[, SNP_to_keep]

# Antes e depois do filtro.
dim(genotipes)

dim(genotipes_t)

#' O filtro tirou `r ncol(genotipes) - ncol(genotipes_t)` SNPs. A matriz `genotipes_t`, com `r format(ncol(genotipes_t), big.mark = ".", decimal.mark = ",")` SNPs, é a que usamos daqui em diante.
#'
#' # Coordenadas dos indivíduos
#'
#' A tabela de coordenadas traz uma linha por indivíduo. As colunas `long_wgs` e `lat_wgs` estão em graus. As colunas `long` e `lat` estão em metros, na projeção de área igual de Behrmann, usada nos rasters do estudo. A coluna `loc_id` identifica a localidade, sendo a célula do raster climático em que o indivíduo caiu, de modo que indivíduos coletados perto uns dos outros recebem o mesmo `loc_id`.
#'
#' A coluna `Sample_ID_full` é a que liga as duas tabelas. Os nomes que aparecem nas linhas da matriz de genótipos (Ken_120, Ken_121...) são os nomes que as amostras receberam na montagem do iPyrad, e a tabela de coordenadas precisa ter uma coluna com exatamente os mesmos nomes. Com os seus dados, é essa correspondência que você precisa garantir para saber de onde veio cada genótipo.

kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

str(kentropyx_RAD_coor)

# As colunas que vamos usar.
head(kentropyx_RAD_coor[, c("Sample_ID_full", "long_wgs", "lat_wgs", "loc_id")])

#' A ordem das linhas desta tabela não é a mesma da matriz de genótipos. Esse é o erro mais fácil de cometer e o mais difícil de perceber depois, porque nada dá mensagem de erro e o mapa simplesmente sai com os genótipos nos lugares errados. Por isso reordenamos e conferimos.

# Os cinco primeiros nomes em cada objeto: ordens diferentes.
head(rownames(genotipes_t), 5)

head(kentropyx_RAD_coor$Sample_ID_full, 5)

# match() procura cada nome da matriz na tabela de coordenadas e devolve a linha em que ele está. Usando essas posições, a tabela fica na ordem da matriz.
kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Conferir: os nomes têm que ser iguais, linha por linha. Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

# Número de localidades (células do raster com pelo menos um indivíduo).
length(unique(kentropyx_RAD_coor$loc_id))

#' Agora a linha 1 da tabela de coordenadas é o mesmo indivíduo da linha 1 da matriz, e assim por diante. Os `r nrow(kentropyx_RAD_coor)` indivíduos vêm de `r length(unique(kentropyx_RAD_coor$loc_id))` localidades.

# Mapa simples para conferir se os pontos caem onde deveriam.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

#+ fig.width=7, fig.height=5.5
plot(st_geometry(paises), border = "grey40", xlim = c(-68, -34), ylim = c(-18, 8), axes = TRUE, main = expression(paste("Indivíduos de ", italic("Kentropyx calcarata"), " com dados genômicos")))

points(kentropyx_RAD_coor$long_wgs, kentropyx_RAD_coor$lat_wgs, pch = 21, bg = "darkorange", cex = 1.2)

#' # Estrutura genética com o sNMF
#'
#' O sNMF ([Frichot et al. 2014](https://doi.org/10.1534/genetics.113.160572)), do pacote LEA ([Frichot & François 2015](https://doi.org/10.1111/2041-210X.12382)), parte da premissa de que o genoma de cada indivíduo é uma mistura de *K* populações ancestrais e estima, para cada indivíduo, a proporção que vem de cada uma, ou seja, os coeficientes de ancestralidade. A ideia é a mesma do STRUCTURE e do ADMIXTURE, mas o cálculo é muito mais rápido e não exige equilíbrio de Hardy-Weinberg.
#'
#' Não sabemos de antemão quantas populações ancestrais existem, então rodamos para vários valores de *K*. Para comparar, o sNMF esconde uma parte dos genótipos, ajusta o modelo sem eles e mede o quanto erra ao prevê-los (entropia cruzada). Quanto menor o valor de entropia cruzada, melhor. Como cada rodada parte de um ponto inicial sorteado, repetimos várias vezes para cada *K*.
#'
#' ::: {.alternativa}
#' **Alternativa.** O sNMF não usa a posição geográfica dos indivíduos. O TESS3 e o conStruct incluem o espaço no modelo: [estrutura genética com modelos espaciais](alt_estrutura_espacial.html).
#' :::
#'
#' O LEA não trabalha com objetos do R. Os dados são lidos de um arquivo e os resultados são gravados em outros arquivos. O formato usado pelo pacote, chamado `.lfmm`, é a mesma matriz de genótipos em texto simples, com os indivíduos nas linhas, os SNPs nas colunas e 9 no lugar dos dados faltantes. O nome vem de um método do mesmo pacote que usa esse formato e que aparece no próximo roteiro.

# Cópia da matriz com 9 no lugar de NA, que é o código de dado faltante do LEA.
genotipes_lea <- genotipes_t

genotipes_lea[is.na(genotipes_lea)] <- 9

# Gravar a matriz no formato .lfmm, na pasta de outputs.
arquivo_lfmm <- file.path(out_dir, "Ken_calcarata_genotypes.lfmm")

write.lfmm(genotipes_lea, arquivo_lfmm)

cat("Salvo em: ", arquivo_lfmm, "\n", sep = "")

# Número de repetições para cada K. Com 20 já dá para acompanhar o roteiro; o artigo usou 100.
n_rep <- 20

# Número de núcleos do processador que o sNMF pode usar.
n_cpu <- 4

# O sNMF grava um "projeto" ao lado do arquivo .lfmm. Se o projeto já existe, só o carregamos, sem rodar tudo de novo.
# Para rodar do zero (por exemplo, depois de mudar n_rep), apague o arquivo .snmfProject da pasta de outputs.
arquivo_projeto <- file.path(out_dir, "Ken_calcarata_genotypes.snmfProject")

#+ results='hide'
if (file.exists(arquivo_projeto)) {
  project.snmf <- load.snmfProject(arquivo_projeto)
} else {
  project.snmf <- snmf(arquivo_lfmm, K = 1:10, entropy = TRUE, repetitions = n_rep, project = "new", CPU = n_cpu, seed = 2024)
}

#' Na chamada do `snmf()`, o argumento `K = 1:10` pede todos os valores de *K* de 1 a 10, `entropy = TRUE` pede o cálculo da entropia cruzada e `repetitions` é o número de rodadas para cada *K*. Os demais parâmetros ficaram no valor padrão, inclusive o alfa (`alpha = 10`), que controla o quanto o modelo é regularizado.
#'
#' ::: {.alternativa}
#' **Alternativa.** O alfa pode mudar o resultado, principalmente com poucos indivíduos ou poucos SNPs, e vale testar mais de um valor (por exemplo 1, 10, 100 e 1000) e comparar as curvas de entropia cruzada: [o parâmetro alfa do sNMF](alt_snmf_alfa.html).
#' :::
#'
#' ## Quantos grupos?
#'
#' Para escolher o número de grupos, começamos olhando a entropia cruzada de cada valor de *K*.

#+ fig.width=6, fig.height=4.2
# O gráfico que o próprio LEA faz: a entropia cruzada de cada K.
plot(project.snmf, cex = 1.2, col = "blue", pch = 19)

#' O gráfico do LEA mostra um ponto por *K*. Para ver também o quanto as repetições variam, juntamos a entropia cruzada de todas as rodadas numa tabela.

# Começar com uma tabela vazia e ir acrescentando as repetições de cada K.
entropia <- data.frame()

for (k in 1:10) {
  entropia <- rbind(entropia, data.frame(K = k, entropia = as.vector(cross.entropy(project.snmf, K = k))))
}

# Uma linha por rodada do sNMF.
head(entropia)

# Média das repetições de cada K.
entropia_media <- aggregate(entropia ~ K, data = entropia, FUN = mean)

round(entropia_media, 4)

#+ fig.width=6.5, fig.height=4.2
ggplot(entropia, aes(x = K, y = entropia)) +
  geom_jitter(width = 0.12, height = 0, colour = "steelblue3", alpha = 0.45, size = 1.6) +
  geom_line(data = entropia_media, colour = "navy") +
  geom_point(data = entropia_media, colour = "navy", size = 2.6) +
  geom_vline(xintercept = 6, linetype = 2, colour = "red") +
  scale_x_continuous(breaks = 1:10) +
  labs(x = "Número de grupos (K)", y = "Entropia cruzada", title = "Entropia cruzada do sNMF", caption = "Pontos claros: cada repetição. Linha escura: média. Tracejado: K escolhido.") +
  theme_classic()

#' A curva cai depressa até *K* = 4 e fica quase plana entre 5 e 7. A média mais baixa é a de *K* = 6, mas repare nos pontos claros: as repetições de 5, 6 e 7 se sobrepõem, e a diferença entre as médias está na terceira casa decimal. No artigo ficamos com *K* = 6, o valor de menor entropia e o que separa grupos com sentido geográfico (os interflúvios da Amazônia e a Mata Atlântica).

bestK <- 6

# Entropia cruzada de cada repetição de K = 6.
ce <- cross.entropy(project.snmf, K = bestK)

# Ficar com a repetição de menor entropia cruzada.
bestrun <- which.min(ce)

bestrun

#' ## Coeficientes de ancestralidade
#'
#' Com o *K* escolhido, extraímos os coeficientes de ancestralidade de cada indivíduo.

# Matriz Q da melhor repetição de K = 6.
qmatrix <- as.data.frame(Q(project.snmf, K = bestK, run = bestrun))

colnames(qmatrix) <- paste0("cluster", 1:bestK)

rownames(qmatrix) <- rownames(genotipes_t)

head(round(qmatrix, 3))

#' Esta é a matriz Q, o resultado principal do sNMF. Cada linha é um indivíduo e cada coluna é um dos seis grupos. O valor é a proporção do genoma do indivíduo que o modelo atribui àquele grupo, por isso cada linha soma 1. Um indivíduo com 1 numa coluna e 0 nas outras pertence inteiro a um grupo. Já um indivíduo com valores divididos entre colunas tem ancestralidade misturada.
#'
#' O sNMF numera os grupos em ordem arbitrária: o "cluster1" de uma rodada pode ser o "cluster4" de outra. Para as cores terem sempre o mesmo significado, definimos a cor e o nome de cada grupo pela sua posição no mapa, seguindo a Figura 2 do artigo.

# Posição média de cada grupo: média das coordenadas dos indivíduos, com peso igual à ancestralidade.
centro <- data.frame(cluster = colnames(qmatrix), long = NA, lat = NA)

for (i in 1:bestK) {
  centro$long[i] <- weighted.mean(kentropyx_RAD_coor$long_wgs, qmatrix[, i])
  centro$lat[i] <- weighted.mean(kentropyx_RAD_coor$lat_wgs, qmatrix[, i])
}

centro

# O grupo mais ao norte (maior latitude) fica cinza.
norte <- which.max(centro$lat)

# Os outros cinco, em ordem de longitude, de oeste para leste.
oeste_para_leste <- order(centro$long)

oeste_para_leste <- oeste_para_leste[oeste_para_leste != norte]

# Cores, na ordem das colunas da matriz Q: verde, laranja, vermelho, azul e roxo de oeste para leste.
my.colors <- rep(NA, bestK)

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

names(my.colors) <- colnames(qmatrix)

# Nome de cada grupo, na mesma lógica.
nomes_grupos <- rep(NA, bestK)

nomes_grupos[norte] <- "Norte do Amazonas"

nomes_grupos[oeste_para_leste] <- c("Madeira-Tapajós", "Tapajós-Xingu", "Tocantins-Araguaia", "Leste do Tocantins", "Mata Atlântica")

names(nomes_grupos) <- colnames(qmatrix)

# Conferir a cor e o nome que cada coluna recebeu.
data.frame(cor = my.colors, grupo = nomes_grupos)

# Nomes dos indivíduos sem o prefixo "Ken_", para caberem embaixo das barras.
indi <- gsub("Ken_", "", rownames(genotipes_t))

#+ fig.width=10, fig.height=4
# Gráfico de barras do LEA. Ele reordena os indivíduos por grupo e devolve essa ordem em bp$order.
bp <- barchart(project.snmf, K = bestK, run = bestrun, border = "grey20", space = 0, col = my.colors, xlab = "Indivíduos", ylab = "Proporção de ancestralidade", main = "Matriz de ancestralidade (K = 6)")

# Escrever o nome de cada indivíduo embaixo da sua barra, na ordem em que o gráfico os colocou.
axis(1, at = 1:length(bp$order), labels = indi[bp$order], las = 3, cex.axis = 0.5)

#' Cada barra é um indivíduo, e a altura de cada cor dentro da barra é o valor daquele grupo na matriz Q. Dois exemplos ajudam a ler o gráfico.

# Dois indivíduos como exemplo: o 91 e o 86.
round(qmatrix[c("Ken_91", "Ken_86"), ], 2)

#' O indivíduo 91 tem praticamente todo o genoma atribuído a um único grupo: a barra dele é de uma cor só. O 86 divide o genoma entre vários grupos e aparece como uma barra de várias cores. Indivíduos assim costumam aparecer onde grupos vizinhos se encontram e trocam genes, mas existem outras possibilidades para a existência desse padrão.

write.csv(qmatrix, file.path(out_dir, "qmatrix_Ken_calcarata.csv"))

cat("Salvo em: ", file.path(out_dir, "qmatrix_Ken_calcarata.csv"), "\n", sep = "")

#' # A estrutura genética no mapa
#'
#' No mapa, cada localidade vira um gráfico de pizza. Em várias localidades há mais de um indivíduo, então podemos juntar os indivíduos de uma mesma localidade e mostrar a ancestralidade média.

# aggregate() junta as linhas com o mesmo loc_id e aplica uma função a cada grupo de linhas. Aqui, a média da matriz Q por localidade.
qmatrix_pop <- aggregate(qmatrix, by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

head(qmatrix_pop)

# O mesmo para as coordenadas: indivíduos da mesma localidade podem ter coordenadas um pouco diferentes, e a pizza fica no ponto médio.
coords_pop <- aggregate(kentropyx_RAD_coor[, c("long_wgs", "lat_wgs")], by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

head(coords_pop)

# merge() junta as duas tabelas pela coluna que elas têm em comum, o loc_id. O resultado tem a posição e a ancestralidade de cada localidade.
pizzas <- merge(coords_pop, qmatrix_pop, by = "loc_id")

head(pizzas)

# Uma linha por localidade.
nrow(pizzas)

#' O fundo do mapa é feito de camadas de dados espaciais, que são arquivos com polígonos ou linhas e as suas coordenadas. Aqui usamos três camadas públicas, já recortadas para a área de estudo e gravadas na pasta `dados/mapa_base/`. Os contornos dos países e os rios vêm do Natural Earth, e as formações vegetais vêm do mapa de ecorregiões do mundo ([Dinerstein et al. 2017](https://doi.org/10.1093/biosci/bix014)). A página [um mapa mais elaborado](alt_mapa_base.html) mostra como baixar e preparar essas camadas.

# Camadas de fundo do mapa: formações vegetais e rios.
formacoes <- st_read(file.path("dados", "mapa_base", "formacoes.gpkg"), quiet = TRUE)

formacoes$formacao

# Floresta de um lado, formações abertas e secas do outro.
floresta <- formacoes[formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

aberto <- formacoes[!formacoes$formacao %in% c("Floresta úmida", "Manguezal"), ]

rios <- st_read(file.path("dados", "mapa_base", "rios.gpkg"), quiet = TRUE)

# scalerank vai de 1 (os maiores rios) a 9 (os menores). Ficamos com os maiores.
rios <- rios[rios$scalerank <= 6, ]

#+ fig.width=9, fig.height=6.6
# As camadas são desenhadas na ordem em que aparecem: fundo, vegetação, rios, fronteiras e, por cima, as pizzas.
mapa_pizzas <- ggplot() +
  geom_sf(data = paises, fill = "grey96", colour = NA) +
  geom_sf(data = floresta, fill = "#b9d8ab", colour = NA) +
  geom_sf(data = aberto, fill = "#f2e3a1", colour = NA) +
  geom_sf(data = rios, colour = "#3f7fb5", linewidth = 0.35) +
  geom_sf(data = paises, fill = NA, colour = "grey30", linewidth = 0.25) +
  geom_scatterpie(data = pizzas, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.8), cols = colnames(qmatrix), colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = my.colors, labels = nomes_grupos, name = "Grupo genético") +
  annotation_scale(location = "br", width_hint = 0.2) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = expression(paste("Ancestralidade média por localidade de ", italic("Kentropyx calcarata"), " (K = 6)")), caption = "Verde: florestas úmidas. Amarelo: formações abertas e secas. Azul: grandes rios.") +
  theme_classic() +
  theme(panel.background = element_rect(fill = "#e4eef4"), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

mapa_pizzas

ggsave(file.path(out_dir, "mapa_pizzas_K6.png"), mapa_pizzas, width = 9, height = 6.6, dpi = 300)

cat("Salvo em: ", file.path(out_dir, "mapa_pizzas_K6.png"), "\n", sep = "")

#' No caso, cada pizza é uma localidade, e as fatias mostram a ancestralidade média dos indivíduos coletados ali. Os grupos acompanham os grandes rios da Amazônia. Há um grupo ao norte do rio Amazonas (cinza) e, ao sul dele, uma sequência de oeste para leste que segue os interflúvios: entre o Madeira e o Tapajós (verde), entre o Tapajós e o Xingu (laranja), na região do Tocantins e do Araguaia (vermelho) e a leste do Tocantins (azul). O grupo da Mata Atlântica (roxo) está isolado dos demais pela diagonal de formações abertas, a faixa amarela do mapa.
#'
#' A mistura ocorre principalmente no leste da Amazônia e pode indicar que, apesar de os rios e as formações abertas reduzirem a troca de genes entre os grupos, eles não a impedem.
#'
#' ## O mesmo resultado, por indivíduo
#'
#' O mapa acima segue o do artigo e resume cada localidade numa pizza só. Uma segunda forma de mostrar o mesmo resultado é desenhar **uma pizza por indivíduo**. Como vários indivíduos foram coletados no mesmo ponto, as pizzas deles cairiam umas sobre as outras. Para que todas apareçam, **cada pizza é afastada um pouco do ponto de coleta**, em círculo, e uma linha fina liga a pizza ao lugar verdadeiro. O número de indivíduos não muda: são os mesmos 66.
#'
#' ![](figuras/mapa_elaborado.png)
#'
#' Este segundo mapa também tem um fundo mais trabalhado, com relevo, biomas e estados.
#'
#' ::: {.alternativa}
#' **Alternativa.** O código deste mapa, incluindo como baixar as camadas de fundo e como afastar as pizzas, está em [um mapa mais elaborado](alt_mapa_base.html).
#' :::
#'
#' # Outra forma de ver a estrutura: PCA
#'
#' O sNMF parte de um modelo (populações ancestrais que se misturam). A análise de componentes principais (PCA) não supõe modelo nenhum e só indica os eixos em que os indivíduos mais diferem. Quando os dois métodos contam a mesma história, ganhamos confiança no resultado. A PCA também mostra uma coisa que as barras não mostram, que é quais grupos são mais parecidos entre si (essa inferência de proximidade deve ser olhada com cuidado, e existem métodos mais adequados para isso se essa for a questão principal).

# A PCA não aceita dados faltantes. Para esta figura exploratória, cada dado faltante recebe a média daquele SNP entre os indivíduos.
genotipes_pca <- genotipes_t

# Média de cada SNP (coluna), ignorando os NA.
media_snp <- colMeans(genotipes_t, na.rm = TRUE)

# Linha e coluna de cada célula vazia da matriz.
faltantes <- which(is.na(genotipes_pca), arr.ind = TRUE)

head(faltantes)

# Cada célula vazia recebe a média da sua coluna.
genotipes_pca[faltantes] <- media_snp[faltantes[, "col"]]

# Não pode sobrar nenhum NA.
sum(is.na(genotipes_pca))

pca <- prcomp(genotipes_pca, center = TRUE, scale. = FALSE)

# Porcentagem da variação genética em cada eixo.
variancia <- 100 * pca$sdev^2 / sum(pca$sdev^2)

round(variancia[1:10], 1)

#+ fig.width=6, fig.height=3.8
barplot(variancia[1:10], names.arg = 1:10, col = "grey60", border = NA, xlab = "Componente principal", ylab = "% da variação", main = "Variação explicada por eixo")

#' O primeiro eixo guarda cerca de um quarto da variação genética e o segundo, um décimo. Daí em diante cada eixo acrescenta pouco.

# Tabela com os três primeiros eixos, o grupo dominante de cada indivíduo (a coluna de maior valor na matriz Q) e as coordenadas.
pcs <- data.frame(Sample_ID_full = rownames(genotipes_t), pca$x[, 1:3], grupo = colnames(qmatrix)[max.col(qmatrix)], long_wgs = kentropyx_RAD_coor$long_wgs, lat_wgs = kentropyx_RAD_coor$lat_wgs)

head(pcs)

#+ fig.width=7.5, fig.height=5.2
# Margem direita larga, para a legenda ficar fora do gráfico.
par(mar = c(4.5, 4.5, 2, 11), xpd = TRUE)

plot(pcs$PC1, pcs$PC2, pch = 21, bg = my.colors[pcs$grupo], cex = 1.6, xlab = paste0("PC1 (", round(variancia[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia[2], 1), "%)"), main = "PCA dos genótipos")

legend("topright", inset = c(-0.48, 0), legend = nomes_grupos, pt.bg = my.colors, pch = 21, pt.cex = 1.4, bty = "n", title = "Grupo dominante (sNMF)")

# Voltar as margens do gráfico ao padrão.
par(mar = c(5, 4, 4, 2) + 0.1, xpd = FALSE)

#' Cada ponto é um indivíduo, com a cor do grupo em que o sNMF lhe deu a maior ancestralidade. O primeiro eixo ordena os indivíduos de oeste para leste e o segundo separa os do norte do Amazonas, como mostra o mapa logo abaixo, em que os valores de cada eixo aparecem no lugar de coleta de cada indivíduo. Os indivíduos da Mata Atlântica ficam junto dos do leste da Amazônia: nesses dois eixos eles quase não se distinguem, o que as barras de ancestralidade não deixavam ver.

# Os mesmos eixos no mapa. scale() padroniza os valores de cada eixo (média 0, desvio 1), para os dois painéis usarem a mesma escala de cor.
pcs_mapa <- rbind(data.frame(pcs[, c("long_wgs", "lat_wgs")], eixo = "PC1", score = as.numeric(scale(pcs$PC1))), data.frame(pcs[, c("long_wgs", "lat_wgs")], eixo = "PC2", score = as.numeric(scale(pcs$PC2))))

head(pcs_mapa)

#+ fig.width=10, fig.height=4.6
ggplot() +
  geom_sf(data = paises, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = pcs_mapa, aes(x = long_wgs, y = lat_wgs, fill = score), shape = 21, size = 3, colour = "grey20") +
  scale_fill_viridis_c(name = "Valor no eixo\n(padronizado)") +
  facet_wrap(~eixo) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Os dois primeiros eixos da PCA no espaço") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

#' Cada ponto é um indivíduo no lugar onde foi coletado, e a cor é o valor dele no eixo. Os eixos da PCA não foram estimados a partir de nada de geografia, mas, mesmo assim, boa parte do padrão dos grupos do sNMF é recuperada no mapa.
#'
#' # O que foi gravado e o que vem depois
#'
#' Para terminar, gravamos os objetos que os próximos roteiros vão usar.

# A matriz de genótipos filtrada, com os nomes dos indivíduos e dos loci, fica gravada para o próximo roteiro.
saveRDS(genotipes_t, file.path(out_dir, "genotipes_t.rds"))

cat("Salvo em: ", file.path(out_dir, "genotipes_t.rds"), "\n", sep = "")

list.files(out_dir, pattern = "csv$|png$|lfmm$|snmfProject$|rds$")

#' O próximo roteiro procura os SNPs associados ao clima, com dois métodos: a análise de redundância (RDA) e os modelos mistos de fatores latentes (LFMM). Os dois precisam do que fizemos aqui. O LFMM pede o número de fatores latentes, que vem do *K* do sNMF. A RDA parcial pede covariáveis que representem a estrutura neutra, que vêm dos primeiros eixos de uma PCA.
