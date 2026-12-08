# Alternativa: genomas de referência e ressequenciamento
# Versão enxuta do roteiro. A versão com as explicações e a saída de cada comando está na página do tutorial.

# -----------------------------------------------------------------------
# Antes de começar
# -----------------------------------------------------------------------

# Instalação (rodar só uma vez): install.packages(c("vcfR", "vegan", "robust", "sf", "ggplot2", "scatterpie")); BiocManager::install("qvalue")
library(vcfR)        # leitura de arquivos VCF
library(vegan)       # RDA e PCA
library(robust)      # distância de Mahalanobis robusta
library(qvalue)      # correção para testes múltiplos
library(sf)          # camadas dos mapas
library(ggplot2)     # mapas
library(scatterpie)  # pizzas nos mapas

# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

# Pasta com os dados simulados e pasta de resultados desta página.
pasta_dados <- file.path("dados", "ressequenciamento_simulado")

out_dir <- file.path("outputs", "alt_genomas_completos")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que esta página gravar fica em: ", out_dir, "\n", sep = "")

# -----------------------------------------------------------------------
# Limpeza e mapeamento
# -----------------------------------------------------------------------

# O relatório de mapeamento (samtools flagstat) de todos os indivíduos, gravado pelo pipeline.
flagstat <- readLines(file.path(pasta_dados, "flagstat_todos.txt"))

# O relatório do primeiro indivíduo: as linhas até o começo do segundo.
cat(flagstat[1:(grep("^==", flagstat)[2] - 1)], sep = "\n")

# -----------------------------------------------------------------------
# Chamada de variantes
# -----------------------------------------------------------------------

# O relatório de qualidade: uma linha por posição variável, com o scaffold, a posição, as duas bases, a qualidade da variante, o número de alelos genotipados e o total de leituras.
report_qualidade <- read.table(gzfile(file.path(pasta_dados, "report_de_qualidade.tab.gz")), col.names = c("scaffold", "posicao", "ref", "alt", "qualidade", "n_alelos", "profundidade"))

dim(report_qualidade)

head(report_qualidade)

# O relatório de profundidade por indivíduo: o nome que o BCFtools dá a cada indivíduo é o caminho do arquivo BAM.
report_ind <- read.table(file.path(pasta_dados, "report_de_profundidade_por_ind.idepth"), header = TRUE)

head(report_ind)

# -----------------------------------------------------------------------
# Ler o VCF
# -----------------------------------------------------------------------

arquivo_vcf <- file.path(pasta_dados, "kentropyx_simulado.vcf.gz")

vcf <- read.vcfR(arquivo_vcf, verbose = FALSE)

vcf

# As primeiras colunas de um VCF descrevem cada posição variável: em que scaffold ela está (CHROM), em que base (POS), a base do genoma de referência (REF), a base alternativa (ALT) e a qualidade da variante (QUAL).
head(getFIX(vcf))

# Depois vem uma coluna por indivíduo. A coluna FORMAT diz o que há em cada célula e em que ordem.
vcf@gt[1:4, 1:3]

# O BCFtools deixa vazio o nome das posições (coluna ID). addID() dá a cada uma um nome com o scaffold e a posição.
vcf <- addID(vcf)

# extract.gt() separa um campo de cada vez. Primeiro o genótipo chamado.
GT <- extract.gt(vcf, element = "GT")

GT[1:5, 1:2]

# O número de leituras, já como número, e as leituras com o alelo alternativo (o segundo número do campo AD).
DP <- extract.gt(vcf, element = "DP", as.numeric = TRUE)

AD_alt <- masplit(extract.gt(vcf, element = "AD"), record = 2, sort = 0)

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

# -----------------------------------------------------------------------
# O gabarito
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# Onde estão os indivíduos
# -----------------------------------------------------------------------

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

mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, size = n_ind, fill = cobertura), shape = 21, colour = "grey20") +
  scale_fill_viridis_c(name = "Cobertura média\n(leituras por posição)") +
  scale_size_continuous(name = "Indivíduos", range = c(2.5, 7), breaks = 1:4) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = expression(paste("Localidades de ", italic("Kentropyx calcarata"), " e cobertura do sequenciamento simulado")))

# -----------------------------------------------------------------------
# Qualidade
# -----------------------------------------------------------------------

# Qualidade das posições que a simulação fez variar e das que não fez, em escala logarítmica.
boxplot(log10(posicoes$qualidade) ~ ifelse(tipo_posicao == "nao_simulada", "Não existem (erro)", "Existem"), col = c("grey70", "tomato"), xlab = "", ylab = "Qualidade da variante (log10)", main = "Qualidade das variantes")

abline(h = log10(30), col = "red", lty = 2)

# Quantas posições de cada tipo ficam abaixo (FALSE) e acima (TRUE) de qualidade 30.
table(tipo_posicao, qualidade_30_ou_mais = posicoes$qualidade >= 30)

# -----------------------------------------------------------------------
# Cobertura
# -----------------------------------------------------------------------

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

plot(cobertura_sitio, het_snp, pch = 19, cex = 0.3, col = rgb(0, 0, 0, 0.2), xlab = "Leituras por indivíduo (média da posição)", ylab = "Proporção de indivíduos heterozigotos", main = "Cobertura e heterozigotos por posição")

abline(v = c(limite_min, limite_max), col = "red", lty = 2)

# Conferência com o gabarito: de que tipo são as posições abaixo, dentro e acima dos limites.
table(tipo_posicao, cobertura = ifelse(cobertura_sitio > limite_max, "acima", ifelse(cobertura_sitio < limite_min, "abaixo", "dentro")))

# Posições que passam nos filtros de qualidade e de cobertura.
posicao_ok <- posicoes$qualidade >= 30 & cobertura_sitio >= limite_min & cobertura_sitio <= limite_max

sum(posicao_ok)

# -----------------------------------------------------------------------
# O problema da cobertura baixa
# -----------------------------------------------------------------------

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

barplot(acerto, beside = TRUE, col = c("darkorange", "grey60"), border = NA, ylim = c(0, 1.15), xlab = "Número de leituras na posição", ylab = "Proporção de genótipos certos", main = "Acerto dos genótipos chamados", legend.text = TRUE, args.legend = list(x = "top", horiz = TRUE, bty = "n"))

# Proporção de genótipos certos em cada indivíduo.
acerto_ind <- rowMeans(genotipes[, posicao_ok] == genotipo_verdadeiro[, posicao_ok], na.rm = TRUE)

plot(cobertura_ind, acerto_ind, pch = 19, col = "grey40", xlab = "Cobertura do indivíduo", ylab = "Proporção de genótipos certos", main = "Acerto dos genótipos e cobertura")

# -----------------------------------------------------------------------
# Verossimilhança de genótipo
# -----------------------------------------------------------------------

# Erro de sequenciamento por base lida.
erro <- 0.001

# Um exemplo: 3 leituras, 1 delas com o alelo alternativo. dbinom() dá a probabilidade de ver 1 leitura alternativa em 3 quando a chance de cada leitura ser alternativa é quase 0 (genótipo 0), 0,5 (genótipo 1) ou quase 1 (genótipo 2).
round(dbinom(1, size = 3, prob = c(erro, 0.5, 1 - erro)), 4)

# Outro exemplo: uma leitura só, com o alelo alternativo.
round(dbinom(1, size = 1, prob = c(erro, 0.5, 1 - erro)), 4)

# O mesmo cálculo para todas as células: uma matriz de verossimilhança para cada genótipo.
vero_0 <- dbinom(AD_alt, DP, erro)

vero_1 <- dbinom(AD_alt, DP, 0.5)

vero_2 <- dbinom(AD_alt, DP, 1 - erro)

# As três verossimilhanças do primeiro indivíduo nos cinco primeiros SNPs, ao lado das leituras.
round(data.frame(leituras = DP[1, 1:5], alternativas = AD_alt[1, 1:5], vero_0 = vero_0[1, 1:5], vero_1 = vero_1[1, 1:5], vero_2 = vero_2[1, 1:5]), 3)

# -----------------------------------------------------------------------
# Frequência dos alelos por população
# -----------------------------------------------------------------------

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

# Um sorteio de 20 mil células, para o gráfico não ficar carregado. set.seed() faz o sorteio sair igual toda vez.
set.seed(1)

sorteio <- sample(which(!is.na(AllFreq) & col(AllFreq) %in% which(posicao_ok)), 20000)

plot(jitter(freq_verdadeira[sorteio], amount = 0.02), AllFreq[sorteio], pch = 19, cex = 0.3, col = rgb(0, 0, 0, 0.15), xlab = "Frequência verdadeira na população", ylab = "Frequência estimada pelas verossimilhanças", main = "Frequência dos alelos por população")

abline(0, 1, col = "red", lty = 2)

# -----------------------------------------------------------------------
# Filtros
# -----------------------------------------------------------------------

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

hist(maf[posicao_ok], breaks = 50, col = "grey60", border = "white", xlab = "Frequência do alelo menos comum (MAF)", ylab = "Número de SNPs", main = "Alelos raros")

abline(v = 0.05, col = "red", lty = 2)

# -----------------------------------------------------------------------
# Desequilíbrio de ligação
# -----------------------------------------------------------------------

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

# No eixo horizontal, o meio de cada faixa de distância, em milhares de bases (kb), em escala logarítmica.
meio_faixa <- (faixas[-1] + faixas[-length(faixas)]) / 2000

plot(meio_faixa, r2_grupo, type = "b", pch = 19, log = "x", ylim = c(0, max(r2_grupo) * 1.1), xlab = "Distância entre os SNPs (kb)", ylab = "r² médio", main = "Desequilíbrio de ligação e distância")

lines(meio_faixa, r2_todos, type = "b", pch = 1, lty = 2)

legend("topright", legend = c("Dentro do maior grupo genético", "Todos os indivíduos"), pch = c(19, 1), lty = c(1, 2), bty = "n")

# -----------------------------------------------------------------------
# Um SNP a cada 10 mil bases
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# As duas tabelas do tutorial
# -----------------------------------------------------------------------

genotipes_t <- genotipes[, SNP_estrutura]

dim(genotipes_t)

genotipes_t[1:6, 1:4]

AllFreq <- AllFreq[, SNP_to_keep]

for (snp in which(colSums(is.na(AllFreq)) > 0)) {
  AllFreq[is.na(AllFreq[, snp]), snp] <- mean(AllFreq[, snp], na.rm = TRUE)
}

# Como no roteiro 2, ficam os SNPs com frequência média entre populações entre 0,05 e 0,95.
freq_mean <- colMeans(AllFreq)

AllFreq <- AllFreq[, freq_mean >= 0.05 & freq_mean <= 0.95]

dim(AllFreq)

round(AllFreq[1:5, 1:5], 2)

# -----------------------------------------------------------------------
# A estrutura genética reaparece?
# -----------------------------------------------------------------------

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

par(mfrow = c(1, 2))

plot(pca_chamados$x[, 1], pca_chamados$x[, 2], pch = 21, bg = my.colors[grupo], cex = 1.4, xlab = paste0("PC1 (", round(variancia_chamados[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_chamados[2], 1), "%)"), main = "Genótipos chamados")

plot(pca_verdadeiros$x[, 1], pca_verdadeiros$x[, 2], pch = 21, bg = my.colors[grupo], cex = 1.4, xlab = paste0("PC1 (", round(variancia_verdadeiros[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_verdadeiros[2], 1), "%)"), main = "Genótipos verdadeiros")

par(mfrow = c(1, 1))

# O primeiro eixo da PCA no mapa: a média dos indivíduos de cada localidade.
localidades$PC1 <- as.vector(tapply(pca_chamados$x[, 1], loc_id, mean)[populacoes])

mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = PC1), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, name = "PC1") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = "Primeiro eixo da PCA dos genótipos simulados, por localidade")

# -----------------------------------------------------------------------
# De volta ao caminho principal
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# O resultado ao longo do genoma
# -----------------------------------------------------------------------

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

manhattan(resultado, outliers_RDA, "RDA: associação com o clima ao longo do genoma")

# Quantos candidatos há em cada scaffold.
table(factor(resultado$scaffold[resultado$id %in% outliers_RDA], levels = paste0("scaffold_", 1:20)))

# O scaffold com mais candidatos, e o SNP de menor valor de p fora dele.
scaffold_plato <- names(which.max(table(resultado$scaffold[resultado$id %in% outliers_RDA])))

melhor <- which(resultado$logp == max(resultado$logp[resultado$scaffold != scaffold_plato]))[1]

resultado[melhor, ]

perto <- resultado$scaffold == resultado$scaffold[melhor] & abs(resultado$posicao - resultado$posicao[melhor]) <= 150000

par(mfrow = c(1, 2))

plot(resultado$posicao[perto] / 1000, resultado$logp[perto], pch = 19, col = "grey40", xlab = paste0("Posição no ", sub("_", " ", resultado$scaffold[melhor]), " (kb)"), ylab = "-log10(p)", main = "Um pico, de perto")

abline(h = thres_env, col = "red", lty = 2)

plot(resultado$posicao[resultado$scaffold == scaffold_plato] / 1000, resultado$logp[resultado$scaffold == scaffold_plato], pch = 19, col = "grey40", xlab = paste0("Posição no ", sub("_", " ", scaffold_plato), " (kb)"), ylab = "-log10(p)", main = "O platô, de perto")

abline(h = thres_env, col = "red", lty = 2)

par(mfrow = c(1, 1))

# O alelo do pico no mapa: a frequência do SNP de menor valor de p fora do platô, em cada localidade.
localidades$freq_pico <- AllFreq[, resultado$id[melhor]]

mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = freq_pico), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_viridis_c(name = "Frequência\ndo alelo", limits = c(0, 1)) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = paste0("Frequência do alelo do SNP ", resultado$id[melhor], " por localidade"))

# -----------------------------------------------------------------------
# Quantas regiões foram encontradas
# -----------------------------------------------------------------------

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

# -----------------------------------------------------------------------
# Um bloco que não recombina
# -----------------------------------------------------------------------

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

plot(1:nrow(janelas_pca) / 10 - 0.05, janelas_pca$pc1, type = "h", lwd = 3, col = ifelse(janelas_pca$pc1 > limite_pc1, "darkorange", ifelse(as.numeric(sub("scaffold_", "", janelas_pca$scaffold)) %% 2 == 1, "grey45", "grey75")), xaxt = "n", xlab = "Scaffold", ylab = "Variação no primeiro eixo (%)", main = "PCA em janelas de 100 mil bases")

axis(1, at = 1:20 - 0.5, labels = 1:20, cex.axis = 0.8)

abline(h = limite_pc1, col = "red", lty = 2)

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

par(mfrow = c(1, 3))

plot(pca_bloco$x[, 1], pca_bloco$x[, 2], pch = 21, bg = cores_arranjo[arranjo + 1], cex = 1.5, xlab = paste0("PC1 (", round(variancia_bloco[1], 1), "%)"), ylab = paste0("PC2 (", round(variancia_bloco[2], 1), "%)"), main = "PCA só do bloco")

boxplot(het_bloco ~ arranjo, col = cores_arranjo, xlab = "Cópias do arranjo invertido", ylab = "Proporção de posições heterozigotas no bloco", main = "Heterozigotos no bloco")

boxplot(partidas / cobertura_ind ~ arranjo, col = cores_arranjo, xlab = "Cópias do arranjo invertido", ylab = "Leituras partidas / cobertura", main = "Leituras partidas")

par(mfrow = c(1, 1))

# Conferência com o gabarito: o número de cópias do arranjo invertido em cada indivíduo, estimado e verdadeiro.
table(estimado = arranjo, verdadeiro = gabarito$arranjo_ind[rownames(genotipes)])

# -----------------------------------------------------------------------
# O arranjo no espaço e contra o clima
# -----------------------------------------------------------------------

# Frequência do arranjo invertido em cada localidade.
localidades$invertido <- as.vector(tapply(arranjo, loc_id, mean)[populacoes]) / 2

localidades$referencia <- 1 - localidades$invertido

mapa_fundo() +
  geom_scatterpie(data = localidades, aes(x = long_wgs, y = lat_wgs, group = loc_id, r = 0.75), cols = c("referencia", "invertido"), colour = "grey20", linewidth = 0.2) +
  scale_fill_manual(values = c(referencia = "#2166ac", invertido = "#b2182b"), labels = c(referencia = "Como no genoma de referência", invertido = "Invertido"), name = "Arranjo") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = "Frequência dos dois arranjos do bloco por localidade")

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

plot(Env[, variavel_arranjo], localidades$invertido, pch = 21, bg = "#b2182b", cex = 1.3, xlab = paste0(variavel_arranjo, " (padronizada)"), ylab = "Frequência do arranjo invertido", main = "O arranjo e o clima")

abline(lm(localidades$invertido ~ Env[, variavel_arranjo]), lty = 2)

# -----------------------------------------------------------------------
# A RDA sem o bloco
# -----------------------------------------------------------------------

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

manhattan(resultado_sem_bloco, outliers_sem_bloco, "RDA sem os SNPs do bloco")

regioes_sem_bloco <- resumo_regioes(resultado_sem_bloco, outliers_sem_bloco)

# As duas rodadas lado a lado: o maior valor de cada região e o número de candidatos, com o bloco e sem ele.
data.frame(regioes_rda[, 1:3], logp_com_bloco = regioes_rda$maior_logp, logp_sem_bloco = regioes_sem_bloco$maior_logp, candidatos_com_bloco = regioes_rda$n_candidatos, candidatos_sem_bloco = regioes_sem_bloco$n_candidatos)

falsos_sem_bloco <- sum(resultado_sem_bloco$tipo[resultado_sem_bloco$id %in% outliers_sem_bloco] == "neutro")

falsos_sem_bloco

# Regiões encontradas em cada rodada.
achadas_com <- regioes_rda$n_candidatos > 0

achadas_sem <- regioes_sem_bloco$n_candidatos > 0

# -----------------------------------------------------------------------
# Número de cópias
# -----------------------------------------------------------------------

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

par(mfrow = c(2, 1), mar = c(4, 4, 2.5, 1))

plot(janelas$inicio[no_scaffold] / 1000, media_janela[no_scaffold], type = "h", col = "grey40", xlab = "Posição no scaffold 3 (kb)", ylab = "Profundidade relativa (média)", main = "Profundidade média entre os indivíduos")

abline(h = 1, col = "red", lty = 2)

plot(janelas$inicio[no_scaffold] / 1000, variacao_janela[no_scaffold], type = "h", col = "grey40", xlab = "Posição no scaffold 3 (kb)", ylab = "Desvio padrão / raiz da média", main = "Diferença entre os indivíduos")

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

# -----------------------------------------------------------------------
# Procurar os trechos que variam
# -----------------------------------------------------------------------

# Mediana móvel de cinco janelas, dentro de cada scaffold.
variacao_suave <- unlist(tapply(variacao_janela, factor(janelas$scaffold, levels = paste0("scaffold_", 1:20)), runmed, k = 5))

# Limite: oito desvios (medidos de forma robusta, pela mediana) acima da mediana do genoma.
limite_variacao <- median(variacao_suave) + 8 * mad(variacao_suave)

round(limite_variacao, 3)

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

# Número de cópias estimado: duas vezes a profundidade relativa média nas janelas do trecho.
copias <- matrix(NA, nrow = nrow(genotipes), ncol = nrow(trechos), dimnames = list(rownames(genotipes), paste0(trechos$scaffold, "_", trechos$inicio)))

for (j in 1:nrow(trechos)) {
  do_trecho <- which(janelas$scaffold == trechos$scaffold[j] & janelas$inicio >= trechos$inicio[j] & janelas$fim <= trechos$fim[j])
  copias[, j] <- 2 * rowMeans(profundidade_relativa[, do_trecho, drop = FALSE])
}

round(head(copias), 2)

par(mfrow = c(2, 2), mar = c(4, 4, 2.5, 1))

for (j in 1:min(4, ncol(copias))) {
  hist(copias[, j], breaks = seq(0, max(copias) + 0.25, 0.25), col = "grey60", border = "white", xlab = "Número de cópias estimado", ylab = "Indivíduos", main = colnames(copias)[j])
  abline(v = 2:4, col = "red", lty = 3)
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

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

# -----------------------------------------------------------------------
# O número de cópias no espaço e contra o clima
# -----------------------------------------------------------------------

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

mapa_fundo() +
  geom_point(data = localidades, aes(x = long_wgs, y = lat_wgs, fill = copias), shape = 21, size = 4.5, colour = "grey20") +
  scale_fill_viridis_c(option = "magma", direction = -1, name = "Cópias\n(média)") +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(title = paste0("Número médio de cópias do trecho ", melhor_teste$trecho, " por localidade"))

plot(Env[, melhor_teste$variavel], localidades$copias, pch = 21, bg = "#b2182b", cex = 1.3, xlab = paste0(melhor_teste$variavel, " (padronizada)"), ylab = "Número médio de cópias", main = "Número de cópias e clima")

abline(lm(localidades$copias ~ Env[, melhor_teste$variavel]), lty = 2)

# -----------------------------------------------------------------------
# O que foi gravado
# -----------------------------------------------------------------------

# A matriz de genótipos no formato do roteiro 1 (SNPs desbastados).
saveRDS(genotipes_t, file.path(out_dir, "genotipes_t_simulado.rds"))

cat("Salvo em: ", file.path(out_dir, "genotipes_t_simulado.rds"), "\n", sep = "")

# A tabela de frequências por população no formato do roteiro 2 (todos os SNPs filtrados) e o endereço de cada SNP.
saveRDS(list(AllFreq = AllFreq, posicoes = posicoes[match(colnames(AllFreq), posicoes$id), ]), file.path(out_dir, "AllFreq_simulado.rds"))

cat("Salvo em: ", file.path(out_dir, "AllFreq_simulado.rds"), "\n", sep = "")

# As variantes estruturais por indivíduo: o número de cópias do arranjo invertido e o número de cópias de cada trecho.
write.csv(data.frame(individuo = rownames(genotipes), loc_id = loc_id, arranjo_invertido = arranjo, round(copias, 2)), file.path(out_dir, "variantes_estruturais_simuladas.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "variantes_estruturais_simuladas.csv"), "\n", sep = "")

