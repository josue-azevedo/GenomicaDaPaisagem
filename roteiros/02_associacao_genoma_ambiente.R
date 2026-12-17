#' ---
#' title: "2. Associação genoma-ambiente"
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
#' No [roteiro 1](01_estrutura_genetica.html) descrevemos a estrutura genética da espécie. Agora procuramos os SNPs cuja frequência alélica acompanha o clima, por exemplo: onde é mais quente ou mais sazonal, um alelo é mais comum e, onde é mais ameno, o outro. Esse padrão é o que se espera de um trecho do genoma sob seleção pelo clima, e as análises que o procuram são chamadas de associação genoma-ambiente (GEA, de *genome-environment association*; [Rellstab et al. 2015](https://doi.org/10.1111/mec.13322)). Essas análises são capazes de detectar a correlação das frequências alélicas com o ambiente, mas não conseguem dizer se o processo que levou a esse padrão foi, de fato, a seleção natural. Por isso é sempre útil pensar também nas explicações alternativas.
#'
#' ![](figuras/fluxo_geral_2.svg)
#'
#' A estrutura genética neutra também pode produzir esse padrão. Se dois grupos genéticos vivem em climas diferentes, milhares de SNPs que diferem entre eles por acaso vão parecer associados ao clima. Por isso os dois métodos que usamos neste tutorial descontam a estrutura neutra antes de associar com o clima, cada um a seu modo:
#'
#' - A **análise de redundância** (RDA; [Capblancq & Forester 2021](https://doi.org/10.1111/2041-210X.13722)) analisa todos os SNPs e todas as variáveis climáticas ao mesmo tempo. A estrutura neutra entra como covariável, representada pelos primeiros eixos de uma PCA dos genótipos.
#' - Os **modelos mistos de fatores latentes** (LFMM; [Caye et al. 2019](https://doi.org/10.1093/molbev/msz008)) testam um SNP de cada vez contra uma variável ambiental. A estrutura neutra entra como fatores latentes, em número igual ao *K* do sNMF.
#'
#' Ambos os métodos podem produzir uma grande quantidade de falsos positivos. Seguindo o artigo, para tentar minimizar os falsos positivos únicos de cada abordagem, ficamos só com os SNPs apontados pelos dois ([Forester et al. 2018](https://doi.org/10.1111/mec.14584)).
#'
#' Boa parte deste roteiro segue o tutorial de RDA para genômica da paisagem de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722), cujo código está em [github.com/Capblancq/RDA-landscape-genomics](https://github.com/Capblancq/RDA-landscape-genomics). Vêm de lá a sequência das análises, a função `rdadapt` e os nomes de vários objetos (`AllFreq`, `Env`, `Variables`, `RDA_env`, `scale_env`), que mantivemos iguais para facilitar a comparação.
#'
#' As análises são feitas por localidade, não por indivíduo, apesar de ser possível fazer essas análises por indivíduo. Como indivíduos coletados no mesmo lugar vivem sob o mesmo clima, não são duas observações independentes da relação entre genótipo e ambiente. A unidade passa a ser a população, delimitada como cada localidade do roteiro 1, ou seja, neste caso, os indivíduos de uma mesma célula do raster climático, resumidos pela frequência de cada alelo.
#'
#' # Antes de começar
#'
#' Este roteiro usa o que o roteiro 1 gravou (a matriz de genótipos filtrada e o projeto do sNMF). Rode o roteiro 1 antes. Além do LEA, do sf e do ggplot2, entram quatro pacotes novos: o terra lê os rasters climáticos, o vegan faz a RDA e as PCAs, e o robust e o qvalue são usados no teste que aponta os SNPs candidatos.

# Instalação (rodar só uma vez): install.packages(c("terra", "vegan", "robust")); BiocManager::install("qvalue")
library(LEA)       # imputação e LFMM
library(sf)        # dados vetoriais (pontos, linhas, polígonos)
library(terra)     # rasters
library(vegan)     # RDA e PCA
library(robust)    # distância de Mahalanobis robusta
library(qvalue)    # correção para testes múltiplos
library(ggplot2)   # figuras

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

# Pasta de resultados do roteiro 1 (de onde lemos) e deste roteiro (onde gravamos).
dir_roteiro1 <- file.path("outputs", "01_estrutura_genetica")

out_dir <- file.path("outputs", "02_associacao_genoma_ambiente")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

#' # O que vem do roteiro 1
#'
#' Começamos lendo o que o roteiro 1 produziu, que é a matriz de SNPs filtrados, com os indivíduos nas linhas, os SNPs nas colunas e NA nos dados faltantes, o resultado do sNMF e a tabela de coordenadas dos indivíduos.

# Matriz de genótipos filtrada: indivíduos nas linhas, SNPs nas colunas, NA nos dados faltantes.
genotipes_t <- readRDS(file.path(dir_roteiro1, "genotipes_t.rds"))

dim(genotipes_t)

genotipes_t[1:6, 1:5]

# Projeto do sNMF, com todas as rodadas.
project.snmf <- load.snmfProject(file.path(dir_roteiro1, "Ken_calcarata_genotypes.snmfProject"))

# O mesmo K e a mesma repetição escolhidos no roteiro 1.
bestK <- 6

bestrun <- which.min(cross.entropy(project.snmf, K = bestK))

bestrun

# Coordenadas, na ordem das linhas da matriz de genótipos.
kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(genotipes_t), kentropyx_RAD_coor$Sample_ID_full), ]

# Tem que dar TRUE.
all(kentropyx_RAD_coor$Sample_ID_full == rownames(genotipes_t))

#' # Preencher os dados faltantes: imputação de dados {#preencher-os-dados-faltantes}
#'
#' A RDA e o LFMM não aceitam dados faltantes, então é preciso preencher (imputar) as células vazias da matriz (indivíduos sem informação para determinado SNP). A saída mais simples seria dar a cada célula vazia o genótipo mais comum daquele SNP na espécie inteira. Alternativamente, e de forma possivelmente mais sofisticada, aqui usamos o que o sNMF inferiu, ou seja, o genótipo mais provável dadas as proporções de ancestralidade daquele indivíduo. Assim um indivíduo do grupo da Mata Atlântica recebe o genótipo típico da Mata Atlântica, e não o da Amazônia.

# O LEA grava a matriz imputada ao lado do arquivo de entrada. Para ela ficar na pasta deste roteiro, copiamos o arquivo .lfmm para cá.
arquivo_lfmm <- file.path(out_dir, "Ken_calcarata_genotypes.lfmm")

file.copy(file.path(dir_roteiro1, "Ken_calcarata_genotypes.lfmm"), arquivo_lfmm, overwrite = TRUE)

#+ results='hide'
# method = "mode" dá a cada célula vazia o genótipo mais provável segundo o modelo do sNMF.
impute(project.snmf, arquivo_lfmm, method = "mode", K = bestK, run = bestrun)

# Ler a matriz imputada e devolver os nomes das linhas e das colunas.
genotipes_imp <- read.lfmm(file.path(out_dir, "Ken_calcarata_genotypes.lfmm_imputed.lfmm"))

rownames(genotipes_imp) <- rownames(genotipes_t)

colnames(genotipes_imp) <- colnames(genotipes_t)

# O mesmo canto da matriz antes (com NA) e depois da imputação.
genotipes_t[1:6, 1:8]

genotipes_imp[1:6, 1:8]

# Não pode sobrar nenhum 9, que é o código de dado faltante do LEA.
sum(genotipes_imp == 9)

#' Onde havia genótipo observado nada mudou; só as células com NA receberam um valor. Como o filtro do roteiro 1 deixou no máximo 20% de dados faltantes por SNP, a maior parte da matriz continua sendo dado observado.
#'
#' Os valores imputados dependem da rodada do sNMF. Se você rodar o roteiro 1 de novo, com outro número de repetições ou em outro computador, alguns genótipos imputados mudam, e com eles mudam um pouco os números daqui em diante: quantos SNPs passam nos filtros e quantos são apontados como candidatos. Em geral, o padrão não muda se os dados forem robustos.
#'
#' # Das amostras às populações
#'
#' Cada população (localidade) é o conjunto dos indivíduos de uma mesma célula do raster climático (coluna `loc_id`). Essa grade de células é a mesma dos rasters de clima que aparecem mais adiante neste roteiro. Para cada população (localidade) calculamos a frequência do alelo alternativo em cada SNP.

loc_id <- kentropyx_RAD_coor$loc_id

# Número de populações (localidades).
length(unique(loc_id))

# Quantas populações têm 1, 2, 3 ou 4 indivíduos.
table(table(loc_id))

# rowsum() soma os genótipos dos indivíduos de cada população.
soma_pop <- rowsum(genotipes_imp, group = loc_id)

# Número de indivíduos de cada população, na ordem das linhas de soma_pop.
n_ind_pop <- table(loc_id)[rownames(soma_pop)]

# Cada indivíduo tem duas cópias do genoma. Dividindo a soma por 2 vezes o número de indivíduos, temos a frequência do alelo, de 0 a 1.
AllFreq <- soma_pop / (2 * as.vector(n_ind_pop))

AllFreq[1:6, 1:6]

dim(AllFreq)

#' A tabela agora tem uma linha por população (localidade) e os valores são frequências: 0 quer dizer que ninguém ali tem o alelo, 1 que todos têm as duas cópias. Muitas populações (localidades) têm um indivíduo só, e nelas a frequência só pode ser 0, 0,5 ou 1. É uma estimativa grosseira, e é uma limitação real, porém comum deste tipo de conjunto de dados.
#'
#' ## Filtro de frequência entre populações
#'
#' Um alelo quase ausente ou quase fixado em todas as populações (localidades) não tem variação que possa ser associada ao ambiente. Tiramos os SNPs cuja frequência média entre populações (localidades) é de até 0,05 ou de pelo menos 0,95 (similar ao que foi feito com o MAF).

freq_mean <- colMeans(AllFreq)

#+ fig.width=6, fig.height=4
hist(freq_mean, breaks = 50, col = "grey60", border = "white", xlab = "Frequência média do alelo entre populações", ylab = "Número de SNPs", main = "Frequência alélica média")

abline(v = c(0.05, 0.95), col = "red", lty = 2)

#' A maioria dos SNPs tem o alelo alternativo em baixa frequência (barras à esquerda). As linhas vermelhas marcam os dois limites: sai o que está à esquerda da primeira e à direita da segunda.

# round() evita que diferenças de arredondamento na décima casa decimal decidam o destino de um SNP que está exatamente em 0,05.
manter <- round(freq_mean, 10) > 0.05 & round(freq_mean, 10) < 0.95

AllFreq <- AllFreq[, manter]

dim(AllFreq)

# Os três tamanhos da tabela de SNPs ao longo do caminho.
data.frame(etapa = c("Matriz do VCFtools", "Até 20% de dados faltantes por SNP (roteiro 1)", "Frequência média entre populações de 0,05 a 0,95"), SNPs = c(33409, ncol(genotipes_t), ncol(AllFreq)))

#' Ficamos com `r nrow(AllFreq)` populações (localidades) e `r format(ncol(AllFreq), big.mark = ".", decimal.mark = ",")` SNPs. O artigo chegou a 30.589 por este mesmo caminho. O número pode diferir em algumas unidades porque a imputação depende da rodada do sNMF.

# Coordenadas das populações: a média das coordenadas dos indivíduos de cada uma, em metros (long, lat) e em graus (long_wgs, lat_wgs).
Coordinates <- aggregate(kentropyx_RAD_coor[, c("long", "lat", "long_wgs", "lat_wgs")], by = list(loc_id = loc_id), FUN = mean)

# Colocar na ordem das linhas da tabela de frequências.
Coordinates <- Coordinates[match(rownames(AllFreq), Coordinates$loc_id), ]

# Tem que dar TRUE.
all(Coordinates$loc_id == rownames(AllFreq))

head(Coordinates)

#' # O clima
#'
#' Um raster é um mapa em forma de grade: a área é dividida em células do mesmo tamanho e cada célula guarda um número, que aqui é o valor de uma variável climática naquele lugar (ou basicamente um arquivo de figura com valores que representam a variável de interesse). Um arquivo pode ter várias camadas, uma por variável.
#'
#' Os dados vêm do CHELSA ([Karger et al. 2017](https://doi.org/10.1038/sdata.2017.122)), que traz médias de clima para o mundo todo em células de cerca de 1 km, e do qual saem as 19 variáveis bioclimáticas: resumos anuais de temperatura e de chuva (médias, extremos, sazonalidade). A alternativa mais usada é o WorldClim ([Fick & Hijmans 2017](https://doi.org/10.1002/joc.5086)), com as mesmas 19 variáveis.
#'
#' Para o estudo, os rasters foram recortados para a área de ocorrência da espécie, passados para a projeção de Behrmann e agregados em células de cerca de 16,7 km de lado. A projeção de Behrmann é de área igual: todas as células cobrem a mesma área no terreno, o que não acontece com uma grade em graus. As coordenadas ficam em metros ao invés de graus, e o desenho do mapa parece um pouco esticado ou comprimido para quem está acostumado com mapas em graus: os continentes ficam mais largos perto do equador e mais achatados longe dele. Como vimos acima, é esta a grade que definiu as populações (localidades), e cada `loc_id` é o número de uma célula deste raster. O arquivo pronto fica em `dados/clima/`.
#'
#' ::: {.alternativa}
#' **Alternativa.** Como baixar os rasters do CHELSA ou do WorldClim, recortar, mudar a projeção e a resolução, para montar este arquivo com os seus dados: [preparar os rasters de clima](alt_rasters_clima.html).
#' :::

clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

clima

names(clima)

# Os contornos dos países, na mesma projeção do raster, para os mapas.
paises <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

paises <- st_transform(paises, crs(clima))

#+ fig.width=7.5, fig.height=5.5
# Conferir: uma variável no mapa, com as populações por cima. As coordenadas estão em metros, como o raster.
plot(clima[["bio_5"]], axes = FALSE, main = "bio_5: temperatura máxima do mês mais quente (°C)")

plot(st_geometry(paises), border = "grey30", add = TRUE)

points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 1.1)

#' Para as próximas análises, extraímos o valor de cada variável climática no ponto de cada população (localidade). Os rasters inteiros continuam importantes, porque é com eles que mais adiante projetamos os resultados no espaço, inclusive para áreas sem dados genômicos.

# Valor de cada variável em cada população. extract() lê o raster nos pontos dados.
# Os pontos das populações, na mesma projeção do raster (coordenadas em metros).
pontos <- vect(Coordinates, geom = c("long", "lat"), crs = crs(clima))

Env_bruto <- extract(clima, pontos, ID = FALSE)

rownames(Env_bruto) <- Coordinates$loc_id

head(round(Env_bruto[, 1:8], 2))

# Não pode haver população sem valor de clima.
sum(is.na(Env_bruto))

#' ## Quais variáveis usar
#'
#' Não é recomendável usar todas as 19 variáveis bioclimáticas, já que várias medem quase a mesma coisa, e variáveis muito correlacionadas entre si deixam o modelo instável. A escolha tem uma parte biológica e uma parte estatística.
#'
#' Começando pela parte biológica, no nosso estudo escolhemos extremos e sazonalidade climática em vez de médias anuais, porque são os extremos que mais se associam a extinções locais sob mudança do clima ([Román-Palacios & Wiens 2020](https://doi.org/10.1073/pnas.1913007117)). Por isso a temperatura média anual (bio_1) e a precipitação anual (bio_12) ficam de fora desde o início. Também só interessam variáveis que mudam de fato entre as populações (localidades), já que uma variável quase igual em todas elas não tem como explicar diferenças genéticas (um adendo: a ausência de variação no gradiente ambiental atual não quer dizer que não possa haver variação genética associada ao clima derivada de climas passados). Partimos de nove variáveis bioclimáticas candidatas:
#'
#' | Variável | O que mede |
#' |---|---|
#' | bio_3 | isotermalidade (variação diária em relação à anual) |
#' | bio_4 | sazonalidade da temperatura |
#' | bio_5 | temperatura máxima do mês mais quente |
#' | bio_9 | temperatura média do trimestre mais seco |
#' | bio_10 | temperatura média do trimestre mais quente |
#' | bio_14 | precipitação do mês mais seco |
#' | bio_15 | sazonalidade da precipitação |
#' | bio_17 | precipitação do trimestre mais seco |
#' | bio_18 | precipitação do trimestre mais quente |

candidatas <- paste0("bio_", c(3, 4, 5, 9, 10, 14, 15, 17, 18))

# O quanto cada candidata varia entre as populações: mínimo, mediana e máximo.
round(apply(Env_bruto[, candidatas], 2, quantile, probs = c(0, 0.5, 1)), 1)

# Correlação entre as candidatas, nas populações.
round(cor(Env_bruto[, candidatas]), 2)

#' Várias candidatas são muito correlacionadas (valores perto de 1 ou de -1), como as duas de temperatura média e as duas de precipitação da estação seca. É aí que entra a parte estatística da seleção de variáveis com o fator de inflação da variância (VIF). O VIF de uma variável sai de uma regressão em que ela é prevista por todas as outras: VIF = 1 / (1 - R²). Se as outras a preveem bem, o R² é alto e o VIF dispara. O padrão é aceitar valores abaixo de 5.

# Função que calcula o VIF de cada coluna de uma tabela.
calcular_vif <- function(tabela) {
  vif <- rep(NA, ncol(tabela))
  names(vif) <- colnames(tabela)
  for (v in colnames(tabela)) {
    # Regressão da variável v contra todas as outras.
    modelo <- lm(tabela[, v] ~ ., data = tabela[, setdiff(colnames(tabela), v), drop = FALSE])
    vif[v] <- 1 / (1 - summary(modelo)$r.squared)
  }
  vif
}

# VIF das nove candidatas juntas.
round(calcular_vif(Env_bruto[, candidatas]), 1)

#' Com as nove juntas, várias passam muito de 5. A saída é tirar uma variável de cada vez, sempre a de maior VIF, e recalcular, até todas ficarem abaixo do limite.

restantes <- candidatas

while (max(calcular_vif(Env_bruto[, restantes])) >= 5) {
  vif_atual <- calcular_vif(Env_bruto[, restantes])
  cat("Sai ", names(which.max(vif_atual)), ", com VIF de ", round(max(vif_atual), 1), "\n", sep = "")
  restantes <- setdiff(restantes, names(which.max(vif_atual)))
}

# As que sobraram, e o VIF de cada uma.
restantes

round(calcular_vif(Env_bruto[, restantes]), 1)

#' Sobram `r length(restantes)` variáveis sem problema de colinearidade. O VIF indica quais variáveis não deveriam ficar juntas no modelo, mas o recomendável é que a escolha final seja mais biológica, de acordo com o sistema de estudo.
#'
#' No artigo, a escolha seguiu três critérios adicionais. Ter pelo menos duas variáveis de temperatura e duas de precipitação. Deixar de fora as médias e os totais anuais, que escondem a variabilidade ao longo do ano. E selecionar extremos e sazonalidade, que são o que imaginamos que mais limita populações de lagartos, mas isso muito provavelmente também é verdade para vários outros organismos. Ao final mantivemos quatro variáveis: sazonalidade da temperatura (bio_4), temperatura máxima do mês mais quente (bio_5), sazonalidade da precipitação (bio_15) e precipitação do trimestre mais quente (bio_18). As quatro estão entre as que passaram no VIF, e é com elas que seguimos o tutorial. Com 35 populações (localidades), um modelo com poucas variáveis também é mais robusto estatisticamente do que um com muitas (muitas variáveis e poucos registros de distribuição geográfica podem inflar as estimativas). Antes de planejar um estudo de associação genoma-ambiente, tenha em mente que além dos dados genômicos de qualidade, a unidade fundamental das análises é o número de localidades distintas disponíveis ao longo de um gradiente ambiental bem representado.

selected_bio_var <- c("bio_4", "bio_5", "bio_15", "bio_18")

# VIF das quatro escolhidas.
round(calcular_vif(Env_bruto[, selected_bio_var]), 2)

#+ fig.width=9, fig.height=7.5
# As quatro variáveis no mapa, com as populações.
plot(clima[[selected_bio_var]], axes = FALSE, fun = function() {
  plot(st_geometry(paises), border = "grey30", add = TRUE)
  points(Coordinates$long, Coordinates$lat, pch = 21, bg = "white", cex = 0.8)
})

#' Cada painel é uma variável e os pontos brancos são as populações (localidades). O que interessa é que as populações (localidades) estejam espalhadas ao longo do gradiente de cada variável, e não amontoadas numa ponta só.

#+ fig.width=9, fig.height=3
# A distribuição de cada variável nas populações.
par(mfrow = c(1, 4), mar = c(4.5, 4, 2, 1))

for (v in selected_bio_var) {
  hist(Env_bruto[, v], col = "grey60", border = "white", main = v, xlab = "Valor na população", ylab = "Número de populações")
}

par(mfrow = c(1, 1), mar = c(5, 4, 4, 2) + 0.1)

#' As variáveis estão em unidades diferentes (graus Celsius, milímetros, índices). Antes da análise, colocamos todas na mesma escala: média 0 e desvio padrão 1.

Env <- scale(Env_bruto[, selected_bio_var], center = TRUE, scale = TRUE)

# Guardar a média e o desvio de cada variável: serão necessários para aplicar a mesma escala a outros mapas de clima, no próximo roteiro.
center_env <- attr(Env, "scaled:center")

scale_env <- attr(Env, "scaled:scale")

Env <- as.data.frame(Env)

head(round(Env, 2))

#' # A estrutura neutra como covariável
#'
#' Para a RDA, a estrutura neutra é resumida pelos primeiros eixos de uma PCA da tabela de frequências. No vegan, uma `rda()` sem variáveis explicativas é uma PCA.

pca <- rda(AllFreq, scale = TRUE)

#+ fig.width=6, fig.height=4
screeplot(pca, type = "barplot", npcs = 10, main = "PCA das frequências alélicas")

# Proporção da variação em cada um dos dez primeiros eixos.
round(summary(pca)$cont$importance[, 1:10], 3)

#' Seguindo o artigo, usamos os três primeiros eixos, que juntos guardam `r round(100 * summary(pca)$cont$importance[3, 3])`% da variação das frequências.

# Posição de cada população nos três primeiros eixos.
PCs <- scores(pca, choices = 1:3, display = "sites", scaling = 0)

# Uma tabela só, com tudo o que entra nos modelos: coordenadas, eixos da PCA e clima.
Variables <- data.frame(Coordinates, PCs, Env)

head(Variables)

#' # RDA
#'
#' A análise de redundância tem duas etapas. Na primeira, cada SNP entra em uma regressão múltipla em que a frequência do alelo é explicada pelas variáveis climáticas. Na segunda etapa, uma PCA resume os valores previstos por essas regressões para todos os SNPs em poucos eixos (RDA1, RDA2...). Cada eixo é uma combinação das variáveis climáticas, e há no máximo tantos eixos quantas forem as variáveis. A RDA assim consegue detectar grupos de SNPs que respondem juntos ao clima, mesmo que o sinal de cada um seja fraco ([Forester et al. 2018](https://doi.org/10.1111/mec.14584); [Capblancq & Forester 2021](https://doi.org/10.1111/2041-210X.13722)).
#'
#' Na RDA parcial, a variação que as covariáveis explicam é retirada antes do primeiro passo, como indicado pelo termo `Condition()` na fórmula. No nosso caso, as covariáveis são os três eixos da PCA, que representam a estrutura neutra. Outras escolhas são possíveis, como usar as coordenadas geográficas ou os coeficientes de ancestralidade do sNMF.
#'
#' ## O que o clima explica sozinho
#'
#' Este passo não foi aplicado no nosso trabalho, mas existe a possibilidade de perguntar quais variáveis o próprio modelo escolheria por meio de uma seleção de modelos. Poderíamos, inclusive, adicionar todas as variáveis não altamente correlacionadas entre si, se não tivéssemos uma explicação biológica pré-definida para a seleção destas. A seleção passo a passo começa de um modelo vazio e acrescenta uma variável de cada vez, enquanto a nova variável melhorar o modelo de forma significativa.

# Modelo vazio (sem nenhuma variável) e modelo cheio (com as quatro), sem descontar a estrutura neutra.
RDA0 <- rda(AllFreq ~ 1, data = Variables)

RDAfull <- rda(as.formula(paste("AllFreq ~", paste(selected_bio_var, collapse = " + "))), data = Variables)

# O teste de cada variável é feito por permutação, que envolve sorteio. A semente fixa o sorteio, para o resultado ser o mesmo a cada rodada.
set.seed(123)

# Seleção passo a passo: uma variável só entra se o valor de p for menor que 0,01.
mod <- ordiR2step(RDA0, RDAfull, Pin = 0.01, R2permutations = 1000, R2scope = TRUE, trace = FALSE)

mod$anova

#' A tabela lista as variáveis que entraram, na ordem, e o R² ajustado acumulado. A última linha é o modelo com as quatro. Com esse limite rigoroso, nem todas entram, e uma variável com valor de p perto do limite pode entrar em uma rodada e ficar de fora em outra.
#'
#' É preciso cuidado ao ler o resultado. Ele usa todos os SNPs, e a grande maioria deles é neutra. O que ele mostra é qual variável acompanha melhor a variação genética geral, que sabemos ser dominada pela estrutura das populações (localidades). Esse teste também não diz que só essa variável importa para a adaptação. Por isso a escolha das quatro, feita por critério biológico, continua valendo, e o modelo final usa todas.
#'
#' Outra pergunta que podemos responder antes de realizar as análises dessa associação genoma-ambiente é o quanto da variação genética se deve ao clima, à estrutura neutra e à geografia. A partição da variância pode ser inferida ajustando quatro modelos, um com tudo e um para cada componente, descontados os outros dois.

termos_clima <- paste(selected_bio_var, collapse = " + ")

# Modelo completo: clima, estrutura neutra (eixos da PCA) e geografia (coordenadas).
pRDAfull <- rda(as.formula(paste("AllFreq ~", termos_clima, "+ PC1 + PC2 + PC3 + long + lat")), data = Variables)

# Só o clima, descontadas a estrutura e a geografia.
pRDAclim <- rda(as.formula(paste("AllFreq ~", termos_clima, "+ Condition(PC1 + PC2 + PC3 + long + lat)")), data = Variables)

# Só a estrutura neutra, descontados o clima e a geografia.
pRDAstruct <- rda(as.formula(paste("AllFreq ~ PC1 + PC2 + PC3 + Condition(", termos_clima, "+ long + lat)")), data = Variables)

# Só a geografia, descontados o clima e a estrutura.
pRDAgeog <- rda(as.formula(paste("AllFreq ~ long + lat + Condition(", termos_clima, "+ PC1 + PC2 + PC3)")), data = Variables)

particao <- data.frame(modelo = c("Completo", "Só clima", "Só estrutura neutra", "Só geografia"), R2_ajustado = c(RsquareAdj(pRDAfull)$adj.r.squared, RsquareAdj(pRDAclim)$adj.r.squared, RsquareAdj(pRDAstruct)$adj.r.squared, RsquareAdj(pRDAgeog)$adj.r.squared))

particao$R2_ajustado <- round(particao$R2_ajustado, 3)

particao

#' O modelo completo explica cerca de `r round(100 * particao$R2_ajustado[1])`% da variação genética. A parte exclusiva da estrutura neutra é de longe a maior, e as partes exclusivas do clima e da geografia são pequenas. A soma das três partes exclusivas fica bem abaixo do total. Isso faz sentido, já que a variação que dois ou três componentes explicam ao mesmo tempo deve ser mais importante, porque clima, geografia e estrutura genética andam juntos no espaço. É exatamente por isso que a busca por SNPs associados ao clima precisa descontar a estrutura neutra e, dependendo, o isolamento por distância.
#'
#' ## O modelo final
#'
#' Agora ajustamos a RDA parcial que usamos para procurar os SNPs candidatos, com as quatro variáveis climáticas e descontando a estrutura neutra.

# Fórmula do modelo: frequências explicadas pelas variáveis climáticas, descontados os três eixos da PCA.
formula_rda <- as.formula(paste("AllFreq ~", paste(selected_bio_var, collapse = " + "), "+ Condition(PC1 + PC2 + PC3)"))

formula_rda

RDA_env <- rda(formula_rda, data = Variables)

RDA_env

# Quanto da variação genética o clima explica, já descontando a estrutura neutra.
RsquareAdj(RDA_env)

#' O R² ajustado é pequeno como o esperado, já que a maior parte do genoma não tem relação com o clima, e só uma fração pequena dos SNPs deve estar sob seleção.

# Para comparar: o modelo cheio ajustado acima, sem descontar a estrutura neutra.
RsquareAdj(RDAfull)

#' Sem o desconto, o clima parece explicar bem mais. A diferença entre os dois valores é a variação genética que acompanha o clima e a estrutura neutra ao mesmo tempo, e que não dá para atribuir a um dos dois.
#'
#' O critério para escolher quantos eixos da RDA usar na busca pelos candidatos foi ficar com o menor número de eixos que, juntos, explicam pelo menos 80% da variação associada ao clima. Uma alternativa seria usar um teste de significância dos eixos.

#+ fig.width=6, fig.height=4
screeplot(RDA_env, main = "Eixos da RDA")

# Proporção da variação explicada pelo clima que cabe a cada eixo.
importancia <- summary(RDA_env)$concont$importance

round(importancia, 3)

# Número de eixos necessários para somar pelo menos 80% (terceira linha da tabela: proporção acumulada).
K_rda <- which(importancia[3, ] >= 0.8)[1]

K_rda

#' ## SNPs candidatos pela RDA
#'
#' Cada SNP tem uma posição nos eixos da RDA, que mede o quanto ele contribui para a relação com o clima. A maioria fica perto do centro. Os candidatos são os que ficam longe do centro, e essa distância é medida pela distância de Mahalanobis. A função abaixo é a `rdadapt` de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722), que calcula a distância de Mahalanobis e, a partir da correção pelo fator de inflação genômica, estima os valores de p.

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

rdadapt_env <- rdadapt(RDA_env, K_rda)

# Fator de inflação genômica.
round(rdadapt_env$gif, 2)

head(rdadapt_env$resultado)

#+ fig.width=6, fig.height=4
hist(rdadapt_env$resultado$p.values, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "RDA: distribuição dos valores de p")

#' Este histograma é o controle de qualidade do teste. Se a maioria dos SNPs não tem relação com o clima, os valores de p deles se espalham por igual entre 0 e 1 (barras da mesma altura), e os SNPs associados aparecem como um pico junto do zero. Um histograma muito torto indicaria que a estrutura neutra não foi bem descontada. Ainda assim, como são dezenas de milhares de testes, os valores de p precisam ser corrigidos, como, por exemplo, com a correção de Bonferroni, que divide o limite de significância pelo número de testes.

# São dezenas de milhares de testes. Com a correção de Bonferroni, o limite de 0,01 é dividido pelo número de SNPs.
thres_env <- 0.01 / nrow(rdadapt_env$resultado)

thres_env

# Nomes dos SNPs abaixo do limite.
outliers_RDA <- colnames(AllFreq)[rdadapt_env$resultado$p.values < thres_env]

length(outliers_RDA)

head(outliers_RDA)

#+ fig.width=9, fig.height=4
# Gráfico de Manhattan: um ponto por SNP, e quanto mais alto, menor o valor de p. Em laranja, os candidatos.
plot(-log10(rdadapt_env$resultado$p.values), pch = 19, cex = 0.4, col = ifelse(colnames(AllFreq) %in% outliers_RDA, "darkorange", "grey70"), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p)", main = "RDA: SNPs candidatos")

abline(h = -log10(thres_env), col = "red", lty = 2)

#' Num gráfico de Manhattan de um genoma com cromossomos, o eixo horizontal é a posição no genoma. Aqui os loci de RAD não têm posição conhecida, então a ordem é só a das colunas do arquivo de SNPs derivado do VCFtools. A linha vermelha é o limite de Bonferroni, e a RDA aponta `r length(outliers_RDA)` SNPs acima dela. Estes são os nossos SNPs candidatos a estarem sob adaptação ao clima. Abaixo vamos também produzir um biplot para entender a distribuição dos SNPs neutros e candidatos em relação às variáveis ambientais e aos eixos da RDA.

# Posição dos SNPs e das variáveis climáticas nos dois primeiros eixos da RDA.
TAB_loci <- as.data.frame(scores(RDA_env, choices = 1:2, display = "species", scaling = "none"))

TAB_loci$tipo <- ifelse(rownames(TAB_loci) %in% outliers_RDA, "Candidato", "Neutro")

TAB_var <- as.data.frame(scores(RDA_env, choices = 1:2, display = "bp"))

TAB_var

#+ fig.width=6.5, fig.height=5
# Os SNPs neutros são desenhados primeiro, para os candidatos ficarem por cima. As setas das variáveis são encurtadas para caber na nuvem de pontos.
escala_setas <- 0.9 * max(abs(TAB_loci[, 1:2])) / max(abs(TAB_var))

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_loci[TAB_loci$tipo == "Neutro", ], aes(x = RDA1, y = RDA2), colour = "grey85", size = 1) +
  geom_point(data = TAB_loci[TAB_loci$tipo == "Candidato", ], aes(x = RDA1, y = RDA2), colour = "darkorange", size = 1.8) +
  geom_segment(data = TAB_var * escala_setas, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var * escala_setas * 1.12, aes(x = RDA1, y = RDA2, label = rownames(TAB_var)), size = 4) +
  labs(x = "RDA 1", y = "RDA 2", title = "RDA: SNPs e variáveis climáticas", caption = "Cinza: SNPs neutros. Laranja: SNPs candidatos. Setas: variáveis climáticas.") +
  theme_classic()

#' Cada ponto é um SNP. As setas mostram a direção de cada variável climática: um SNP candidato que está na ponta de uma seta tem a frequência do alelo aumentando junto com aquela variável.
#'
#' # LFMM
#'
#' O LFMM ajusta um SNP de cada vez em um modelo em que a frequência do alelo depende de uma variável ambiental por vez e de *K* fatores latentes, que são variáveis não observadas que o próprio modelo estima e que absorvem a estrutura neutra. O número de fatores vem do roteiro 1: o *K* do sNMF.
#'
#' Como o método original da LFMM aceitava uma variável ambiental por vez, resumimos as quatro variáveis climáticas nos eixos de uma PCA e testamos cada SNP contra os três primeiros, um de cada vez, em análises separadas.
#'
#' ::: {.alternativa}
#' **Alternativa.** O que muda quando o LFMM testa cada variável climática diretamente, em vez dos eixos de uma PCA: [o LFMM com as variáveis originais](alt_lfmm.html).
#' :::

pred.pca <- rda(Env, scale = TRUE)

# Proporção da variação do clima em cada eixo.
round(summary(pred.pca)$cont$importance, 3)

# Quanto cada variável pesa em cada eixo.
round(scores(pred.pca, choices = 1:3, display = "species", scaling = 0), 2)

# Posição das populações nos três primeiros eixos do clima.
pred.PCs <- scores(pred.pca, choices = 1:3, display = "sites", scaling = 0)

head(round(pred.PCs, 2))

#' Uma conferência antes de seguir: quanto cada eixo do clima se confunde com a estrutura neutra? Para medir, fazemos uma regressão de cada eixo do clima contra os três eixos da PCA das frequências e olhamos o R².

r2_clima_estrutura <- rep(NA, 3)

names(r2_clima_estrutura) <- colnames(pred.PCs)

for (eixo in colnames(pred.PCs)) {
  r2_clima_estrutura[eixo] <- summary(lm(pred.PCs[, eixo] ~ Variables$PC1 + Variables$PC2 + Variables$PC3))$r.squared
}

round(r2_clima_estrutura, 2)

#' A estrutura neutra prevê `r round(100 * r2_clima_estrutura[1])`% do primeiro eixo do clima, `r round(100 * r2_clima_estrutura[2])`% do segundo e `r round(100 * r2_clima_estrutura[3])`% do terceiro. Onde esse valor é alto, clima e história das populações (localidades) variam juntos no espaço, e nenhum método consegue separar os dois por completo. Vale guardar esses números para ler os resultados do LFMM.
#'
#' Antes de rodar tudo, um exemplo com um eixo só.

# Ajustar o modelo: frequências dos SNPs contra o primeiro eixo do clima, com K = 6 fatores latentes.
mod_exemplo <- lfmm2(input = AllFreq, env = pred.PCs[, 1], K = bestK)

# Testar cada SNP. genomic.control = TRUE corrige os valores de p pelo fator de inflação genômica.
teste_exemplo <- lfmm2.test(object = mod_exemplo, input = AllFreq, env = pred.PCs[, 1], full = FALSE, genomic.control = TRUE)

# Fator de inflação genômica e os primeiros valores de p.
round(teste_exemplo$gif, 2)

head(as.vector(teste_exemplo$pvalues))

#+ fig.width=6, fig.height=4
hist(teste_exemplo$pvalues, breaks = 40, col = "grey60", border = "white", xlab = "Valor de p (corrigido)", ylab = "Número de SNPs", main = "LFMM, eixo 1 do clima: valores de p")

#' O histograma se lê como o da RDA: plano na maior parte, com um pico junto do zero.
#'
#' O número de fatores latentes muda o resultado. Seguindo o artigo, rodamos com *K* - 1, *K* e *K* + 1 e, para cada eixo do clima, ficamos com o valor que dá o fator de inflação genômica mais perto de 1.

Ks <- c(bestK - 1, bestK, bestK + 1)

# Tabela para guardar o fator de inflação de cada combinação de K e eixo do clima.
gif_lfmm <- matrix(NA, nrow = length(Ks), ncol = 3, dimnames = list(paste0("K", Ks), colnames(pred.PCs)))

# Lista para guardar os valores de p de cada combinação.
p_lfmm <- list()

for (k in Ks) {
  for (eixo in colnames(pred.PCs)) {
    modelo <- lfmm2(input = AllFreq, env = pred.PCs[, eixo], K = k)
    teste <- lfmm2.test(object = modelo, input = AllFreq, env = pred.PCs[, eixo], full = FALSE, genomic.control = TRUE)
    gif_lfmm[paste0("K", k), eixo] <- teste$gif
    p_lfmm[[paste0("K", k, "_", eixo)]] <- as.vector(teste$pvalues)
  }
}

round(gif_lfmm, 2)

# Para cada eixo do clima (cada coluna da tabela), o K cujo fator de inflação fica mais perto de 1.
K_por_eixo <- Ks[apply(abs(gif_lfmm - 1), 2, which.min)]

names(K_por_eixo) <- colnames(pred.PCs)

K_por_eixo

#' O fator de inflação genômica compara os resultados do teste com o que se esperaria se nenhum SNP tivesse relação com o clima. Perto de 1, os testes estão bem calibrados: os fatores latentes absorveram a estrutura neutra. Acima de 1, há mais SNPs com sinal do que o acaso explica, o que quase sempre é estrutura neutra que sobrou. O `lfmm2.test()` já corrige os valores de p por esse fator, de modo que o resultado final não fica inflado. No primeiro eixo do clima o fator fica bem acima de 1 com qualquer *K*. É o eixo que mais se confunde com a estrutura neutra, como a conferência acima mostrou, e separar os dois é difícil. A correção compensa, mas com um custo: nesse eixo o teste fica mais conservador, e parte dos SNPs com sinal verdadeiro pode deixar de aparecer.
#'
#' ## SNPs candidatos pelo LFMM
#'
#' Com os valores de p de cada eixo do clima, aplicamos o mesmo limite usado na RDA para definir os candidatos do LFMM.

# Mesmo limite da RDA: 0,01 dividido pelo número de SNPs.
thres_lfmm <- 0.01 / ncol(AllFreq)

# Valores de p de cada eixo do clima, com o K escolhido para ele: uma coluna por eixo.
p_escolhido <- matrix(NA, nrow = ncol(AllFreq), ncol = 3, dimnames = list(colnames(AllFreq), colnames(pred.PCs)))

for (eixo in colnames(pred.PCs)) {
  p_escolhido[, eixo] <- p_lfmm[[paste0("K", K_por_eixo[eixo], "_", eixo)]]
}

head(signif(p_escolhido, 2))

# Candidatos em cada eixo: os SNPs com valor de p abaixo do limite.
cand_lfmm_eixos <- list()

for (eixo in colnames(pred.PCs)) {
  cand_lfmm_eixos[[eixo]] <- rownames(p_escolhido)[p_escolhido[, eixo] < thres_lfmm]
}

# Quantos em cada eixo.
sapply(cand_lfmm_eixos, length)

# Um SNP é candidato do LFMM se foi apontado em pelo menos um dos três eixos.
cand_lfmm <- unique(unlist(cand_lfmm_eixos))

length(cand_lfmm)

#+ fig.width=9, fig.height=4
# Gráfico de Manhattan do LFMM: para cada SNP, o menor valor de p entre os três eixos.
p_minimo <- apply(p_escolhido, 1, min)

plot(-log10(p_minimo), pch = 19, cex = 0.4, col = ifelse(colnames(AllFreq) %in% cand_lfmm, "steelblue3", "grey70"), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p)", main = "LFMM: SNPs candidatos")

abline(h = -log10(thres_lfmm), col = "red", lty = 2)

#' # Os candidatos dos dois métodos
#'
#' No artigo, só os SNPs recuperados pelas duas análises foram considerados candidatos à adaptação ao clima. Aqui comparamos também as outras combinações, que são os SNPs apontados só pela RDA, só pelo LFMM e por pelo menos um dos dois métodos.

# SNPs apontados pelos dois métodos.
cand_snp_lfmm_rda <- intersect(outliers_RDA, cand_lfmm)

# Quantos SNPs cada método apontou, quantos os dois apontaram e quantos pelo menos um apontou.
data.frame(conjunto = c("Só RDA", "Só LFMM", "RDA e LFMM", "RDA ou LFMM"), SNPs = c(length(setdiff(outliers_RDA, cand_lfmm)), length(setdiff(cand_lfmm, outliers_RDA)), length(cand_snp_lfmm_rda), length(union(outliers_RDA, cand_lfmm))))

cand_snp_lfmm_rda

# Classificar cada SNP: apontado só pela RDA, só pelo LFMM, pelos dois ou por nenhum.
categoria <- rep("Nenhum", ncol(AllFreq))

names(categoria) <- colnames(AllFreq)

categoria[outliers_RDA] <- "Só RDA"

categoria[cand_lfmm] <- "Só LFMM"

categoria[cand_snp_lfmm_rda] <- "RDA e LFMM"

table(categoria)

cores_categoria <- c("Nenhum" = "grey82", "Só RDA" = "darkorange", "Só LFMM" = "steelblue3", "RDA e LFMM" = "red3")

#+ fig.width=9, fig.height=4.2
# O gráfico de Manhattan da RDA de novo, agora com a cor mostrando quem apontou cada SNP.
# O limite do eixo vertical fica um pouco acima do maior valor, para a legenda não cobrir nenhum ponto.
logp_rda <- -log10(rdadapt_env$resultado$p.values)

plot(logp_rda, pch = 19, cex = ifelse(categoria == "Nenhum", 0.4, 0.8), col = cores_categoria[categoria], ylim = c(0, max(logp_rda) * 1.2), xlab = "SNP (na ordem das colunas da tabela)", ylab = "-log10(p) na RDA", main = "SNPs candidatos por método")

abline(h = -log10(thres_env), col = "red", lty = 2)

legend("top", legend = names(cores_categoria)[-1], col = cores_categoria[-1], pch = 19, bty = "n", cex = 0.85, horiz = TRUE)

#' Os pontos azuis abaixo da linha são SNPs que só o LFMM apontou: na RDA eles não passam do limite. Os vermelhos são os que os dois métodos apontaram.

# O mesmo no espaço da RDA.
TAB_loci$categoria <- categoria[rownames(TAB_loci)]

#+ fig.width=7.5, fig.height=5
ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey80") +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Nenhum", ], aes(x = RDA1, y = RDA2), colour = "grey85", size = 1) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Só LFMM", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.6) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "Só RDA", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.8) +
  geom_point(data = TAB_loci[TAB_loci$categoria == "RDA e LFMM", ], aes(x = RDA1, y = RDA2, colour = categoria), size = 1.8) +
  scale_colour_manual(values = cores_categoria, name = "Apontado por") +
  geom_segment(data = TAB_var * escala_setas, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), arrow = arrow(length = unit(0.02, "npc")), linewidth = 0.6) +
  geom_text(data = TAB_var * escala_setas * 1.12, aes(x = RDA1, y = RDA2, label = rownames(TAB_var)), size = 4) +
  labs(x = "RDA 1", y = "RDA 2", title = "SNPs candidatos no espaço da RDA") +
  theme_classic()

#' Os candidatos da RDA ficam, por construção, na borda da nuvem, em várias direções. Os do LFMM se concentram ao longo do segundo eixo, em dois grupos, e muitos ficam dentro da nuvem (SNPs que o LFMM destaca e a RDA não). Os comuns aos dois métodos são os que estão nas pontas desse segundo eixo.
#'
#' A RDA apontou `r length(outliers_RDA)` SNPs, o LFMM `r length(cand_lfmm)`, e `r length(cand_snp_lfmm_rda)` aparecem nos dois. No artigo os números foram 82, 860 e 25. As diferenças têm duas origens: a imputação depende da rodada do sNMF, o que muda um pouco a tabela de frequências, e o artigo usou a implementação do LFMM do pacote lfmm, enquanto aqui usamos a do LEA (`lfmm2`), que é o mesmo método. Os dois métodos (RDA e LFMM) concordam pouco, o que é comum já que eles têm pressupostos diferentes e tipos de limitações diferentes. Ficar com a interseção é a escolha conservadora, que troca sensibilidade por menos falsos positivos.
#'
#' # Como é um SNP candidato no mapa
#'
#' Os valores de p não são muito informativos sozinhos. Para ver o padrão de variação genética adaptativa potencial, a partir de alguns SNPs da interseção podemos desenhar a frequência do alelo em cada população (localidade).

# Valor de p da RDA de cada SNP, com o nome do SNP.
p_rda <- rdadapt_env$resultado$p.values

names(p_rda) <- colnames(AllFreq)

# Os quatro SNPs da interseção com o menor valor de p.
exemplos <- head(names(sort(p_rda[cand_snp_lfmm_rda])), 4)

exemplos

# Frequência desses SNPs nas primeiras populações.
round(AllFreq[1:6, exemplos], 2)

# Tabela comprida, com uma linha por população e por SNP, que é o formato que o ggplot pede.
freq_exemplos <- data.frame()

for (snp in exemplos) {
  freq_exemplos <- rbind(freq_exemplos, data.frame(Coordinates[, c("long_wgs", "lat_wgs")], SNP = snp, frequencia = AllFreq[, snp]))
}

head(freq_exemplos)

# Contornos dos países em graus, para este mapa.
paises_graus <- st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE)

#+ fig.width=9, fig.height=7.5
ggplot() +
  geom_sf(data = paises_graus, fill = "grey96", colour = "grey40", linewidth = 0.2) +
  geom_point(data = freq_exemplos, aes(x = long_wgs, y = lat_wgs, fill = frequencia), shape = 21, size = 3, colour = "grey20") +
  scale_fill_viridis_c(name = "Frequência\ndo alelo", limits = c(0, 1)) +
  facet_wrap(~SNP) +
  coord_sf(xlim = c(-67, -34), ylim = c(-17.5, 7), expand = FALSE) +
  labs(x = NULL, y = NULL, title = "Frequência de quatro SNPs candidatos em cada população") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5))

#' Cada painel representa um SNP e cada ponto representa uma população (localidade). A cor é a frequência do alelo, em amarelo onde todos os indivíduos carregam o alelo e em roxo onde ninguém o carrega. Em cada um desses SNPs o alelo pode ser comum em uma parte da distribuição e raro ou ausente no resto. Compare esses mapas com os das variáveis climáticas, mais acima, e com o mapa de ancestralidade do roteiro 1. Quando o padrão de um SNP lembra o de um grupo genético, temos a indicação de que clima e história são difíceis de separar, mesmo depois da correção pela estrutura neutra. Por isso esses SNPs são chamados de candidatos, já que a associação com o clima é apenas um indício de adaptação.
#'
#' # O que foi gravado e o que vem depois
#'
#' Para terminar, gravamos o que o próximo roteiro vai usar.

# Tudo o que o próximo roteiro precisa, num arquivo só: frequências, coordenadas, clima, escalas e as listas de candidatos.
saveRDS(list(AllFreq = AllFreq, Coordinates = Coordinates, Env = Env, center_env = center_env, scale_env = scale_env, selected_bio_var = selected_bio_var, outliers_RDA = outliers_RDA, cand_lfmm = cand_lfmm, cand_snp_lfmm_rda = cand_snp_lfmm_rda), file.path(out_dir, "resultados_GEA.rds"))

cat("Salvo em: ", file.path(out_dir, "resultados_GEA.rds"), "\n", sep = "")

# A lista dos candidatos também em tabela, para abrir fora do R.
write.csv(data.frame(SNP = union(outliers_RDA, cand_lfmm), RDA = union(outliers_RDA, cand_lfmm) %in% outliers_RDA, LFMM = union(outliers_RDA, cand_lfmm) %in% cand_lfmm), file.path(out_dir, "SNPs_candidatos.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "SNPs_candidatos.csv"), "\n", sep = "")

#' O próximo roteiro usa os SNPs candidatos para descrever a variação genética associada ao clima. Refazemos a RDA só com eles, agrupamos as populações (localidades) em genótipos adaptados a climas diferentes e projetamos esse resultado espacialmente.
#'
#' ::: {.alternativa}
#' **Alternativa.** Em que região do genoma está cada SNP candidato, e se ela fica perto de algum gene conhecido: [procurar os candidatos em genomas de referência](alt_blast_candidatos.html).
#' :::
