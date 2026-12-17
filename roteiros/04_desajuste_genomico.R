#' ---
#' title: "4. Desajuste genômico sob o clima futuro"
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
#' Até o [roteiro 3](03_genotipos_adaptados_ao_clima.html), tudo foi descrito com o clima de hoje: quais SNPs acompanham o clima, e que composição desses SNPs se espera em cada parte da distribuição geográfica da espécie. A pergunta que buscamos responder neste roteiro é o que acontece com essa relação quando o clima muda frente às mudanças climáticas em diferentes cenários.
#'
#' ![](figuras/fluxo_geral_4.svg)
#'
#' A medida usada para isso é o **desajuste genômico** (*genomic offset*, também chamado de *genetic offset* ou vulnerabilidade genômica). Os modelos dos roteiros anteriores ligam clima a composição genética. A partir deles, calculamos a composição esperada em um lugar com o clima de hoje e a composição esperada no mesmo lugar com o clima previsto para o futuro. O desajuste é a distância entre as duas previsões. Onde o desajuste é grande, a população (localidade) precisaria mudar muito a frequência dos seus alelos (SNPs candidatos) para manter no futuro a relação com o clima que tem hoje.
#'
#' É uma medida relativa. Ela serve para comparar lugares e cenários entre si, e não diz, sozinha, se uma população (localidade) vai persistir ou desaparecer, ou seja, não é uma medida de vulnerabilidade climática que possa ser usada sem informações adicionais. As principais ressalvas estão [no fim do roteiro](#o-que-o-desajuste-diz-e-o-que-não-diz).
#'
#' Este passo **não está em [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860)**. No artigo, o caminho para entender o que acontece com *Kentropyx calcarata* foi outro: modelamos a distribuição potencial (com o uso de ENMs/SDMs) de cada genótipo adaptado ao clima, projetada para diferentes cenários futuros, o que é o assunto do próximo roteiro. O desajuste genômico entra aqui porque é hoje uma das análises mais usadas em genômica da paisagem, e porque os roteiros 2 e 3 já deixaram prontos todos os ingredientes.
#'
#' Há várias formas de calcular o desajuste e elas não dão exatamente o mesmo resultado. Por isso calculamos de três jeitos e comparamos:
#'
#' - **RDA**, como no tutorial de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722), com a função `genomic_offset()` deles.
#' - **Gradient Forest**, como em [Fitzpatrick & Keller (2015)](https://doi.org/10.1111/ele.12376), o artigo que propôs a medida.
#' - **Genetic gap**, do pacote LEA, de [Gain et al. (2023)](https://doi.org/10.1093/molbev/msad140), que parte dos mesmos modelos de fatores latentes do LFMM.
#'
#' No fim, uma extensão: os desajustes para a frente e reverso de [Gougherty et al. (2021)](https://doi.org/10.1038/s41558-020-00968-6), que perguntam para onde as populações (localidades) teriam de ir e que são um paralelo interessante com o próximo roteiro.
#'
#' Para uma visão geral do conceito e dos seus limites, vale ler [Capblancq et al. (2020)](https://doi.org/10.1146/annurev-ecolsys-020720-042553) e [Rellstab et al. (2021)](https://doi.org/10.1111/eva.13205).
#'
#' # Antes de começar
#'
#' Este roteiro usa o que os roteiros 2 e 3 gravaram. Rode os dois antes. O pacote gradientForest não está no CRAN e é instalado a partir do R-Forge.

# Instalação (rodar só uma vez): install.packages(c("extendedForest", "gradientForest"), repos = "http://R-Forge.R-project.org")
library(vegan)            # RDA
library(terra)            # rasters
library(sf)               # dados vetoriais (pontos, linhas, polígonos)
library(ggplot2)          # figuras
library(LEA)              # genetic gap
library(gradientForest)   # Gradient Forest

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

# Pastas de resultados dos roteiros 2 e 3 (de onde lemos) e deste roteiro (onde gravamos).
dir_roteiro2 <- file.path("outputs", "02_associacao_genoma_ambiente")

dir_roteiro3 <- file.path("outputs", "03_genotipos_adaptados_ao_clima")

out_dir <- file.path("outputs", "04_desajuste_genomico")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Tudo o que este roteiro gravar fica em: ", out_dir, "\n", sep = "")

#' # O que vem dos roteiros 2 e 3
#'
#' Do roteiro 2 vêm as frequências dos alelos de todas as populações (localidades) (`AllFreq`), o clima padronizado de cada uma (`Env`) e a média e o desvio padrão usados na padronização (`center_env`, `scale_env`). Do roteiro 3 vêm a RDA feita só com os SNPs candidatos (`RDA_outliers`), os nomes desses SNPs (`snp_cand`) e os grupos de populações (localidades) do k-means (`classified_ind`).

resultados_GEA <- readRDS(file.path(dir_roteiro2, "resultados_GEA.rds"))

AllFreq <- resultados_GEA$AllFreq

Coordinates <- resultados_GEA$Coordinates

selected_bio_var <- resultados_GEA$selected_bio_var

Env <- resultados_GEA$Env

center_env <- resultados_GEA$center_env

scale_env <- resultados_GEA$scale_env

resultados_genotipos <- readRDS(file.path(dir_roteiro3, "resultados_genotipos.rds"))

RDA_outliers <- resultados_genotipos$RDA_outliers

snp_cand <- resultados_genotipos$snp_cand

AllFreq_cand <- resultados_genotipos$AllFreq_cand

classified_ind <- resultados_genotipos$classified_ind

# Conferir o que foi lido: populações e SNPs, variáveis do clima, número de candidatos.
dim(AllFreq)

selected_bio_var

length(snp_cand)

head(classified_ind[, c("loc_id", "long_wgs", "lat_wgs", "kmeans_2", "kmeans_3")])

#' # O clima do futuro
#'
#' O clima de hoje é o mesmo raster dos roteiros anteriores. Para o futuro usamos as mesmas quatro variáveis, do mesmo banco de dados (CHELSA V2.1), previstas para o período de 2071 a 2100 em dois cenários de emissão de gases de efeito estufa:
#'
#' - **SSP3-7.0**: emissões altas, sem políticas climáticas adicionais.
#' - **SSP5-8.5**: emissões muito altas, o cenário mais extremo.
#'
#' Cada arquivo é a média das previsões de cinco modelos climáticos globais (GFDL-ESM4, IPSL-CM6A-LR, MPI-ESM1-2-HR, MRI-ESM2-0 e UKESM1-0-LL), já na mesma grade do raster do presente.
#'
#' ::: {.alternativa}
#' **De onde vêm estes arquivos.** Os rasters do futuro já estão na pasta `dados/clima`. A página [Preparar os rasters de clima](alt_rasters_clima.html) mostra como eles foram baixados e recortados, e como fazer o mesmo para outras variáveis, períodos e cenários.
#' :::

# Clima de hoje, só com as quatro variáveis do modelo.
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))[[selected_bio_var]]

clima

# Clima do futuro: uma lista com um raster por cenário.
cenarios <- c("ssp370", "ssp585")

nomes_cenarios <- c(ssp370 = "SSP3-7.0", ssp585 = "SSP5-8.5")

clima_futuro <- list()

for (cenario in cenarios) {
  clima_futuro[[cenario]] <- rast(file.path("dados", "clima", paste0("bioclim_2071_2100_", cenario, ".tif")))[[selected_bio_var]]
}

clima_futuro[["ssp585"]]

# Os rasters do futuro têm de ter a mesma grade do presente: mesma projeção, mesma extensão, mesmas células.
compareGeom(clima, clima_futuro[["ssp370"]])

compareGeom(clima, clima_futuro[["ssp585"]])

# Quanto cada variável muda, em média, nos lugares das 35 populações.
pontos <- vect(Coordinates, geom = c("long", "lat"), crs = crs(clima))

clima_pop <- extract(clima, pontos, ID = FALSE)

mudanca_media <- rbind(presente = colMeans(clima_pop), ssp370 = colMeans(extract(clima_futuro[["ssp370"]], pontos, ID = FALSE)), ssp585 = colMeans(extract(clima_futuro[["ssp585"]], pontos, ID = FALSE)))

round(mudanca_media, 1)

#' A tabela acima mostra a média de cada variável nos lugares das 35 populações (localidades). A temperatura máxima do mês mais quente (bio_5) sobe de 31,9 °C para 37,1 °C no SSP3-7.0 e para 38,6 °C no SSP5-8.5. A chuva do trimestre mais quente (bio_18) diminui, e a sazonalidade da chuva (bio_15) aumenta um pouco. A maior mudança relativa é na sazonalidade da temperatura (bio_4), que quase dobra. Vale guardar esse número: no roteiro 3, a bio_4 é a variável de maior peso no primeiro eixo da RDA dos candidatos, então é ela que mais vai pesar no desajuste.

# As divisas dos países, as cores dos dois genótipos adaptados ao clima do roteiro 3 e uma função que põe as duas coisas em cima de qualquer mapa. Ela vai ser usada em todos os mapas do roteiro.
paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

cores_grupos <- c("#377eb8", "#4daf4a")

contexto <- function() {
  plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)
  points(pontos, pch = 21, bg = cores_grupos[classified_ind$kmeans_2], cex = 1.2, lwd = 0.6)
}

# Mapa da mudança de cada variável no cenário mais extremo: futuro menos presente. O mapa fica limitado à região das populações, com 500 km de margem.
regiao <- ext(pontos) + 500000

mudanca <- crop(clima_futuro[["ssp585"]] - clima, regiao)

titulos <- c(bio_4 = "bio_4: sazonalidade da temperatura", bio_5 = "bio_5: máxima do mês mais quente (°C)", bio_15 = "bio_15: sazonalidade da precipitação", bio_18 = "bio_18: chuva do trimestre mais quente (mm)")

#+ fig.width=9.5, fig.height=8
par(mfrow = c(2, 2))

for (v in selected_bio_var) {

  # A escala de cores é centrada no zero: vermelho para aumento, azul para diminuição. O limite da escala é o valor abaixo do qual estão 99% das mudanças (sem o sinal); as poucas células além dele, quase todas nos Andes, ficam com a cor do limite. Sem isso, elas esticariam a escala e apagariam o resto do mapa.
  limite <- quantile(abs(values(mudanca[[v]])), 0.99, na.rm = TRUE)

  plot(clamp(mudanca[[v]], lower = -limite, upper = limite), col = hcl.colors(100, "RdBu", rev = TRUE), range = c(-limite, limite) * 1.001, main = paste0("Mudança de hoje para 2071-2100 (SSP5-8.5)\n", titulos[v]), cex.main = 0.9, axes = FALSE, mar = c(1, 1, 3.6, 4))

  contexto()
}

par(mfrow = c(1, 1))

#' Os mapas mostram a diferença entre o futuro e o presente, no cenário mais extremo. Vermelho é aumento e azul é diminuição: um valor negativo na bio_18 quer dizer que se espera menos chuva naquele trimestre do que hoje. Os pontos são as populações (localidades) amostradas, com a cor do genótipo adaptado ao clima do roteiro 3 (azul para o grupo 1, do sudoeste da Amazônia; verde para o grupo 2). Três das quatro variáveis aumentam em toda a região, e por isso os mapas delas são vermelhos de ponta a ponta; o que interessa neles é onde o vermelho é mais forte. A mudança não é igual em toda parte: a sazonalidade e a temperatura máxima aumentam mais no centro e no oeste da Amazônia, e a sazonalidade da chuva aumenta mais no norte. Os blocos retangulares, mais visíveis na bio_4, refletem a resolução grossa dos modelos climáticos globais, que têm células de cem quilômetros ou mais. Esses blocos vão reaparecer nos mapas de desajuste.
#'
#' # A ideia do desajuste genômico, em um desenho
#'
#' Antes das funções, vale fazer a conta à mão para uma população (localidade) e ver o que ela significa. No roteiro 3, a posição prevista de um lugar em cada eixo da RDA foi calculada da seguinte maneira: padronizar o clima do lugar e somar as variáveis, cada uma multiplicada pelo seu peso no eixo. Fazemos o mesmo duas vezes, com o clima de hoje e com o clima do futuro.

# O clima da primeira população, hoje e no futuro (SSP5-8.5), nas unidades originais.
exemplo <- 1

clima_hoje <- unlist(clima_pop[exemplo, ])

clima_depois <- unlist(extract(clima_futuro[["ssp585"]], pontos[exemplo, ], ID = FALSE))

round(rbind(hoje = clima_hoje, futuro = clima_depois), 1)

# Padronizar os dois com a média e o desvio padrão das populações, os mesmos do roteiro 2.
clima_hoje_pad <- (clima_hoje - center_env[selected_bio_var]) / scale_env[selected_bio_var]

clima_depois_pad <- (clima_depois - center_env[selected_bio_var]) / scale_env[selected_bio_var]

round(rbind(hoje = clima_hoje_pad, futuro = clima_depois_pad), 2)

# O peso de cada variável nos dois primeiros eixos da RDA dos candidatos.
pesos <- RDA_outliers$CCA$biplot[selected_bio_var, 1:2]

round(pesos, 2)

# Posição prevista nos dois eixos, hoje e no futuro: a soma das variáveis padronizadas, cada uma vezes o seu peso.
posicao_hoje <- colSums(clima_hoje_pad * pesos)

posicao_depois <- colSums(clima_depois_pad * pesos)

round(rbind(hoje = posicao_hoje, futuro = posicao_depois), 2)

# O desajuste é a distância entre as duas posições. Na versão de Capblancq & Forester, cada eixo entra com um peso: a parte da variação explicada pelo clima que cabe a ele.
weights <- (RDA_outliers$CCA$eig / sum(RDA_outliers$CCA$eig))[1:2]

round(weights, 3)

sqrt(sum(((posicao_depois - posicao_hoje) * weights)^2))

#' Com o clima de hoje, o modelo põe essa população (localidade) em `r round(posicao_hoje[1], 2)` no primeiro eixo e `r round(posicao_hoje[2], 2)` no segundo. Com o clima do futuro, ela iria para `r round(posicao_depois[1], 2)` e `r round(posicao_depois[2], 2)`. A distância entre as duas posições, com o peso de cada eixo, é `r round(sqrt(sum(((posicao_depois - posicao_hoje) * weights)^2)), 2)`, sendo este o desajuste dessa população (localidade) nesse cenário. Como o primeiro eixo pesa `r round(weights[1], 2)` e o segundo `r round(weights[2], 2)`, quase todo o desajuste vem do deslocamento no primeiro eixo.
#'
#' Graficamente, podemos representar esse deslocamento como na figura abaixo. Os pontos cinza são as 35 populações (localidades), cada uma no lugar que o clima de hoje prevê para ela. O ponto preto é a população (localidade) do exemplo acima, hoje. A seta sai dela e termina onde o clima do futuro a colocaria e na ponta da seta não há ponto, porque essa posição ainda não existe: é só para onde o modelo diz que ela iria. As setas cinza claro, a partir da origem, mostram para que lado cada variável do clima empurra.

# A posição de hoje de todas as populações, pela mesma conta, e a tabela com a seta do exemplo.
posicao <- function(valores) {
  padronizado <- sweep(sweep(as.matrix(valores[, selected_bio_var]), 2, center_env[selected_bio_var], "-"), 2, scale_env[selected_bio_var], "/")
  padronizado %*% pesos
}

TAB_hoje <- as.data.frame(posicao(clima_pop))

seta_exemplo <- data.frame(RDA1_hoje = posicao_hoje[1], RDA2_hoje = posicao_hoje[2], RDA1_futuro = posicao_depois[1], RDA2_futuro = posicao_depois[2])

# O título de cada eixo leva a parte da variação associada ao clima que cabe a ele, a mesma que entra como peso na conta.
titulo_eixos <- paste0("RDA ", 1:2, " (", round(100 * weights), "%)")

# As variáveis do clima, como setas a partir da origem. O fator 2 só estica as setas para ficarem visíveis.
TAB_var <- as.data.frame(pesos * 2)

TAB_var$variavel <- rownames(TAB_var)

#+ fig.width=6.5, fig.height=5
ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = TAB_var, aes(x = 0, y = 0, xend = RDA1, yend = RDA2), colour = "grey60", linewidth = 0.3, arrow = arrow(length = unit(0.15, "cm"))) +
  geom_text(data = TAB_var, aes(x = 1.15 * RDA1, y = 1.15 * RDA2, label = variavel), colour = "grey45", size = 3.2) +
  geom_point(data = TAB_hoje, aes(x = RDA1, y = RDA2), shape = 21, fill = "grey80", colour = "grey40", size = 2.3) +
  geom_segment(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje, xend = RDA1_futuro, yend = RDA2_futuro), linewidth = 1, arrow = arrow(length = unit(0.25, "cm"))) +
  geom_point(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje), shape = 21, fill = "black", size = 3) +
  annotate("text", x = seta_exemplo$RDA1_hoje, y = seta_exemplo$RDA2_hoje + 0.12, label = "hoje", size = 3.6) +
  annotate("text", x = seta_exemplo$RDA1_futuro, y = seta_exemplo$RDA2_futuro - 0.12, label = "2071-2100", size = 3.6) +
  annotate("text", x = (seta_exemplo$RDA1_hoje + seta_exemplo$RDA1_futuro) / 2, y = (seta_exemplo$RDA2_hoje + seta_exemplo$RDA2_futuro) / 2 + 0.16, label = "desajuste", fontface = "italic", size = 3.6) +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "O desajuste de uma população, no espaço da RDA", subtitle = "Pontos cinza: as 35 populações, com o clima de hoje.\nPonto preto e seta: a população do exemplo, de hoje a 2071-2100.") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), plot.subtitle = element_text(size = 9, colour = "grey30"))

#' A seta é o desajuste: quanto mais longa, mais a composição esperada dos alelos candidatos muda entre o clima de hoje e o do futuro. Repare que os dois eixos do gráfico não têm o mesmo peso na conta. Um deslocamento no primeiro eixo vale mais de quatro vezes o mesmo deslocamento no segundo.
#'
#' A figura abaixo repete o exemplo para a mesma população (localidade) nos três períodos disponíveis (2011-2040, 2041-2070 e 2071-2100) e nos dois cenários. A conta é a mesma, repetida com os rasters de cada período que estão na pasta `dados/clima`, e o código dessa figura não aparece aqui para não alongar o roteiro.

#+ echo=FALSE, fig.width=6.5, fig.height=5
periodos <- c("2011_2040", "2041_2070", "2071_2100")

trajetoria <- data.frame(cenario = nomes_cenarios[cenarios], periodo = "hoje", RDA1 = posicao_hoje[1], RDA2 = posicao_hoje[2])

for (cenario in cenarios) {
  for (periodo in periodos) {
    clima_periodo <- rast(file.path("dados", "clima", paste0("bioclim_", periodo, "_", cenario, ".tif")))[[selected_bio_var]]
    onde <- posicao(extract(clima_periodo, pontos[exemplo, ], ID = FALSE))
    trajetoria <- rbind(trajetoria, data.frame(cenario = nomes_cenarios[cenario], periodo = gsub("_", "-", periodo), RDA1 = onde[1, 1], RDA2 = onde[1, 2]))
  }
}

ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_point(data = TAB_hoje, aes(x = RDA1, y = RDA2), shape = 21, fill = "grey80", colour = "grey40", size = 2.3) +
  geom_path(data = trajetoria, aes(x = RDA1, y = RDA2, colour = cenario), linewidth = 0.9, arrow = arrow(length = unit(0.22, "cm"))) +
  geom_point(data = trajetoria[trajetoria$periodo != "hoje", ], aes(x = RDA1, y = RDA2, colour = cenario), size = 2.2) +
  geom_text(data = trajetoria[trajetoria$periodo != "hoje", ], aes(x = RDA1, y = RDA2, label = periodo, colour = cenario, vjust = ifelse(cenario == "SSP3-7.0", -1.1, 2)), size = 2.7, show.legend = FALSE) +
  geom_point(data = seta_exemplo, aes(x = RDA1_hoje, y = RDA2_hoje), shape = 21, fill = "black", size = 3) +
  annotate("text", x = seta_exemplo$RDA1_hoje, y = seta_exemplo$RDA2_hoje + 0.12, label = "hoje", size = 3.6) +
  scale_colour_manual(values = c("SSP3-7.0" = "#e08214", "SSP5-8.5" = "#b2182b"), name = "Cenário") +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "A mesma população, período a período, nos dois cenários", subtitle = "Pontos cinza: as 35 populações, com o clima de hoje.") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), plot.subtitle = element_text(size = 9, colour = "grey30"), legend.position = "bottom")

#' Nos dois cenários a população se desloca para o mesmo lado, e o deslocamento aumenta de um período para o outro. Até 2011-2040 os dois cenários praticamente coincidem, e é a partir de 2041-2070 que o SSP5-8.5 se afasta, terminando o século bem mais longe da posição de hoje do que o SSP3-7.0.
#'
#' Voltando ao período de 2071-2100, fazemos agora a mesma conta para as 35 populações (localidades), nos dois cenários.

# A mesma conta para as 35 populações, nos dois cenários. Uma tabela com a posição de hoje e a do futuro de cada uma.
setas <- data.frame()

for (cenario in cenarios) {
  hoje <- posicao(clima_pop)
  depois <- posicao(extract(clima_futuro[[cenario]], pontos, ID = FALSE))
  setas <- rbind(setas, data.frame(loc_id = Coordinates$loc_id, grupo = factor(classified_ind$kmeans_2), cenario = nomes_cenarios[cenario], RDA1_hoje = hoje[, 1], RDA2_hoje = hoje[, 2], RDA1_futuro = depois[, 1], RDA2_futuro = depois[, 2]))
}

head(setas)

#+ fig.width=10, fig.height=5
ggplot() +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey75") +
  geom_segment(data = setas, aes(x = RDA1_hoje, y = RDA2_hoje, xend = RDA1_futuro, yend = RDA2_futuro, colour = grupo), linewidth = 0.45, arrow = arrow(length = unit(0.16, "cm"))) +
  geom_point(data = setas, aes(x = RDA1_hoje, y = RDA2_hoje, fill = grupo), shape = 21, size = 2.5) +
  scale_colour_manual(values = c("1" = cores_grupos[1], "2" = cores_grupos[2]), guide = "none") +
  scale_fill_manual(values = c("1" = cores_grupos[1], "2" = cores_grupos[2]), name = "Grupo (k-means,\nroteiro 3)") +
  facet_wrap(~cenario) +
  labs(x = titulo_eixos[1], y = titulo_eixos[2], title = "De onde cada população sai e para onde o clima futuro a leva") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), panel.spacing = unit(1.2, "lines"), strip.background = element_rect(fill = "grey92", colour = "grey40"), strip.text = element_text(size = 12))

#' Na figura acima cada população (localidade) tem a sua seta e a cor é o grupo do k-means do roteiro 3 (o genótipo 1, em azul, é o do sudoeste da Amazônia). Três coisas aparecem:
#'
#' - Todas as setas apontam para a mesma direção, para a esquerda e para baixo. É o sentido em que a sazonalidade da temperatura e a da chuva aumentam, o das setas da bio_4 e da bio_15 no desenho anterior, e é isso que os cenários preveem para a região, um clima mais sazonal do que o de hoje. O clima do futuro empurra todas as populações (localidades) na mesma direção. Vale destacar que o deslocamento mostrado acima é no espaço climático e não necessariamente tem uma relação direta com o deslocamento necessário no espaço geográfico.
#' - As setas são mais longas no SSP5-8.5 do que no SSP3-7.0, como esperado.
#' - Muitas setas terminam fora da nuvem de pontos, à esquerda de qualquer população (localidade) de hoje. São combinações de clima, e posições no espaço da RDA, que nenhuma população (localidade) amostrada ocupa hoje. Porém não devemos esquecer que isso é um derivado de uma modelagem linear e que são necessárias informações adicionais para entender e confirmar a vulnerabilidade das populações (localidades).
#'
#' # Desajuste com a RDA
#'
#' Para o mapa, o cálculo é o do exemplo, repetido em cada célula. As duas funções abaixo são a `adaptive_index()` e a `genomic_offset()` do tutorial de [Capblancq & Forester (2021)](https://doi.org/10.1111/2041-210X.13722), disponíveis em [github.com/Capblancq/RDA-landscape-genomics](https://github.com/Capblancq/RDA-landscape-genomics), reescritas para o pacote terra e reduzidas à opção que usamos (`method = "loadings"`). Quem for usar o desajuste no próprio trabalho deve partir das funções originais e/ou citar o artigo deles.

# A mesma função do roteiro 3: a posição prevista de cada célula nos K primeiros eixos da RDA.
adaptive_index <- function(RDA, K, env_pres, scale_env, center_env) {

  pesos <- RDA$CCA$biplot

  variaveis <- rownames(pesos)

  Proj_pres <- list()

  for (i in 1:K) {

    indice <- env_pres[[variaveis[1]]] * 0

    for (v in variaveis) {
      indice <- indice + (env_pres[[v]] - center_env[v]) / scale_env[v] * pesos[v, i]
    }

    names(indice) <- paste0("RDA", i)

    Proj_pres[[i]] <- indice
  }

  rast(Proj_pres)
}

genomic_offset <- function(RDA, K, env_pres, env_fut, scale_env, center_env) {

  # Posição prevista de cada célula, hoje e no futuro.
  Proj_pres <- adaptive_index(RDA, K, env_pres, scale_env, center_env)

  Proj_fut <- adaptive_index(RDA, K, env_fut, scale_env, center_env)

  # Peso de cada eixo: a parte da variação explicada pelo clima que cabe a ele.
  weights <- (RDA$CCA$eig / sum(RDA$CCA$eig))[1:K]

  # Distância entre as duas posições: a soma, eixo por eixo, da diferença ao quadrado (já com o peso), e a raiz no final.
  soma <- Proj_pres[[1]] * 0

  for (i in 1:K) {
    soma <- soma + ((Proj_fut[[i]] - Proj_pres[[i]]) * weights[i])^2
  }

  Proj_offset_global <- sqrt(soma)

  names(Proj_offset_global) <- "Global_offset"

  list(Proj_pres = Proj_pres, Proj_fut = Proj_fut, Proj_offset_global = Proj_offset_global, weights = weights)
}

# Um exemplo com um cenário, usando os dois primeiros eixos, como no roteiro 3.
res_RDA_proj_ssp585 <- genomic_offset(RDA = RDA_outliers, K = 2, env_pres = clima, env_fut = clima_futuro[["ssp585"]], scale_env = scale_env, center_env = center_env)

res_RDA_proj_ssp585$Proj_offset_global

# Conferir: o valor do mapa no lugar da primeira população tem de ser o da conta feita à mão.
extract(res_RDA_proj_ssp585$Proj_offset_global, pontos[exemplo, ], ID = FALSE)

#+ fig.width=10, fig.height=4
par(mfrow = c(1, 3))

plot(res_RDA_proj_ssp585$Proj_pres[["RDA1"]], col = viridisLite::magma(100), range = c(-12, 12), main = "Índice adaptativo hoje (RDA 1)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

plot(res_RDA_proj_ssp585$Proj_fut[["RDA1"]], col = viridisLite::magma(100), range = c(-12, 12), main = "Índice adaptativo em 2071-2100 (RDA 1)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

plot(res_RDA_proj_ssp585$Proj_offset_global, col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (RDA, SSP5-8.5)", cex.main = 0.9, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

par(mfrow = c(1, 1))

#' Os dois primeiros mapas são o índice adaptativo do primeiro eixo da RDA, hoje e no futuro, na mesma escala de cores. O do futuro é mais escuro em quase toda a área indicando que o clima previsto leva a maior parte do mapa para valores do índice que hoje só aparecem nas regiões mais sazonais, no leste e no sul. O terceiro mapa é o desajuste genômico dos SNPs candidatos, que é calculado a partir dos dois eixos da RDA. Ele é maior onde os dois primeiros mais diferem, no centro e no oeste da Amazônia, e menor perto da costa norte e no leste.

# Os dois cenários. O resultado de cada um vai para uma lista, que os outros métodos vão completar.
desajuste <- list()

for (cenario in cenarios) {
  desajuste[[cenario]] <- genomic_offset(RDA = RDA_outliers, K = 2, env_pres = clima, env_fut = clima_futuro[[cenario]], scale_env = scale_env, center_env = center_env)$Proj_offset_global
  names(desajuste[[cenario]]) <- "RDA"
}

#' # Desajuste com o Gradient Forest
#'
#' O Gradient Forest é um método de aprendizado de máquina que descreve, para cada variável climática, em que trechos do gradiente a frequência dos SNPs muda mais. O resultado são curvas que transformam o clima em unidades de mudança genética. A página [Gradient Forest](alt_gradient_forest.html) explica o método e as curvas com calma. Aqui repetimos só o ajuste, com os mesmos SNPs candidatos.
#'
#' O desajuste genômico, proposto por [Fitzpatrick & Keller (2015)](https://doi.org/10.1111/ele.12376), é a distância entre o clima de hoje e o clima do futuro de cada célula, depois de os dois passarem pelas curvas.

# O clima de cada população nas unidades originais (o Gradient Forest não precisa de variáveis padronizadas).
Env_original <- as.data.frame(Env)

for (v in selected_bio_var) {
  Env_original[, v] <- Env[, v] * scale_env[v] + center_env[v]
}

# Uma linha por população: clima e frequências dos candidatos.
dados_gf <- data.frame(Env_original[, selected_bio_var], AllFreq_cand)

# Profundidade máxima das árvores, pela regra sugerida pelos autores do pacote para amostras pequenas.
maxLevel <- floor(log2(0.368 * nrow(dados_gf) / 2))

# As florestas têm sorteio. A semente fixa o resultado.
set.seed(123)

gf <- gradientForest(data = dados_gf, predictor.vars = selected_bio_var, response.vars = snp_cand, ntree = 500, maxLevel = maxLevel, trace = FALSE, corr.threshold = 0.5)

# Importância de cada variável.
round(importance(gf), 3)

# Tabela com o clima de hoje de cada célula. A coluna cell é o número da célula no raster.
valores_pres <- as.data.frame(clima, cells = TRUE, na.rm = TRUE)

head(valores_pres)

# Um exemplo com um cenário: o clima do futuro das mesmas células.
valores_fut <- as.data.frame(clima_futuro[["ssp585"]], cells = TRUE, na.rm = TRUE)

all(valores_pres$cell == valores_fut$cell)

# Passar os dois pelas curvas do Gradient Forest.
transformado_pres <- predict(gf, valores_pres[, selected_bio_var])

transformado_fut <- predict(gf, valores_fut[, selected_bio_var])

head(round(transformado_pres, 3))

head(round(transformado_fut, 3))

# O desajuste de cada célula: distância entre a linha do presente e a linha do futuro.
offset_gf <- sqrt(rowSums((transformado_fut - transformado_pres)^2))

summary(offset_gf)

# Os dois cenários, cada um de volta num raster: começa vazio e recebe os valores nas células certas.
for (cenario in cenarios) {

  valores_fut <- as.data.frame(clima_futuro[[cenario]], cells = TRUE, na.rm = TRUE)

  transformado_fut <- predict(gf, valores_fut[, selected_bio_var])

  camada <- rast(clima[[1]], vals = NA)

  camada[valores_pres$cell] <- sqrt(rowSums((transformado_fut - transformado_pres)^2))

  names(camada) <- "GF"

  desajuste[[cenario]] <- c(desajuste[[cenario]], camada)
}

desajuste[["ssp585"]]

#+ fig.width=6, fig.height=4.8
plot(desajuste[["ssp585"]][["GF"]], col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (Gradient Forest, SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

#' O mapa mostra o desajuste do Gradient Forest no cenário mais extremo, para toda a extensão do raster. O padrão geral é o mesmo do mapa da RDA, com valores mais altos no oeste e no centro da Amazônia, mas com manchas e degraus em vez de uma variação suave indicando que as curvas do Gradient Forest mudam aos saltos. A comparação lado a lado entre métodos dentro da área de ocorrência, vem [mais adiante](#os-três-métodos-lado-a-lado).
#'
#' ## Climas que nenhuma população amostrada conhece
#'
#' As curvas do Gradient Forest foram ajustadas com o clima das 35 populações (localidades). Quando o clima do futuro sai do intervalo que essas populações (localidades) cobrem hoje, não há dado para dizer como os SNPs respondem ali, e a função `predict()` continua a curva em linha reta (extrapolação). Vale saber em quanto do mapa isso acontece.

# Para cada variável: a fração das células em que o valor do futuro (SSP5-8.5) fica fora do intervalo das populações de hoje.
valores_fut <- as.data.frame(clima_futuro[["ssp585"]], cells = TRUE, na.rm = TRUE)

fora <- c()

for (v in selected_bio_var) {
  fora[v] <- mean(valores_fut[, v] < min(Env_original[, v]) | valores_fut[, v] > max(Env_original[, v]))
}

round(100 * fora)

#' O número é alto. No cenário mais extremo, a temperatura máxima do mês mais quente fica fora do intervalo das populações (localidades) de hoje em `r round(100 * fora["bio_5"])`% das células e a sazonalidade da temperatura em `r round(100 * fora["bio_4"])`%. Para a maior parte do mapa, portanto, o desajuste do Gradient Forest depende de como a curva é continuada para fora dos dados. O mesmo vale, de outro jeito, para a RDA e para o genetic gap. Ambos são modelos lineares, e a reta pode se estender para além dos dados. O que se pode fazer é dizer com clareza que, para climas sem equivalente hoje, o desajuste é uma extrapolação.
#'
#' # Desajuste com o genetic gap
#'
#' O terceiro método vem do pacote LEA, o mesmo do sNMF e do LFMM. A função `genetic.gap()` ajusta um LFMM com todas as variáveis de uma vez, guarda o efeito de cada variável na frequência de cada SNP e, com esses efeitos, calcula quanto a frequência de cada SNP candidato teria de mudar entre o clima de hoje e o do futuro. O desajuste é a média, entre os candidatos, dessa mudança elevada ao quadrado. A teoria está em [Gain et al. (2023)](https://doi.org/10.1093/molbev/msad140).
#'
#' Duas diferenças em relação aos outros dois métodos. O modelo é ajustado com todos os SNPs, e não só com os candidatos, porque os fatores latentes precisam de todos para descrever a estrutura neutra. Os SNPs candidatos entram depois, na hora de calcular a distância, descontando a estrutura neutra no próprio modelo.

# A função pede o clima padronizado das populações (o Env do roteiro 2) e, para o mapa, o clima de hoje e o do futuro de cada célula, padronizados do mesmo jeito.
padronizar <- function(valores) {
  sweep(sweep(as.matrix(valores[, selected_bio_var]), 2, center_env[selected_bio_var], "-"), 2, scale_env[selected_bio_var], "/")
}

X_pres <- padronizar(valores_pres)

X_fut <- padronizar(valores_fut)

head(round(X_pres, 2))

# Em que colunas da tabela de frequências estão os candidatos.
colunas_cand <- which(colnames(AllFreq) %in% snp_cand)

length(colunas_cand)

# Um exemplo com um cenário. K = 6 é o número de fatores latentes, o mesmo do LFMM do roteiro 2.
gap_ssp585 <- genetic.gap(input = AllFreq, env = Env[, selected_bio_var], new.env = X_pres, pred.env = X_fut, K = 6, candidate.loci = colunas_cand)

names(gap_ssp585)

summary(gap_ssp585$offset)

# Os dois cenários, cada um de volta num raster.
for (cenario in cenarios) {

  X_fut <- padronizar(as.data.frame(clima_futuro[[cenario]], cells = TRUE, na.rm = TRUE))

  gap <- genetic.gap(input = AllFreq, env = Env[, selected_bio_var], new.env = X_pres, pred.env = X_fut, K = 6, candidate.loci = colunas_cand)

  camada <- rast(clima[[1]], vals = NA)

  camada[valores_pres$cell] <- gap$offset

  names(camada) <- "LEA"

  desajuste[[cenario]] <- c(desajuste[[cenario]], camada)
}

desajuste[["ssp585"]]

#+ fig.width=6, fig.height=4.8
plot(desajuste[["ssp585"]][["LEA"]], col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "Desajuste (genetic gap, SSP5-8.5)", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

contexto()

#' De novo o mesmo padrão geral. Como o genetic gap eleva a mudança ao quadrado, os lugares de maior mudança se destacam muito mais dos outros do que nos dois mapas anteriores.
#'
#' A função devolve também, em `eigenvalues` e `vectors`, uma decomposição dos efeitos das variáveis nos SNPs candidatos, mostrando quais combinações de variáveis pesam mais no desajuste.

# Importância relativa de cada eixo dessa decomposição, e o peso de cada variável no primeiro eixo.
round(gap_ssp585$eigenvalues / sum(gap_ssp585$eigenvalues), 3)

round(setNames(gap_ssp585$vectors[, 1], selected_bio_var), 2)

#' O primeiro eixo concentra `r round(100 * gap_ssp585$eigenvalues[1] / sum(gap_ssp585$eigenvalues))`% do efeito do clima sobre os candidatos, e nele a variável de maior peso é a sazonalidade da temperatura (bio_4), seguida da sazonalidade da chuva (bio_15). É a mesma leitura do primeiro eixo da RDA dos candidatos, por outro caminho.
#'
#' # Os três métodos lado a lado
#'
#' Cada método tem unidades diferentes e os números de um não se comparam com os de outro. O que se compara é o padrão: onde o desajuste é maior e onde é menor. Restringimos as comparações à área de ocorrência da espécie, onde esperamos ter menor extrapolação dos climas futuros e onde, de fato, está a importância para a conservação.



# A área de ocorrência desenhada e gravada no roteiro 3: o contorno dos registros conhecidos, com 100 km de margem, na Amazônia e na Mata Atlântica.
area_ocorrencia <- vect(file.path(dir_roteiro3, "area_ocorrencia.gpkg"))

area_ocorrencia

for (cenario in cenarios) {
  desajuste[[cenario]] <- mask(crop(desajuste[[cenario]], area_ocorrencia), area_ocorrencia)
}

nomes_metodos <- c(RDA = "RDA", GF = "Gradient Forest", LEA = "Genetic gap (LEA)")

#+ fig.width=10.5, fig.height=7
# Uma linha por cenário, uma coluna por método. Dentro de cada método, a escala de cores é a mesma nos dois cenários.
par(mfrow = c(2, 3))

for (cenario in cenarios) {
  for (metodo in names(nomes_metodos)) {
    plot(desajuste[[cenario]][[metodo]], col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(minmax(desajuste[["ssp585"]][[metodo]]))), main = paste0(nomes_metodos[metodo], ", ", nomes_cenarios[cenario]), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
    contexto()
  }
}

par(mfrow = c(1, 1))

#' No painel acima, cada linha é um cenário e cada coluna é um método. Os três contam a mesma história geral. O desajuste é maior no centro e no oeste da Amazônia e menor nas Guianas, na foz do Amazonas, no leste e na Mata Atlântica. E é maior no SSP5-8.5 do que no SSP3-7.0 em praticamente toda a área.
#'
#' As diferenças estão nos detalhes. O genetic gap concentra mais os valores altos, já que eleva a mudança ao quadrado, e logo as áreas de maior mudança se destacam mais das outras. O Gradient Forest mostra degraus e manchas, porque as suas curvas mudam aos saltos, enquanto os outros dois são lineares e variam de forma suave. Os blocos retangulares, nos três, vêm dos rasters do clima do futuro, como visto acima.

# Correlação de postos (Spearman) entre os métodos, célula a célula, em cada cenário.
for (cenario in cenarios) {
  cat(nomes_cenarios[cenario], "\n")
  print(round(cor(as.data.frame(desajuste[[cenario]], na.rm = TRUE), method = "spearman"), 2))
}

# Correlação entre os dois cenários, para cada método.
for (metodo in names(nomes_metodos)) {
  cat(nomes_metodos[metodo], ": ", round(cor(values(desajuste[["ssp370"]][[metodo]]), values(desajuste[["ssp585"]][[metodo]]), use = "complete.obs", method = "spearman"), 2), "\n", sep = "")
}

#' A correlação de postos entre os métodos, célula a célula, vai de 0,88 a 0,96. Os três concordam bastante, especialmente no cenário mais extremo. Entre os dois cenários, para um mesmo método, a correlação é de 0,93 a 0,96 indicando que os lugares de maior desajuste são os mesmos, o que muda é a intensidade.
#'
#' A concordância é boa notícia, mas não é uma validação independente. Os três métodos partem dos mesmos 20 SNPs candidatos, das mesmas quatro variáveis e dos mesmos cenários de clima futuro. Se a mudança do clima tem um padrão espacial forte, como aqui, qualquer método que a traduza em mudança genética vai reproduzir boa parte desse padrão.
#'
#' ## Onde os três concordam
#'
#' Para juntar os três num mapa só, cada um é passado para a mesma escala: a posição de cada célula entre todas as células da área, de 0 (o menor desajuste) a 1 (o maior). A média das três posições mostra onde os métodos concordam que o desajuste é alto.

# Função que troca os valores de um raster pela posição de cada célula, de 0 a 1.
em_postos <- function(camada) {
  v <- values(camada)[, 1]
  v[!is.na(v)] <- rank(v[!is.na(v)]) / sum(!is.na(v))
  values(camada) <- v
  camada
}

# Para cada cenário: a média das três posições (onde o desajuste é alto segundo os três) e o desvio padrão entre elas (onde os três discordam).
consenso <- list()

discordancia <- list()

for (cenario in cenarios) {

  postos <- c(em_postos(desajuste[[cenario]][["RDA"]]), em_postos(desajuste[[cenario]][["GF"]]), em_postos(desajuste[[cenario]][["LEA"]]))

  consenso[[cenario]] <- mean(postos)

  discordancia[[cenario]] <- stdev(postos)
}

#+ fig.width=9.5, fig.height=8.6
par(mfrow = c(2, 2))

for (cenario in cenarios) {
  plot(consenso[[cenario]], col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, 1), main = paste0("Média dos três métodos (", nomes_cenarios[cenario], ")"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
  contexto()
}

for (cenario in cenarios) {
  plot(discordancia[[cenario]], col = hcl.colors(100, "viridis"), range = c(0, max(minmax(discordancia[["ssp370"]]), minmax(discordancia[["ssp585"]]))), main = paste0("Desvio padrão entre os métodos (", nomes_cenarios[cenario], ")"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
  contexto()
}

par(mfrow = c(1, 1))

# Quanto os métodos discordam, em resumo: o desvio padrão mediano e o máximo, em cada cenário.
for (cenario in cenarios) {
  cat(nomes_cenarios[cenario], ": mediana ", round(global(discordancia[[cenario]], median, na.rm = TRUE)[1, 1], 3), ", máximo ", round(global(discordancia[[cenario]], "max", na.rm = TRUE)[1, 1], 3), "\n", sep = "")
}

#' No painel acima, nos mapas de cima está a média das três posições. Os valores vão de 0 a 1 e são relativos à própria área, sendo que 1 é o lugar de maior desajuste dentro da área de ocorrência, e não um valor alto em sentido absoluto. A faixa de maior desajuste atravessa o oeste da área de norte a sul, e é ali que estão as populações (localidades) do grupo 1 (azul).
#'
#' Nos mapas de baixo está o desvio padrão entre as três posições, indo do roxo (os três métodos concordam) ao amarelo (discordam mais). A discordância é pequena em quase toda a área, com mediana de 0,04 a 0,05 numa escala que vai de 0 a 1, e chega a pouco mais de 0,2 em manchas do sul e do sudeste da Amazônia e em algumas bordas. Os métodos concordam mais justamente nos extremos: no oeste, de desajuste alto, e na costa norte e na Mata Atlântica, de desajuste baixo. É nos valores intermediários que a ordem dos lugares depende do método.
#'
#' # O desajuste das populações amostradas
#'
#' Por fim, o desajuste no lugar de cada uma das 35 populações (localidades), e a comparação entre os dois genótipos adaptados ao clima do roteiro 3.

# Uma tabela com uma linha por população, cenário e método.
TAB_pop <- data.frame()

for (cenario in cenarios) {
  valores <- extract(desajuste[[cenario]], pontos, ID = FALSE)
  for (metodo in names(nomes_metodos)) {
    TAB_pop <- rbind(TAB_pop, data.frame(loc_id = Coordinates$loc_id, grupo = factor(classified_ind$kmeans_2), cenario = nomes_cenarios[cenario], metodo = nomes_metodos[metodo], desajuste = valores[, metodo]))
  }
}

TAB_pop$metodo <- factor(TAB_pop$metodo, levels = nomes_metodos)

head(TAB_pop)

# Mediana por grupo, cenário e método.
aggregate(desajuste ~ grupo + cenario + metodo, data = TAB_pop, FUN = function(x) round(median(x), 3))

#+ fig.width=9, fig.height=5.5
ggplot(TAB_pop, aes(x = grupo, y = desajuste, fill = grupo)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, shape = 21, size = 1.8) +
  scale_fill_manual(values = c("1" = "#377eb8", "2" = "#4daf4a"), guide = "none") +
  facet_grid(metodo ~ cenario, scales = "free_y") +
  labs(x = "Grupo (k-means, roteiro 3)", y = "Desajuste (na unidade de cada método)", title = "Desajuste no lugar de cada população, por genótipo adaptado ao clima") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), strip.background = element_rect(fill = "grey92", colour = "grey40"))

#' O painel acima mostra o desajuste genômico nos três métodos e nos dois cenários. As populações (localidades) do grupo 1, o genótipo do sudoeste da Amazônia, estão em lugares de desajuste maior que as do grupo 2. No SSP5-8.5, a mediana do grupo 1 é de uma vez e meia a duas vezes e meia a do grupo 2, conforme o método. O grupo 2 é muito mais variável: reúne populações (localidades) de regiões bem diferentes, das Guianas à Mata Atlântica, e algumas delas têm os menores valores de todo o conjunto.
#'
#' Biologicamente, podemos dizer que o grupo 1 vive hoje no clima menos sazonal da área, e é justamente a sazonalidade que mais aumenta na região dele, enquanto o grupo 2 já vive em climas mais sazonais. Isso nos prepara para a pergunta do próximo roteiro: se os alelos que hoje estão associados a climas mais sazonais poderiam chegar, por dispersão, aos lugares onde seriam favorecidos.
#'
#' ## E por grupo genético neutro?
#'
#' Os dois grupos acima foram definidos pelos SNPs candidatos. Vale olhar o mesmo resultado pelos seis grupos genéticos do [roteiro 1](01_estrutura_genetica.html), definidos com todos os SNPs para começar a entender a vulnerabilidade genômica nos diferentes agrupamentos genéticos (clusters populacionais). Como os três métodos ordenam os lugares quase do mesmo jeito, basta um deles; ficamos com a RDA.

# A matriz Q do sNMF, gravada pelo roteiro 1, e a localidade de cada indivíduo.
qmatrix <- read.csv(file.path("outputs", "01_estrutura_genetica", "qmatrix_Ken_calcarata.csv"), row.names = 1)

kentropyx_RAD_coor <- read.csv(file.path("dados", "kentropyx", "coordinates.csv"))

kentropyx_RAD_coor <- kentropyx_RAD_coor[match(rownames(qmatrix), kentropyx_RAD_coor$Sample_ID_full), ]

# As cores e os nomes dos grupos, pela mesma regra do roteiro 1: o grupo mais ao norte em cinza, e os outros de oeste para leste.
centro <- data.frame(cluster = colnames(qmatrix), long = NA, lat = NA)

for (i in 1:6) {
  centro$long[i] <- weighted.mean(kentropyx_RAD_coor$long_wgs, qmatrix[, i])
  centro$lat[i] <- weighted.mean(kentropyx_RAD_coor$lat_wgs, qmatrix[, i])
}

norte <- which.max(centro$lat)

oeste_para_leste <- order(centro$long)

oeste_para_leste <- oeste_para_leste[oeste_para_leste != norte]

my.colors <- rep(NA, 6)

my.colors[norte] <- "#737373"

my.colors[oeste_para_leste] <- c("#4daf4a", "#ff7f00", "#e41a1c", "#377eb8", "#984ea3")

nomes_grupos <- rep(NA, 6)

nomes_grupos[norte] <- "Norte do Amazonas"

nomes_grupos[oeste_para_leste] <- c("Madeira-Tapajós", "Tapajós-Xingu", "Tocantins-Araguaia", "Leste do Tocantins", "Mata Atlântica")

names(my.colors) <- nomes_grupos

# A ancestralidade média de cada população, na ordem das populações deste roteiro, e o grupo que domina em cada uma.
q_pop <- aggregate(qmatrix, by = list(loc_id = kentropyx_RAD_coor$loc_id), FUN = mean)

q_pop <- q_pop[match(Coordinates$loc_id, q_pop$loc_id), ]

grupo_neutro <- nomes_grupos[apply(q_pop[, colnames(qmatrix)], 1, which.max)]

# Os grupos neutros (linhas) contra os dois genótipos adaptados ao clima (colunas).
table(grupo_neutro, genotipo = classified_ind$kmeans_2)

# O desajuste da RDA em cada população, com o grupo neutro dela. Os grupos ficam na ordem de oeste para leste, com o do norte no fim.
TAB_neutro <- TAB_pop[TAB_pop$metodo == "RDA", ]

TAB_neutro$grupo_neutro <- factor(grupo_neutro[match(TAB_neutro$loc_id, Coordinates$loc_id)], levels = nomes_grupos[c(oeste_para_leste, norte)])

#+ fig.width=7, fig.height=5.2
par(mar = c(1, 1, 3, 1))

plot(st_geometry(paises), border = "grey50", col = "grey96", xlim = range(Coordinates$long) + c(-3e5, 8e5), ylim = range(Coordinates$lat) + c(-3e5, 3e5), main = "Grupo genético neutro que domina em cada população", cex.main = 0.95)

points(pontos, pch = 21, bg = my.colors[grupo_neutro], cex = 1.4)

# xpd = NA deixa a legenda passar da borda do mapa, se for preciso, sem ser cortada.
legend("topright", legend = levels(TAB_neutro$grupo_neutro), pt.bg = my.colors[levels(TAB_neutro$grupo_neutro)], pch = 21, pt.cex = 1.3, cex = 0.8, bg = "white", box.col = "grey70", inset = 0.02, xpd = NA)

par(mar = c(5, 4, 4, 2) + 0.1)

#+ fig.width=9.5, fig.height=4.4
ggplot(TAB_neutro, aes(x = grupo_neutro, y = desajuste, fill = grupo_neutro)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.6) +
  geom_jitter(width = 0.12, shape = 21, size = 1.8) +
  scale_fill_manual(values = my.colors, guide = "none") +
  facet_wrap(~cenario) +
  labs(x = NULL, y = "Desajuste (RDA)", title = "Desajuste no lugar de cada população, por grupo genético neutro") +
  theme_classic() +
  theme(panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.5), strip.background = element_rect(fill = "grey92", colour = "grey40"), axis.text.x = element_text(angle = 30, hjust = 1))

#' O grupo Madeira-Tapajós, o mais a oeste, é o de maior desajuste nos dois cenários, e o da Mata Atlântica é o de menor. Sete das nove populações (localidades) do Madeira-Tapajós são as do genótipo 1, então este é, em boa parte, o mesmo resultado dos gráficos anteriores visto de outro jeito. Os três grupos do centro e do leste da Amazônia ficam no meio, com valores parecidos entre si e pouca variação dentro de cada um.
#'
#' O cluster populacional do Norte do Amazonas é o mais variável e reúne populações (localidades) do interior, com desajuste entre os mais altos, e da costa das Guianas, com desajuste entre os mais baixos. O desajuste acompanha a geografia da mudança do clima, mas não os limites dos grupos genéticos. Aqui também podemos entender por que é importante incluir outros aspectos para pensar em vulnerabilidade em si. Apesar dos pequenos valores de desajuste na Mata Atlântica, esta região da distribuição da espécie é possivelmente uma das mais degradadas ambientalmente em termos de mudanças no uso da terra, assim como a região do Tocantins-Araguaia. 
#'
#' # Para onde ir? Desajuste local, para a frente e reverso
#'
#' O desajuste calculado até aqui compara cada lugar com ele mesmo, ou seja, prediz a composição esperada hoje e a esperada no futuro, na mesma célula. O pressuposto envolvido aqui é que as populações (localidades) ficam onde estão, sem dispersão. Só que populações (localidades) se movem, e alelos chegam de outros lugares. [Gougherty et al. (2021)](https://doi.org/10.1038/s41558-020-00968-6) propuseram duas medidas que completam a primeira, e chamaram as três de desajuste local, para a frente (*forward*) e reverso (*reverse*):
#'
#' - **Local**: o que calculamos acima. Quanto a composição esperada muda na própria célula.
#' - **Para a frente**: a população (localidade) de uma célula, com a composição de hoje, procura em toda a área o lugar cujo clima futuro mais combina com ela. Se o desajuste para frente é baixo, existe no futuro um lugar adequado para aquela composição e a distância e a direção até lá dizem para onde a população (localidade) teria de dispersar. Se o valor é alto, a combinação de genes e clima que existe hoje ali desaparece do mapa.
#' - **Reverso**: o caminho contrário. Para o clima futuro de uma célula, procura-se em toda a área a população (localidade) de hoje cuja composição mais combina com ele. Se o desajuste reverso é baixo, existe hoje, em algum lugar, uma população (localidade) pré-adaptada ao que aquela célula vai virar. Se é alto, o clima futuro dali não tem equivalente entre as populações (localidades) de hoje.
#'
#' A conta é a mesma distância no espaço da RDA usada desde o começo do roteiro. Fazemos com a RDA e o cenário SSP5-8.5, dentro da área de ocorrência.

# A posição de cada célula da área de ocorrência no espaço da RDA, hoje e em 2071-2100, com as coordenadas da célula.
posicoes <- c(res_RDA_proj_ssp585$Proj_pres, res_RDA_proj_ssp585$Proj_fut)

posicoes <- mask(crop(posicoes, area_ocorrencia), area_ocorrencia)

celulas <- as.data.frame(posicoes, xy = TRUE, cells = TRUE, na.rm = TRUE)

names(celulas) <- c("cell", "x", "y", "RDA1_hoje", "RDA2_hoje", "RDA1_futuro", "RDA2_futuro")

dim(celulas)

head(celulas)

# As duas posições de cada célula, já com o peso de cada eixo, para a distância sair pronta.
hoje <- cbind(celulas$RDA1_hoje * weights[1], celulas$RDA2_hoje * weights[2])

futuro <- cbind(celulas$RDA1_futuro * weights[1], celulas$RDA2_futuro * weights[2])

# As coordenadas das células em graus, e uma função para a distância em km entre um ponto e vários outros (fórmula de haversine).
lonlat <- crds(project(vect(celulas, geom = c("x", "y"), crs = crs(clima)), "EPSG:4326"))

distancia_km <- function(lon1, lat1, lon2, lat2) {
  rad <- pi / 180
  a <- sin((lat2 - lat1) * rad / 2)^2 + cos(lat1 * rad) * cos(lat2 * rad) * sin((lon2 - lon1) * rad / 2)^2
  2 * 6371 * asin(sqrt(pmin(1, a)))
}

#' ## Um exemplo com uma população
#'
#' Antes de fazer para todas as células, o exemplo com uma: a população (localidade) amostrada de maior desajuste local.

# A população de maior desajuste local (RDA, SSP5-8.5) e a célula da tabela em que ela está.
exemplo_frente <- which.max(extract(desajuste[["ssp585"]][["RDA"]], pontos, ID = FALSE)[, 1])

Coordinates[exemplo_frente, ]

i <- which.min((celulas$x - Coordinates$long[exemplo_frente])^2 + (celulas$y - Coordinates$lat[exemplo_frente])^2)

# Distância, no espaço da RDA, entre a composição de hoje dessa população e a composição esperada no futuro em cada célula da área.
d_futuro <- sqrt((futuro[, 1] - hoje[i, 1])^2 + (futuro[, 2] - hoje[i, 2])^2)

# O desajuste local é essa distância na própria célula. O desajuste para a frente é a menor distância de todas.
d_futuro[i]

min(d_futuro)

# Onde fica o melhor lugar, e a que distância em linha reta.
melhor <- which.min(d_futuro)

distancia_km(lonlat[i, 1], lonlat[i, 2], lonlat[melhor, 1], lonlat[melhor, 2])

#+ fig.width=6.5, fig.height=5
# O mapa dessa distância: para a população do exemplo, quanto o futuro de cada lugar difere da composição que ela tem hoje.
camada <- rast(posicoes[[1]], vals = NA)

camada[celulas$cell] <- d_futuro

plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), main = "O futuro de cada lugar, visto pela população do exemplo", cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

plot(st_geometry(paises), border = "grey30", lwd = 0.4, add = TRUE)

arrows(celulas$x[i], celulas$y[i], celulas$x[melhor], celulas$y[melhor], length = 0.1, lwd = 2)

points(celulas$x[i], celulas$y[i], pch = 21, bg = cores_grupos[classified_ind$kmeans_2[exemplo_frente]], cex = 1.6)

#' O mapa acima é o de uma única população (localidade), a do exemplo. Para cada lugar da área, ele mostra a distância entre a composição que essa população (localidade) tem hoje e a composição esperada naquele lugar no futuro. Na célula da própria população (localidade), destacada em azul, essa distância é de `r round(d_futuro[i], 2)`, que é o desajuste local dela. O menor valor de todo o mapa é `r round(min(d_futuro), 2)` e fica a cerca de `r round(distancia_km(lonlat[i, 1], lonlat[i, 2], lonlat[melhor, 1], lonlat[melhor, 2]) / 100) * 100` km em linha reta, na costa das Guianas, e é para lá que a seta aponta. Esse é o melhor lugar para esta população (localidade), e não necessariamente para as outras, porque cada população (localidade) parte de uma composição diferente, tem o seu próprio mapa e pode ter o seu melhor lugar em outro ponto. Lida ao pé da letra, a conta diz que a combinação de genes e clima dessa população (localidade) não desaparece do mapa, mas muda de lugar, para muito longe.
#'
#' ## Todas as células
#'
#' Agora o mesmo para cada célula da área, e também o caminho contrário (desajuste reverso). Calculamos ainda uma versão do desajuste para a frente com limite de distância, em que a população (localidade) só pode procurar lugares a até 100 km. O limite é apenas um chute (talvez otimista, não sei) do quanto as populações (localidades) seriam capazes de se deslocar até o final do século. O próximo roteiro trata a dispersão com mais cuidado.

limite_km <- 100

# Para ver o efeito do limite, guardamos também os desajustes para a frente e reverso com três limites de distância.
limites_km <- c(100, 500, 1000)

n_celulas <- nrow(celulas)

desajuste_local <- rep(NA, n_celulas)

desajuste_frente <- rep(NA, n_celulas)

desajuste_frente_limite <- rep(NA, n_celulas)

desajuste_reverso <- rep(NA, n_celulas)

frente_por_limite <- matrix(NA, n_celulas, length(limites_km))

reverso_por_limite <- matrix(NA, n_celulas, length(limites_km))

onde_frente <- rep(NA, n_celulas)

km_frente <- rep(NA, n_celulas)

# O laço passa por todas as células. Leva cerca de um minuto.
for (i in 1:n_celulas) {

  # Da composição de hoje da célula i para o futuro de todas as células.
  d_futuro <- sqrt((futuro[, 1] - hoje[i, 1])^2 + (futuro[, 2] - hoje[i, 2])^2)

  # Do futuro da célula i para a composição de hoje de todas as células.
  d_hoje <- sqrt((hoje[, 1] - futuro[i, 1])^2 + (hoje[, 2] - futuro[i, 2])^2)

  km <- distancia_km(lonlat[i, 1], lonlat[i, 2], lonlat[, 1], lonlat[, 2])

  desajuste_local[i] <- d_futuro[i]

  desajuste_frente[i] <- min(d_futuro)

  desajuste_frente_limite[i] <- min(d_futuro[km <= limite_km])

  desajuste_reverso[i] <- min(d_hoje)

  for (l in 1:length(limites_km)) {
    frente_por_limite[i, l] <- min(d_futuro[km <= limites_km[l]])
    reverso_por_limite[i, l] <- min(d_hoje[km <= limites_km[l]])
  }

  onde_frente[i] <- which.min(d_futuro)

  km_frente[i] <- km[onde_frente[i]]
}

# Resumo das quatro medidas e da distância até o melhor lugar.
summary(data.frame(local = desajuste_local, frente = desajuste_frente, frente_ate_100_km = desajuste_frente_limite, reverso = desajuste_reverso, km_ate_o_melhor_lugar = km_frente))

# De volta para o mapa. O desajuste para a frente sem limite de distância fica perto de zero em quase toda a área, e um mapa dele seria quase todo de uma cor só; por isso vão para o mapa as outras três medidas.
medidas <- list("Local" = desajuste_local, "Para a frente, até 100 km" = desajuste_frente_limite, "Reverso" = desajuste_reverso)

#+ fig.width=11, fig.height=4.2
par(mfrow = c(1, 3))

for (medida in names(medidas)) {

  camada <- rast(posicoes[[1]], vals = NA)

  camada[celulas$cell] <- medidas[[medida]]

  # A mesma escala de cores nos três mapas, a do desajuste local.
  plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(desajuste_local)), main = medida, cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))

  contexto()
}

par(mfrow = c(1, 1))

#' Os três mapas usam a mesma escala de cores, e em todos uma cor mais escura é um desajuste maior.
#'
#' - **Local**: o mapa de desajuste da RDA do começo do roteiro com mediana de `r round(median(desajuste_local), 1)`.
#' - **Para a frente até 100 km**: quase igual ao local com mediana de `r round(median(desajuste_frente_limite), 1)`. Por perto não há para onde ir, indicando que a mudança do clima tem um padrão espacial largo, e andar 100 km muda pouco o clima que se encontra.
#' - **Reverso**: baixo em quase toda a área, com mediana de `r round(median(desajuste_reverso), 2)`. Para o clima futuro de quase todo lugar existe hoje, em algum ponto da área, uma população (localidade) cuja composição combina com ele. As manchas de valores mais altos são lugares cujo clima futuro não tem equivalente entre as composições de hoje.
#'
#' E se o limite de distância fosse maior? O painel abaixo mostra o desajuste para a frente, na linha de cima, e o reverso, na linha de baixo, quando a busca é limitada a 100, 500 e 1.000 km.

#+ fig.width=11, fig.height=8
par(mfrow = c(2, 3))

for (medida in c("Para a frente", "Reverso")) {
  for (l in 1:length(limites_km)) {
    camada <- rast(posicoes[[1]], vals = NA)
    if (medida == "Para a frente") camada[celulas$cell] <- frente_por_limite[, l]
    if (medida == "Reverso") camada[celulas$cell] <- reverso_por_limite[, l]
    # A mesma escala de cores do painel anterior, a do desajuste local.
    plot(camada, col = hcl.colors(100, "YlOrRd", rev = TRUE), range = c(0, max(desajuste_local)), main = paste0(medida, ", até ", format(limites_km[l], big.mark = "."), " km"), cex.main = 0.95, axes = FALSE, mar = c(1, 1, 2.5, 4))
    contexto()
  }
}

par(mfrow = c(1, 1))

# Mediana de cada medida em cada limite de distância.
medianas_por_limite <- rbind(frente = apply(frente_por_limite, 2, median), reverso = apply(reverso_por_limite, 2, median))

colnames(medianas_por_limite) <- paste0("ate_", limites_km, "_km")

round(medianas_por_limite, 2)

#' Com a busca limitada a 100 km, os dois mapas são quase iguais ao do desajuste local. Com 500 km, o desajuste para a frente cai a quase zero no norte e no leste da área e continua alto no oeste e no sul, com mediana de `r round(medianas_por_limite["frente", 2], 1)`. Com 1.000 km a mediana cai para `r round(medianas_por_limite["frente", 3], 2)` e sobra uma faixa de valores altos no sudoeste, onde estão as populações (localidades) do grupo 1. O desajuste reverso diminui de forma mais espalhada, com mediana de `r round(medianas_por_limite["reverso", 2], 1)` a 500 km e de `r round(medianas_por_limite["reverso", 3], 2)` a 1.000 km. Ou seja, para a maior parte da área existe uma composição que combina com o clima futuro a algumas centenas de quilômetros, e é no oeste e no sudoeste que nem uma busca de 1.000 km resolve. Esses limites de distância não são uma previsão de dispersão, e servem só para mostrar o quanto o resultado depende de até onde se procura.
#'
#' E o desajuste para a frente sem limite de distância? A mediana de todos os valores no mapa é de `r round(median(desajuste_frente), 2)`, quase zero. Não quer dizer que está tudo bem, apenas indica que, para quase toda composição de hoje, existe em algum lugar da área de ocorrência (a busca é feita só dentro dela) um clima futuro que combina com ela. O que importa, então, é a que distância fica esse lugar. Em linha reta, a distância mediana até ele é de `r format(round(median(km_frente) / 100) * 100, big.mark = ".", decimal.mark = ",")` km, e uma composição que só encontra o seu clima a mais de mil quilômetros não está, na prática, a salvo.
#'
#' Duas ressalvas próprias desta análise. O espaço em que as distâncias são medidas tem só dois eixos, e em duas dimensões é fácil achar um ponto parecido, e com mais eixos, ou com outro método, os desajustes para a frente e reverso seriam maiores. E o melhor lugar é procurado só dentro da área de ocorrência e escolhido só pela composição dos SNPs candidatos: nada garante que ele tenha habitat para a espécie, e lugares fora da área atual não entram na busca. Para incluí-los, basta trocar a área usada no recorte, no começo desta seção.
#'
#' Juntando tudo: segundo este modelo, o que falta no futuro não são composições genéticas adequadas dentro da espécie, e sim elas estarem no lugar certo, o que nos leva a modelar a dispersão das populações (localidades). É um resultado que conversa com o de [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860), em que o resgate evolutivo depende de os genótipos adaptados conseguirem se dispersar até onde serão favorecidos.
#'
#' ## As quatro medidas nas populações amostradas
#'
#' Para fechar a seção, olhamos as quatro medidas no lugar de cada população (localidade) amostrada e a mediana de cada uma por genótipo.

# Para cada população: a célula em que ela está, as quatro medidas e a distância até o melhor lugar no futuro.
celula_pop <- rep(NA, nrow(Coordinates))

for (p in 1:nrow(Coordinates)) {
  celula_pop[p] <- which.min((celulas$x - Coordinates$long[p])^2 + (celulas$y - Coordinates$lat[p])^2)
}

TAB_frente <- data.frame(loc_id = Coordinates$loc_id, grupo = classified_ind$kmeans_2, local = desajuste_local[celula_pop], frente = desajuste_frente[celula_pop], frente_ate_100_km = desajuste_frente_limite[celula_pop], reverso = desajuste_reverso[celula_pop], km = km_frente[celula_pop])

head(TAB_frente)

# Mediana de cada medida por genótipo adaptado ao clima.
aggregate(cbind(local, frente, frente_ate_100_km, reverso, km) ~ grupo, data = TAB_frente, FUN = function(x) round(median(x), 2))

#' A tabela acima, com a mediana de cada medida por genótipo, mostra que os dois grupos estão na mesma situação, mais grave no grupo 1: desajuste local alto, quase nenhum alívio a até 100 km, e um lugar que combina só a mais de mil quilômetros. Ninguém espera que um lagarto percorra mil quilômetros em oitenta anos. A utilidade dessas medidas é outra: elas separam duas perguntas que o desajuste local mistura. Uma é se a composição adequada ao clima futuro existe em algum lugar da espécie. A outra é se ela consegue chegar aonde seria necessária. A segunda depende de dispersão, de fluxo gênico e de habitat no caminho, e é o assunto do próximo roteiro.
#'
#' # O que o desajuste diz e o que não diz
#'
#' O desajuste genômico é fácil de calcular e de mapear, e por isso mesmo é fácil de ler demais. Algumas ressalvas, que valem para os três métodos:
#'
#' - **Ele supõe que a associação de hoje é adaptação.** Os candidatos são SNPs cuja frequência acompanha o clima. Se parte deles acompanha o clima por outro motivo (história demográfica, isolamento por distância), o desajuste herda o erro.
#' - **Ele troca espaço por tempo.** A relação entre clima e frequência foi medida entre lugares, hoje. Usá-la para prever o futuro supõe que a mesma relação vale ao longo do tempo no mesmo lugar.
#' - **O desajuste local não inclui o que a população (localidade) pode fazer.** Plasticidade, dispersão para lugares mais adequados, fluxo gênico trazendo alelos de outras populações (localidades) e variação genética já presente não entram na conta. Uma população (localidade) com desajuste alto e muita variação pode responder melhor que uma com desajuste baixo e nenhuma.
#' - **Ele depende dos SNPs e das variáveis escolhidos.** A página [Comparar os conjuntos de SNPs candidatos](alt_conjuntos_snps.html) mostra o quanto o índice adaptativo muda com o conjunto de candidatos; o desajuste muda junto.
#' - **Ele extrapola.** Onde o clima do futuro não tem equivalente entre as populações (localidades) amostradas hoje, os três métodos estendem para fora dos dados uma relação medida dentro deles.
#' - **O valor não tem unidade biológica direta.** Não há um limite acima do qual a população (localidade) está em risco. O uso mais seguro é relativo: comparar regiões, populações (localidades) e cenários. [Rellstab et al. (2021)](https://doi.org/10.1111/eva.13205) discutem essas limitações e o que seria preciso para validar a medida, enquanto [Gain et al. (2023)](https://doi.org/10.1093/molbev/msad140) mostram em que condições ela se relaciona com a perda de aptidão.
#'
#' # O que foi gravado e o que vem depois
#'
#' Para terminar, gravamos os mapas e a tabela de desajuste.

# Os mapas de desajuste, um arquivo por cenário, com uma camada por método.
for (cenario in cenarios) {
  arquivo <- file.path(out_dir, paste0("desajuste_genomico_", cenario, ".tif"))
  writeRaster(desajuste[[cenario]], arquivo, overwrite = TRUE)
  cat("Salvo em: ", arquivo, "\n", sep = "")
}

# O desajuste no lugar de cada população, em tabela, para abrir fora do R.
write.csv(TAB_pop, file.path(out_dir, "desajuste_populacoes.csv"), row.names = FALSE)

cat("Salvo em: ", file.path(out_dir, "desajuste_populacoes.csv"), "\n", sep = "")

#' O desajuste mede quanto a relação entre genes e clima seria perturbada em cada lugar. Ele não diz se a espécie vai continuar encontrando clima adequado, nem se os genótipos de um lugar conseguem chegar a outro. Essas são as perguntas do próximo roteiro, em preparação, que segue o que foi feito em Azevedo et al. (2024): modelos de distribuição para cada genótipo adaptado ao clima, projeção para o futuro e dispersão.
#'
#' # Referências
#'
#' Azevedo, J. A. R., Faurby, S., Colli, G. R., Antonelli, A., & Werneck, F. P. (2024). Deforestation limits evolutionary rescue under climate change in Amazonian lizards. *Diversity and Distributions*, 30(7), e13860. <https://doi.org/10.1111/ddi.13860>
#'
#' Capblancq, T., & Forester, B. R. (2021). Redundancy analysis: A Swiss Army Knife for landscape genomics. *Methods in Ecology and Evolution*, 12(12), 2298-2309. <https://doi.org/10.1111/2041-210X.13722>
#'
#' Capblancq, T., Fitzpatrick, M. C., Bay, R. A., Exposito-Alonso, M., & Keller, S. R. (2020). Genomic prediction of (mal)adaptation across current and future climatic landscapes. *Annual Review of Ecology, Evolution, and Systematics*, 51, 245-269. <https://doi.org/10.1146/annurev-ecolsys-020720-042553>
#'
#' Ellis, N., Smith, S. J., & Pitcher, C. R. (2012). Gradient forests: calculating importance gradients on physical predictors. *Ecology*, 93(1), 156-168. <https://doi.org/10.1890/11-0252.1>
#'
#' Fitzpatrick, M. C., & Keller, S. R. (2015). Ecological genomics meets community-level modelling of biodiversity: mapping the genomic landscape of current and future environmental adaptation. *Ecology Letters*, 18(1), 1-16. <https://doi.org/10.1111/ele.12376>
#'
#' Gain, C., Rhoné, B., Cubry, P., Salazar, I., Forbes, F., Vigouroux, Y., Jay, F., & François, O. (2023). A quantitative theory for genomic offset statistics. *Molecular Biology and Evolution*, 40(6), msad140. <https://doi.org/10.1093/molbev/msad140>
#'
#' Gougherty, A. V., Keller, S. R., & Fitzpatrick, M. C. (2021). Maladaptation, migration and extirpation fuel climate change risk in a forest tree species. *Nature Climate Change*, 11(2), 166-171. <https://doi.org/10.1038/s41558-020-00968-6>
#'
#' Rellstab, C., Dauphin, B., & Exposito-Alonso, M. (2021). Prospects and limitations of genomic offset in conservation management. *Evolutionary Applications*, 14(5), 1202-1212. <https://doi.org/10.1111/eva.13205>
