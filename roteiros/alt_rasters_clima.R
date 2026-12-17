#' ---
#' title: "Alternativa: preparar os rasters de clima"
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
#' **Página em revisão.** O texto desta página ainda precisa ser conferido por completo pelo autor.
#' :::
#'
#' # Introdução
#'
#' Nos roteiros, os arquivos de clima já chegam prontos na pasta `dados/clima`: o clima de hoje, usado a partir do [roteiro 2](02_associacao_genoma_ambiente.html), e o clima previsto para o fim do século, usado no [roteiro 4](04_desajuste_genomico.html). Esta página mostra de onde eles vêm e como foram preparados, para quem quiser fazer o mesmo com outra espécie, outra área, outras variáveis ou outros cenários.
#'
#' Os dados são do CHELSA, versão 2.1 ([Karger et al. 2017](https://doi.org/10.1038/sdata.2017.122)). O CHELSA oferece as 19 variáveis bioclimáticas para o mundo inteiro, em células de 30 segundos de arco (cerca de 1 km), para o clima recente (1981 a 2010) e para três períodos futuros, em três cenários de emissão e com cinco modelos climáticos globais ([Brun et al. 2022](https://doi.org/10.5194/essd-14-5573-2022) descrevem os períodos, os cenários e os modelos).
#'
#' O problema prático é o tamanho. Cada arquivo global tem de 620 a 690 megabytes. Só para as quatro variáveis do tutorial, em dois cenários e cinco modelos, são 40 arquivos e mais de 18 gigabytes, quase tudo fora da área de estudo. Por isso a página se organiza em torno de uma ideia: **ler do servidor só o pedaço que interessa**, sem baixar os arquivos inteiros.
#'
#' O caminho:
#'
#' 1. Ver o que há na pasta `dados/clima`.
#' 2. Entender como os arquivos do CHELSA são organizados no servidor.
#' 3. Ver, com um exemplo, como é o arquivo do mundo inteiro e o que fazem as funções de cortar (`crop`) e de mascarar (`mask`).
#' 4. Ler só o recorte da área de estudo, direto do servidor.
#' 5. Levar o recorte para a grade do tutorial (projeção, tamanho de célula, máscara).
#' 6. Para o futuro, tirar a média entre os modelos climáticos.
#'
#' Os passos que dependem da internet (2, 4 e 6) aparecem como código de exemplo, sem ser rodado nesta página. Os passos 3 e 5 são rodados de verdade, com dois arquivos pequenos de exemplo que estão na pasta de dados.
#'
#' # Antes de começar

library(terra)   # rasters
library(sf)      # dados vetoriais (pontos, linhas, polígonos)

#+ eval=FALSE
# base_dir é a pasta do projeto, a que contém as pastas "dados" e "roteiros". Troque pelo caminho dela no seu computador.
base_dir <- "C:/Users/SeuNome/Documents/GenomicaDaPaisagem"

# No Mac e no Linux o caminho tem esta forma:
# base_dir <- "/Users/SeuNome/Documents/GenomicaDaPaisagem"

setwd(base_dir)

#+ eval=TRUE

#' # O que há na pasta de clima

list.files(file.path("dados", "clima"))

# O clima de hoje: 19 variáveis bioclimáticas e uma camada de vegetação (NDVI), que não é usada no tutorial.
clima <- rast(file.path("dados", "clima", "bioclim_presente.tif"))

clima

names(clima)

# O clima do futuro: as quatro variáveis usadas nos roteiros, em dois cenários, para 2071 a 2100.
futuro_ssp370 <- rast(file.path("dados", "clima", "bioclim_2071_2100_ssp370.tif"))

futuro_ssp585 <- rast(file.path("dados", "clima", "bioclim_2071_2100_ssp585.tif"))

futuro_ssp585

# Os três arquivos têm a mesma grade.
compareGeom(clima, futuro_ssp370)

compareGeom(clima, futuro_ssp585)

#' Três coisas definem a grade de um raster, e a saída acima mostra as três: a **projeção** (`coord. ref.`), a **extensão** (os limites do mapa) e a **resolução** (o tamanho da célula). Aqui a projeção é a cilíndrica de área igual de Behrmann, com coordenadas em metros, e as células têm 16,7 km de lado. A extensão cobre o norte da América do Sul.
#'
#' Os arquivos são pequenos (menos de 3 megabytes cada), e por isso cabem no repositório. As células de 16,7 km não são uma redução feita para caber: essa é a grade em que os dados de clima do tutorial estão desde o roteiro 2, e é nela que as populações foram definidas. O que não cabe no repositório são os arquivos originais do CHELSA, com células de 1 km para o mundo inteiro.

#+ fig.width=10, fig.height=7.5
# As quatro variáveis do tutorial (colunas) nos três tempos (linhas). Em cada coluna, a escala de cores é a mesma.
paises <- st_transform(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE), crs(clima))

variaveis <- c("bio_4", "bio_5", "bio_15", "bio_18")

tempos <- list("1981-2010" = clima[[variaveis]], "2071-2100, SSP3-7.0" = futuro_ssp370, "2071-2100, SSP5-8.5" = futuro_ssp585)

par(mfrow = c(3, 4))

for (tempo in names(tempos)) {
  for (v in variaveis) {
    limites <- range(c(minmax(clima[[v]]), minmax(futuro_ssp585[[v]])))
    plot(tempos[[tempo]][[v]], range = limites, col = hcl.colors(100, "viridis"), main = paste0(v, ", ", tempo), cex.main = 0.85, axes = FALSE, mar = c(1, 1, 2.5, 4))
    plot(st_geometry(paises), border = "grey20", lwd = 0.3, add = TRUE)
  }
}

par(mfrow = c(1, 1))

#' Cada coluna é uma variável e cada linha é um tempo: o clima recente em cima, e os dois cenários do fim do século embaixo. A bio_4 é a sazonalidade da temperatura, a bio_5 a temperatura máxima do mês mais quente (°C), a bio_15 a sazonalidade da chuva e a bio_18 a chuva do trimestre mais quente (mm). Nas duas variáveis de temperatura, os mapas do futuro são bem mais claros (valores mais altos) em quase toda a área. O roteiro 4 mostra os mapas da diferença.
#'
#' # Como o CHELSA é organizado
#'
#' Os arquivos do CHELSA 2.1 ficam num servidor aberto, e o endereço de cada um segue uma regra fixa. Conhecendo a regra, dá para montar o endereço de qualquer camada sem navegar pelo site.
#'
#' O endereço do servidor é `https://os.unil.cloud.switch.ch/chelsa02/`, e as variáveis bioclimáticas ficam em `chelsa/global/bioclim/`. A partir daí:
#'
#' - **Clima recente**: `bioNN/1981-2010/CHELSA_bioNN_1981-2010_V.2.1.tif`
#' - **Futuro**: `bioNN/PERÍODO/MODELO/CENÁRIO/CHELSA_modelo_CENÁRIO_bioNN_PERÍODO_V.2.1.tif`
#'
#' em que:
#'
#' - `NN` é o número da variável com dois dígitos, de `01` a `19`.
#' - O período é `2011-2040`, `2041-2070` ou `2071-2100`.
#' - O cenário é `ssp126`, `ssp370` ou `ssp585`.
#' - O modelo é um de cinco. O nome aparece em maiúsculas na pasta e em minúsculas no nome do arquivo: `GFDL-ESM4`, `IPSL-CM6A-LR`, `MPI-ESM1-2-HR`, `MRI-ESM2-0` e `UKESM1-0-LL`.
#'
#' Um exemplo completo, a bio_4 de 2071 a 2100 no cenário SSP3-7.0, segundo o modelo GFDL-ESM4:
#'
#' ```
#' https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim/bio04/2071-2100/GFDL-ESM4/ssp370/CHELSA_gfdl-esm4_ssp370_bio04_2071-2100_V.2.1.tif
#' ```
#'
#' Esses endereços foram conferidos em dezembro de 2026. Servidores mudam; se um endereço não funcionar, o caminho é partir da página de downloads do CHELSA ([chelsa-climate.org](https://chelsa-climate.org)).
#'
#' ## As 19 variáveis
#'
#' | Variável | O que é |
#' |---|---|
#' | bio_1 | Temperatura média anual |
#' | bio_2 | Amplitude térmica diária média |
#' | bio_3 | Isotermalidade (bio_2 dividida por bio_7) |
#' | bio_4 | Sazonalidade da temperatura (desvio padrão das médias mensais, vezes 100) |
#' | bio_5 | Temperatura máxima do mês mais quente |
#' | bio_6 | Temperatura mínima do mês mais frio |
#' | bio_7 | Amplitude térmica anual (bio_5 menos bio_6) |
#' | bio_8 | Temperatura média do trimestre mais chuvoso |
#' | bio_9 | Temperatura média do trimestre mais seco |
#' | bio_10 | Temperatura média do trimestre mais quente |
#' | bio_11 | Temperatura média do trimestre mais frio |
#' | bio_12 | Precipitação anual |
#' | bio_13 | Precipitação do mês mais chuvoso |
#' | bio_14 | Precipitação do mês mais seco |
#' | bio_15 | Sazonalidade da precipitação (coeficiente de variação) |
#' | bio_16 | Precipitação do trimestre mais chuvoso |
#' | bio_17 | Precipitação do trimestre mais seco |
#' | bio_18 | Precipitação do trimestre mais quente |
#' | bio_19 | Precipitação do trimestre mais frio |
#'
#' O tutorial usa quatro delas, escolhidas no roteiro 2. Para o futuro, só essas quatro foram preparadas. Quem quiser as 19 só precisa trocar, no código abaixo, a lista de variáveis por `1:19`.
#'
#' # Do mundo à área de estudo: cortar e mascarar
#'
#' Cada arquivo do CHELSA cobre o mundo inteiro. Para ver como ele é sem baixar 600 megabytes, a pasta de dados traz uma versão da bio_4 de 1981 a 2010 com células de meio grau, 60 vezes maiores que as originais. Ela serve só para ilustrar.

mundo <- rast(file.path("dados", "clima", "exemplo_chelsa_bio04_mundo.tif"))

mundo

# A área de estudo do tutorial, em graus: longitude mínima e máxima, latitude mínima e máxima.
area <- ext(-82, -32, -22, 14)

#+ fig.width=9, fig.height=4.6
plot(mundo, main = "bio_4 (sazonalidade da temperatura) no mundo, com a área de estudo em vermelho", cex.main = 0.95)

lines(area, col = "red", lwd = 2)

#' A sazonalidade da temperatura é baixa nos trópicos e cresce muito em direção aos polos. O retângulo vermelho é a área que interessa ao tutorial: uma parte pequena do arquivo. As duas operações básicas para ficar só com ela são cortar e mascarar.

# crop() corta o raster no retângulo.
recorte <- crop(mundo, area)

recorte

# mask() não muda o tamanho do raster: apaga (deixa sem valor) as células que ficam fora de um polígono. Aqui, o polígono é o Brasil.
paises_graus <- vect(st_read(file.path("dados", "mapa_base", "paises.gpkg"), quiet = TRUE))

brasil <- paises_graus[paises_graus$name_pt == "Brasil", ]

mascarado <- mask(recorte, brasil)

#+ fig.width=10, fig.height=4.4
par(mfrow = c(1, 2))

plot(recorte, main = "crop: fica o retângulo", cex.main = 0.95)

lines(paises_graus, col = "grey30", lwd = 0.5)

plot(mascarado, main = "mask: fica só o que está dentro do polígono", cex.main = 0.95)

lines(paises_graus, col = "grey30", lwd = 0.5)

par(mfrow = c(1, 1))

#' À esquerda, o resultado do `crop()`: o retângulo inteiro, com todos os países. À direita, o mesmo raster depois do `mask()` com o polígono do Brasil: o retângulo tem o mesmo tamanho, mas só as células de dentro do Brasil continuam com valor. Na preparação dos arquivos do tutorial, o `crop()` é usado para ficar só com a área de estudo, e o `mask()` para deixar todos os rasters com exatamente as mesmas células vazias, como se vê mais adiante.
#'
#' # Ler só o recorte, direto do servidor
#'
#' Os arquivos do CHELSA estão num formato (GeoTIFF otimizado para a nuvem) que permite ler um pedaço do arquivo sem baixar o resto. No pacote terra, basta pôr `/vsicurl/` na frente do endereço: o arquivo é aberto à distância, e só as células pedidas atravessam a internet.
#'
#' O código abaixo não é rodado nesta página, porque depende da internet e do servidor. Ele foi usado para preparar os arquivos do tutorial. Cada camada levou de 20 a 45 segundos, e o recorte de cada uma ficou com cerca de 27 megabytes, em vez de mais de 600.
#'
#' ```r
#' library(terra)
#'
#' servidor <- "https://os.unil.cloud.switch.ch/chelsa02/chelsa/global/bioclim/"
#'
#' # A área de estudo, em graus: longitude mínima e máxima, latitude mínima e máxima.
#' area <- ext(-82, -32, -22, 14)
#'
#' # Um exemplo com uma camada: a bio_4 do clima recente.
#' endereco <- paste0(servidor, "bio04/1981-2010/CHELSA_bio04_1981-2010_V.2.1.tif")
#'
#' # rast() só abre o arquivo à distância. crop() é que lê as células da área.
#' camada <- crop(rast(paste0("/vsicurl/", endereco)), area)
#'
#' camada
#'
#' plot(camada, main = "bio_4, 1981-2010")
#'
#' # Gravar o recorte no computador, numa pasta fora do projeto.
#' pasta_chelsa <- "CAMINHO/PARA/recortes_chelsa"
#'
#' writeRaster(camada, file.path(pasta_chelsa, "CHELSA_bio04_1981-2010_V.2.1.tif"))
#'
#' # O mesmo para todas as camadas do futuro: quatro variáveis, dois cenários, cinco modelos.
#' variaveis <- c(4, 5, 15, 18)
#'
#' periodo <- "2071-2100"
#'
#' cenarios <- c("ssp370", "ssp585")
#'
#' modelos <- c("GFDL-ESM4", "IPSL-CM6A-LR", "MPI-ESM1-2-HR", "MRI-ESM2-0", "UKESM1-0-LL")
#'
#' for (v in variaveis) {
#'   for (cenario in cenarios) {
#'     for (modelo in modelos) {
#'
#'       # sprintf("%02d", v) escreve o número com dois dígitos: 4 vira "04". tolower() passa o nome do modelo para minúsculas.
#'       bio <- paste0("bio", sprintf("%02d", v))
#'
#'       arquivo <- paste0("CHELSA_", tolower(modelo), "_", cenario, "_", bio, "_", periodo, "_V.2.1.tif")
#'
#'       endereco <- paste0(servidor, bio, "/", periodo, "/", modelo, "/", cenario, "/", arquivo)
#'
#'       # Camadas que já foram baixadas são puladas, para o laço poder ser retomado.
#'       if (file.exists(file.path(pasta_chelsa, arquivo))) {
#'         next
#'       }
#'
#'       camada <- crop(rast(paste0("/vsicurl/", endereco)), area)
#'
#'       writeRaster(camada, file.path(pasta_chelsa, arquivo))
#'
#'       cat("Salvo em: ", file.path(pasta_chelsa, arquivo), "\n", sep = "")
#'     }
#'   }
#' }
#' ```
#'
#' Quem preferir baixar os arquivos inteiros pode usar os mesmos endereços no navegador ou em `download.file()`. O resultado final é o mesmo; o que muda é o tempo e o espaço em disco.
#'
#' # Do recorte à grade do tutorial
#'
#' O recorte que vem do CHELSA está em graus e em células de 1 km. A grade do tutorial é outra: projeção de área igual, células de 16,7 km. Levar um raster de uma grade para outra tem três partes, e aqui elas são rodadas de verdade, com um pedaço pequeno da bio_4 do clima recente, do centro da Amazônia, que está na pasta de dados.

# O recorte de exemplo: bio_4 de 1981 a 2010, como vem do CHELSA.
exemplo <- rast(file.path("dados", "clima", "exemplo_chelsa_bio04_1981_2010.tif"))

exemplo

# O raster do tutorial serve de molde: é para a grade dele que o recorte vai.
molde <- clima[["bio_4"]]

#+ fig.width=6, fig.height=4.6
plot(exemplo, main = "bio_4 no CHELSA: graus, células de 1 km", cex.main = 0.95)

# As divisas dos estados e os rios principais, para localizar o recorte.
estados <- vect(st_read(file.path("dados", "mapa_base", "estados.gpkg"), quiet = TRUE))

rios <- vect(st_read(file.path("dados", "mapa_base", "rios.gpkg"), quiet = TRUE))

lines(rios, col = "steelblue", lwd = 0.8)

lines(estados, col = "grey20", lwd = 1)

#' São 600 por 720 células, cada uma com 30 segundos de arco. O recorte fica no centro da Amazônia, em torno do encontro do rio Madeira com o Amazonas. Os rios aparecem em azul, e as linhas escuras são as divisas dos estados. Agora a mudança de grade.

# project() leva o raster para a projeção, a extensão e o tamanho de célula do molde. Como cada célula nova cobre centenas de células originais, method = "average" faz a célula nova receber a média delas.
exemplo_grade <- project(exemplo, molde, method = "average")

exemplo_grade

# O resultado tem a extensão inteira do molde, quase toda vazia. trim() tira as bordas vazias, só para o mapa.
exemplo_grade <- trim(exemplo_grade)

# O mesmo pedaço no raster do tutorial, para comparar.
molde_recorte <- crop(molde, exemplo_grade)

#+ fig.width=10, fig.height=4.4
par(mfrow = c(1, 2))

plot(exemplo_grade, main = "O recorte, levado para a grade do tutorial", cex.main = 0.95)

lines(project(estados, crs(molde)), col = "grey20", lwd = 1)

plot(molde_recorte, main = "O raster do tutorial, no mesmo lugar", cex.main = 0.95)

lines(project(estados, crs(molde)), col = "grey20", lwd = 1)

par(mfrow = c(1, 1))

# Os dois têm de ser quase iguais, célula a célula.
comparacao <- na.omit(cbind(recorte = values(exemplo_grade)[, 1], tutorial = values(molde_recorte)[, 1]))

nrow(comparacao)

round(cor(comparacao[, "recorte"], comparacao[, "tutorial"]), 4)

summary(comparacao[, "recorte"] - comparacao[, "tutorial"])

#+ fig.width=4.6, fig.height=4.6
plot(comparacao[, "tutorial"], comparacao[, "recorte"], pch = 16, cex = 0.5, col = "grey30", xlab = "bio_4 no raster do tutorial", ylab = "bio_4 do recorte, na grade do tutorial")

abline(0, 1, col = "red")

#' Nas `r nrow(comparacao)` células do recorte, a correlação entre os dois é de `r format(round(cor(comparacao[, 1], comparacao[, 2]), 4), decimal.mark = ",")`, e os pontos caem sobre a linha vermelha, que marca a igualdade. As diferenças são pequenas para uma variável que vai de `r round(min(comparacao[, "tutorial"]))` a `r round(max(comparacao[, "tutorial"]))` nessa área, e as maiores ficam na borda do recorte, onde a célula nova só é coberta em parte pelo pedaço de exemplo. Isso confirma duas coisas: que a função faz o que se espera, e que o raster do tutorial é mesmo o CHELSA de 1981 a 2010 levado para esta grade.
#'
#' A terceira parte é a máscara: deixar sem valor, no raster novo, as mesmas células que estão sem valor no molde (o mar, por exemplo). Com isso, todos os arquivos têm exatamente as mesmas células com dado, o que evita surpresas na hora de fazer contas entre eles.

exemplo_grade <- mask(exemplo_grade, molde_recorte)

#' Juntando as três partes, a função que leva qualquer camada do CHELSA para a grade do tutorial fica assim:
#'
#' ```r
#' para_a_grade <- function(arquivo, molde) {
#'
#'   camada <- rast(arquivo)
#'
#'   # Projeção, extensão e tamanho de célula do molde; cada célula nova é a média das originais.
#'   camada <- project(camada, molde, method = "average")
#'
#'   # Sem valor onde o molde não tem valor.
#'   mask(camada, molde[[1]])
#' }
#' ```
#'
#' ## E para começar do zero, sem um molde?
#'
#' Aqui o molde já existia. Num estudo novo, o primeiro raster é que define a grade. O molde pode ser criado vazio, escolhendo a projeção, a extensão e o tamanho da célula:
#'
#' ```r
#' # A extensão da área de estudo, passada de graus para a projeção de Behrmann, e uma grade vazia com células de 16,7 km.
#' behrmann <- "+proj=cea +lat_ts=30 +lon_0=0 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
#'
#' area_m <- ext(project(as.polygons(ext(-82, -32, -22, 14), crs = "EPSG:4326"), behrmann))
#'
#' # O terra ajusta de leve o tamanho da célula para caber um número inteiro de células na extensão.
#' molde <- rast(area_m, resolution = 16700, crs = behrmann)
#'
#' molde
#' ```
#'
#' O tamanho da célula é uma decisão do estudo. Ele define o que conta como uma população (indivíduos na mesma célula) e deve ser compatível com a precisão das coordenadas e com a escala em que se espera que o clima atue sobre a espécie.
#'
#' # O futuro: a média entre os modelos
#'
#' Cada modelo climático global dá uma previsão diferente. Em vez de escolher um, o tutorial usa a média dos cinco, para cada variável e cada cenário. O código abaixo, também de exemplo, parte dos recortes gravados no passo anterior e produz os arquivos que estão em `dados/clima`.
#'
#' ```r
#' molde <- rast(file.path("dados", "clima", "bioclim_presente.tif"))
#'
#' for (cenario in cenarios) {
#'
#'   camadas_cenario <- list()
#'
#'   for (v in variaveis) {
#'
#'     # Os arquivos dessa variável e desse cenário: um por modelo climático.
#'     arquivos_v <- list.files(pasta_chelsa, pattern = paste0("_", cenario, "_bio", sprintf("%02d", v), "_", periodo, "_"), full.names = TRUE)
#'
#'     # Levar cada um para a grade e juntar num raster com uma camada por modelo.
#'     modelos_v <- rast(lapply(arquivos_v, para_a_grade, molde = molde))
#'
#'     # A média entre os modelos, célula a célula.
#'     media <- mean(modelos_v, na.rm = TRUE)
#'
#'     names(media) <- paste0("bio_", v)
#'
#'     camadas_cenario[[paste0("bio_", v)]] <- media
#'   }
#'
#'   arquivo_saida <- file.path("dados", "clima", paste0("bioclim_2071_2100_", cenario, ".tif"))
#'
#'   writeRaster(rast(camadas_cenario), arquivo_saida, overwrite = TRUE)
#'
#'   cat("Salvo em: ", arquivo_saida, "\n", sep = "")
#' }
#' ```
#'
#' A média esconde a discordância entre os modelos. Num estudo em que o futuro é o resultado principal, vale guardar também cada modelo em separado e mostrar quanto as conclusões mudam de um para outro.
#'
#' Uma conferência que vale sempre fazer: aplicar a mesma função a uma camada do clima recente e comparar com o raster do presente que já se tem, como no exemplo acima. Se os dois não baterem, há alguma diferença de versão, de unidade ou de período entre os arquivos, e ela precisa ser resolvida antes de comparar presente e futuro.
#'
#' # CHELSA ou WorldClim?
#'
#' A alternativa mais usada ao CHELSA é o WorldClim ([Fick & Hijmans 2017](https://doi.org/10.1002/joc.5086)), com as mesmas 19 variáveis. As duas bases partem de dados e métodos diferentes e não dão exatamente os mesmos valores, sobretudo para a chuva em regiões com poucas estações meteorológicas, como a Amazônia. O mais importante é não misturar: presente e futuro têm de vir da mesma base e da mesma versão, porque a diferença entre duas bases pode ser do tamanho da mudança climática que se quer medir.
#'
#' [Voltar ao roteiro 2](02_associacao_genoma_ambiente.html) · [Voltar ao roteiro 4](04_desajuste_genomico.html)
#'
#' # Referências
#'
#' Brun, P., Zimmermann, N. E., Hari, C., Pellissier, L., & Karger, D. N. (2022). Global climate-related predictors at kilometer resolution for the past and future. *Earth System Science Data*, 14(12), 5573-5603. <https://doi.org/10.5194/essd-14-5573-2022>
#'
#' Fick, S. E., & Hijmans, R. J. (2017). WorldClim 2: new 1-km spatial resolution climate surfaces for global land areas. *International Journal of Climatology*, 37(12), 4302-4315. <https://doi.org/10.1002/joc.5086>
#'
#' Karger, D. N., Conrad, O., Böhner, J., Kawohl, T., Kreft, H., Soria-Auza, R. W., Zimmermann, N. E., Linder, H. P., & Kessler, M. (2017). Climatologies at high resolution for the earth's land surface areas. *Scientific Data*, 4, 170122. <https://doi.org/10.1038/sdata.2017.122>
