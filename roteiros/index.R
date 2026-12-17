#' ---
#' title: "Genômica da paisagem em organismos terrestres"
#' subtitle: "Um tutorial passo a passo, da estrutura genética à associação entre genoma e ambiente"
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
#' <a href="https://github.com/inct-gb"><img src="figuras/logo_inct_gb.png" alt="INCT Genômica da Biodiversidade (INCT-GB)" class="logo-inct-topo"></a>
#'
#' # Apresentação
#'
#' Este tutorial mostra, passo a passo, como fazer análises de genômica da paisagem em organismos terrestres. Ele foi desenvolvido com base no artigo de [Azevedo et al. (2024)](https://doi.org/10.1111/ddi.13860) e usa como exemplo um lagarto terrestre das florestas da Amazônia e do norte da Mata Atlântica, *Kentropyx calcarata*. Cada roteiro é um script de R comentado. As páginas mostram o mesmo script com o texto completo, as figuras e os resultados. Os scripts e os dados estão no [repositório](https://github.com/josue-azevedo/GenomicaDaPaisagem).
#'
#' ![](figuras/introducao_amostragem.png)
#'
#' # O passo a passo
#'
#' A partir da tabela de SNPs (que podem ter vindo do sequenciamento de genomas completos ou de métodos de representação reduzida, como o RAD-seq), o tutorial segue esta sequência. Os quatro primeiros passos já têm roteiro; o último está em preparação.
#'
#' ![](figuras/fluxo_geral_0.svg)
#'
#' Um resumo de cada roteiro. Cada item leva direto à parte correspondente da página.
#'
#' ## [Roteiro 1. Estrutura genética](01_estrutura_genetica.html)
#'
#' Dos SNPs aos grupos genéticos. É a base de tudo o que vem depois: os grupos e os eixos de variação genética daqui entram como controle nas análises com o clima.
#'
#' 1. [Os arquivos](01_estrutura_genetica.html#os-arquivos): o que há na pasta de dados e de onde vem a matriz de SNPs (iPyrad, VCF, VCFtools).
#' 2. [Ler a tabela de SNPs](01_estrutura_genetica.html#ler-a-tabela-de-snps): a matriz 012, com indivíduos nas linhas e SNPs nas colunas.
#' 3. [Dados faltantes](01_estrutura_genetica.html#dados-faltantes): quanto falta por indivíduo e por SNP, e o filtro aplicado.
#' 4. [Coordenadas dos indivíduos](01_estrutura_genetica.html#coordenadas-dos-indivíduos): ligar cada amostra ao lugar onde foi coletada.
#' 5. [Estrutura genética com o sNMF](01_estrutura_genetica.html#estrutura-genética-com-o-snmf): quantos grupos genéticos existem e quanto de cada grupo há em cada indivíduo.
#' 6. [A estrutura genética no mapa](01_estrutura_genetica.html#a-estrutura-genética-no-mapa): gráficos de pizza por localidade e por indivíduo.
#' 7. [Outra forma de ver a estrutura: PCA](01_estrutura_genetica.html#outra-forma-de-ver-a-estrutura-pca): os eixos principais da variação genética, no gráfico e no mapa.
#'
#' ## [Roteiro 2. Associação genoma-ambiente](02_associacao_genoma_ambiente.html)
#'
#' Quais SNPs variam junto com o clima, depois de descontada a estrutura neutra. Dois métodos, a RDA e o LFMM, e só o que os dois apontam segue adiante.
#'
#' 1. [Preencher os dados faltantes](02_associacao_genoma_ambiente.html#preencher-os-dados-faltantes): imputação com base nos grupos do sNMF.
#' 2. [Das amostras às populações](02_associacao_genoma_ambiente.html#das-amostras-às-populações): frequência dos alelos por localidade e filtro de alelos raros.
#' 3. [O clima](02_associacao_genoma_ambiente.html#o-clima): o que é um raster, de onde vêm os dados e como extrair o clima de cada população.
#' 4. [Quais variáveis usar](02_associacao_genoma_ambiente.html#quais-variáveis-usar): correlação, VIF e os critérios biológicos da escolha.
#' 5. [A estrutura neutra como covariável](02_associacao_genoma_ambiente.html#a-estrutura-neutra-como-covariável): os eixos da PCA que entram como controle.
#' 6. [O que o clima explica sozinho](02_associacao_genoma_ambiente.html#o-que-o-clima-explica-sozinho): seleção passo a passo das variáveis e partição da variância.
#' 7. [RDA](02_associacao_genoma_ambiente.html#o-modelo-final): o modelo final e os SNPs candidatos.
#' 8. [LFMM](02_associacao_genoma_ambiente.html#lfmm): fatores latentes, fator de inflação genômica e SNPs candidatos.
#' 9. [Os candidatos dos dois métodos](02_associacao_genoma_ambiente.html#os-candidatos-dos-dois-métodos): a interseção, no gráfico de Manhattan e no espaço da RDA.
#' 10. [Como é um SNP candidato no mapa](02_associacao_genoma_ambiente.html#como-é-um-snp-candidato-no-mapa): a frequência de alguns candidatos em cada localidade.
#'
#' ## [Roteiro 3. Mapeando genótipos adaptados ao clima](03_genotipos_adaptados_ao_clima.html)
#'
#' O que os SNPs candidatos dizem em conjunto: os eixos da variação genética associada ao clima, a previsão dessa variação para o mapa inteiro e os grupos de populações com composições parecidas. Este roteiro ainda está em revisão.
#'
#' 1. [A RDA só com os SNPs candidatos](03_genotipos_adaptados_ao_clima.html#a-rda-só-com-os-snps-candidatos): como os candidatos, juntos, respondem ao clima.
#' 2. [O índice adaptativo](03_genotipos_adaptados_ao_clima.html#o-índice-adaptativo): a composição genética adaptativa prevista para cada célula do mapa.
#' 3. [Genótipos adaptados ao clima](03_genotipos_adaptados_ao_clima.html#genótipos-adaptados-ao-clima): agrupar as populações com k-means e ver os grupos no mapa e no clima.
#'
#' ## [Roteiro 4. Desajuste genômico sob o clima futuro](04_desajuste_genomico.html)
#'
#' Quanto a relação entre os SNPs candidatos e o clima seria perturbada pelo clima previsto para o fim do século, em cada lugar do mapa. Três métodos, comparados lado a lado. Este roteiro ainda está em revisão.
#'
#' 1. [O clima do futuro](04_desajuste_genomico.html#o-clima-do-futuro): os cenários e quanto cada variável muda.
#' 2. [A ideia do desajuste, em um desenho](04_desajuste_genomico.html#a-ideia-do-desajuste-em-um-desenho): a conta feita à mão para uma população, no espaço da RDA.
#' 3. [Desajuste com a RDA](04_desajuste_genomico.html#desajuste-com-a-rda), [com o Gradient Forest](04_desajuste_genomico.html#desajuste-com-o-gradient-forest) e [com o genetic gap](04_desajuste_genomico.html#desajuste-com-o-genetic-gap): o mesmo conceito por três caminhos.
#' 4. [Os três métodos lado a lado](04_desajuste_genomico.html#os-três-métodos-lado-a-lado): mapas, correlações e onde os três concordam.
#' 5. [O desajuste das populações amostradas](04_desajuste_genomico.html#o-desajuste-das-populações-amostradas): a comparação entre os genótipos adaptados ao clima.
#' 6. [Para onde ir?](04_desajuste_genomico.html#para-onde-ir-desajuste-local-para-a-frente-e-reverso): os desajustes local, para a frente e reverso, e a distância até o lugar em que cada população encontraria o clima que combina com ela.
#' 7. [O que o desajuste diz e o que não diz](04_desajuste_genomico.html#o-que-o-desajuste-diz-e-o-que-não-diz): as ressalvas.
#'
#' ## [Roteiro 5. Distribuição dos genótipos e dispersão](05_distribuicao_e_dispersao.html)
#'
#' Onde cada genótipo encontra clima adequado hoje e no futuro, se ele consegue chegar lá, e quanto do que um genótipo perde o outro resgata. Primeiro esboço.
#'
#' 1. [A que genótipo pertence cada registro](05_distribuicao_e_dispersao.html#a-que-genótipo-pertence-cada-registro): dos registros de ocorrência aos genótipos.
#' 2. [Um modelo de distribuição por genótipo](05_distribuicao_e_dispersao.html#um-modelo-de-distribuição-por-genótipo): Maxent, avaliação e mapa de presença.
#' 3. [Dispersão](05_distribuicao_e_dispersao.html#dispersão): uma simulação curta, com a floresta como barreira.
#' 4. [Resgate evolutivo](05_distribuicao_e_dispersao.html#resgate-evolutivo): a área que um genótipo perde e o outro ocupa.
#' 5. [O que muda em relação ao artigo](05_distribuicao_e_dispersao.html#o-que-muda-em-relação-ao-artigo): as simplificações do roteiro.
#'
#' O próximo roteiro (distribuição, dispersão e resgate evolutivo) está em preparação.
#'
#' Dentro de cada roteiro há links discretos para páginas de alternativa, que mostram outros caminhos para alguns passos (outro método, outra forma de fazer o mapa, outra forma de preparar os dados). Elas ficam nos pontos do roteiro em que fazem sentido, e várias ainda estão em construção.
#'
#' # Como citar
#'
#' O tutorial se baseia neste artigo. Se ele for útil no seu trabalho, cite:
#'
#' Azevedo, J. A. R., Faurby, S., Colli, G. R., Antonelli, A., & Werneck, F. P. (2024). Deforestation limits evolutionary rescue under climate change in Amazonian lizards. *Diversity and Distributions*, 30(7), e13860. https://doi.org/10.1111/ddi.13860
#'
#' A parte de análise de redundância segue o tutorial de Capblancq & Forester (2021), que também deve ser citado por quem usar essas análises: Capblancq, T., & Forester, B. R. (2021). Redundancy analysis: A Swiss Army Knife for landscape genomics. *Methods in Ecology and Evolution*, 12(12), 2298-2309. https://doi.org/10.1111/2041-210X.13722
#'
#' # Como usar
#'
#' Baixe o [repositório](https://github.com/josue-azevedo/GenomicaDaPaisagem) inteiro (botão verde "Code", depois "Download ZIP"), abra um roteiro da pasta `roteiros` no RStudio, ajuste a linha `base_dir` para o seu computador e rode bloco a bloco, na ordem dos roteiros.
