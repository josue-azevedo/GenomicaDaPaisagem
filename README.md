# Genômica da paisagem com *Kentropyx calcarata*

**O tutorial completo, com texto, figuras e resultados, está no site: [josue-azevedo.github.io/GenomicaDaPaisagem](https://josue-azevedo.github.io/GenomicaDaPaisagem/)**

Este repositório guarda os scripts de R e os dados do tutorial. O site mostra os mesmos scripts rodados do início ao fim. O melhor caminho é ler o site e ir rodando o script correspondente no seu computador.

O tutorial refaz, passo a passo, as análises de genômica da paisagem de [Azevedo et al. (2024, *Diversity and Distributions*)](https://doi.org/10.1111/ddi.13860) com o lagarto *Kentropyx calcarata*: da tabela de SNPs aos grupos genéticos e aos SNPs associados ao clima.

**Versão de teste, em construção.**

![Onde ocorre Kentropyx calcarata e de onde vêm os dados](roteiros/figuras/introducao_amostragem.png)

# O passo a passo

A partir da tabela de SNPs, o tutorial segue esta sequência. Os dois primeiros passos já têm roteiro; os outros estão em preparação.

![Sequência do tutorial](roteiros/figuras/fluxo_geral.svg)

Um resumo de cada roteiro. Cada item leva direto à parte correspondente do site.

## [Roteiro 1. Estrutura genética](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html)

Dos SNPs aos grupos genéticos. É a base de tudo o que vem depois: os grupos e os eixos de variação genética daqui entram como controle nas análises com o clima.

1. [Os arquivos](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#os-arquivos): o que há na pasta de dados e de onde vem a matriz de SNPs (iPyrad, VCF, VCFtools).
2. [Ler a tabela de SNPs](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#ler-a-tabela-de-snps): a matriz 012, com indivíduos nas linhas e SNPs nas colunas.
3. [Dados faltantes](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#dados-faltantes): quanto falta por indivíduo e por SNP, e o filtro aplicado.
4. [Coordenadas dos indivíduos](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#coordenadas-dos-indivíduos): ligar cada amostra ao lugar onde foi coletada.
5. [Estrutura genética com o sNMF](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#estrutura-genética-com-o-snmf): quantos grupos genéticos existem e quanto de cada grupo há em cada indivíduo.
6. [A estrutura genética no mapa](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#a-estrutura-genética-no-mapa): gráficos de pizza por localidade e por indivíduo.
7. [Outra forma de ver a estrutura: PCA](https://josue-azevedo.github.io/GenomicaDaPaisagem/01_estrutura_genetica.html#outra-forma-de-ver-a-estrutura-pca): os eixos principais da variação genética, no gráfico e no mapa.

## [Roteiro 2. Associação genoma-ambiente](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html)

Quais SNPs variam junto com o clima, depois de descontada a estrutura neutra. Dois métodos, a RDA e o LFMM, e só o que os dois apontam segue adiante.

1. [Preencher os dados faltantes](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#preencher-os-dados-faltantes): imputação com base nos grupos do sNMF.
2. [Das amostras às populações](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#das-amostras-às-populações): frequência dos alelos por localidade e filtro de alelos raros.
3. [O clima](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#o-clima): o que é um raster, de onde vêm os dados e como extrair o clima de cada população.
4. [Quais variáveis usar](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#quais-variáveis-usar): correlação, VIF e os critérios biológicos da escolha.
5. [A estrutura neutra como covariável](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#a-estrutura-neutra-como-covariável): os eixos da PCA que entram como controle.
6. [O que o clima explica sozinho](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#o-que-o-clima-explica-sozinho): seleção passo a passo das variáveis e partição da variância.
7. [RDA](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#o-modelo-final): o modelo final e os SNPs candidatos.
8. [LFMM](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#lfmm): fatores latentes, fator de inflação genômica e SNPs candidatos.
9. [Os candidatos dos dois métodos](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#os-candidatos-dos-dois-métodos): a interseção, no gráfico de Manhattan e no espaço da RDA.
10. [Como é um SNP candidato no mapa](https://josue-azevedo.github.io/GenomicaDaPaisagem/02_associacao_genoma_ambiente.html#como-é-um-snp-candidato-no-mapa): a frequência de alguns candidatos em cada localidade.

Os próximos roteiros (paisagem adaptativa, desajuste genômico, dispersão e resgate evolutivo) estão em preparação.

Dentro de cada roteiro há links discretos para páginas de alternativa, que mostram outros caminhos para alguns passos (outro método, outra forma de fazer o mapa, outra forma de preparar os dados). Elas ficam nos pontos do roteiro em que fazem sentido, e várias ainda estão em construção.

# Como usar

1. Baixe o repositório inteiro (botão verde "Code", depois "Download ZIP") e descompacte.
2. Abra um roteiro da pasta `roteiros/` no RStudio, começando pelo `01_estrutura_genetica.R`.
3. Ajuste a linha `base_dir` para a pasta do projeto no seu computador.
4. Rode bloco a bloco, acompanhando pelo site. Os roteiros devem ser rodados na ordem.

# O que há em cada pasta

| Pasta | Conteúdo |
|---|---|
| `roteiros/` | Os scripts de R com todo o texto explicativo. São a fonte de tudo. |
| `scripts_enxutos/` | Os mesmos scripts, só com o código e os comentários curtos. |
| `paginas/` | As páginas do site, geradas a partir dos roteiros. |
| `dados/` | Os dados de entrada: SNPs, coordenadas, clima e camadas do mapa. |
| `outputs/` | Criada ao rodar os roteiros; guarda o que cada um grava. Não faz parte do repositório. |

Os arquivos de `roteiros/` que começam com `alt_` são as alternativas.

Para gerar as páginas de novo, com a pasta do projeto como diretório de trabalho no R: `source("roteiros/_gerar_paginas.R", encoding = "UTF-8")`.

# Referências

Azevedo, J. A. R. et al. (2024). *Diversity and Distributions*. https://doi.org/10.1111/ddi.13860

Capblancq, T. & Forester, B. R. (2021). Redundancy analysis: A Swiss Army Knife for landscape genomics. *Methods in Ecology and Evolution*, 12, 2298-2309. https://doi.org/10.1111/2041-210X.13722
