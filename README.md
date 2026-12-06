# Genômica da paisagem com *Kentropyx calcarata*

Tutorial passo a passo de genômica da paisagem, baseado nas análises de [Azevedo et al. (2024, *Diversity and Distributions*)](https://doi.org/10.1111/ddi.13860) com o lagarto *Kentropyx calcarata*.

**Versão de teste, em construção.**

## Como usar

1. Baixe o repositório inteiro (botão verde "Code", depois "Download ZIP") e descompacte.
2. Abra um roteiro da pasta `roteiros/` no RStudio, começando pelo `01_estrutura_genetica.R`.
3. Ajuste a linha `base_dir` para a pasta do projeto no seu computador.
4. Rode bloco a bloco, lendo os comentários. Os roteiros devem ser rodados na ordem.

As páginas do tutorial mostram os mesmos roteiros com o texto completo, as figuras e os resultados.

## O que há em cada pasta

| Pasta | Conteúdo |
|---|---|
| `roteiros/` | Os scripts de R com todo o texto explicativo. São a fonte de tudo. |
| `scripts_enxutos/` | Os mesmos scripts, só com o código e os comentários curtos. |
| `paginas/` | As páginas do tutorial, geradas a partir dos roteiros. |
| `dados/` | Os dados de entrada: SNPs, coordenadas, clima e camadas do mapa. |
| `outputs/` | Criada ao rodar os roteiros; guarda o que cada um grava. Não faz parte do repositório. |

## Roteiros

1. `01_estrutura_genetica.R`: dos SNPs aos grupos genéticos (sNMF e PCA).
2. `02_associacao_genoma_ambiente.R`: variáveis climáticas, RDA, LFMM e SNPs candidatos.

Os arquivos que começam com `alt_` são alternativas a passos dos roteiros principais. Várias ainda estão em construção.

## Para regerar as páginas

Com a pasta do projeto como diretório de trabalho no R: `source("roteiros/_gerar_paginas.R", encoding = "UTF-8")`.

## Referências

Azevedo, J. A. R. et al. (2024). *Diversity and Distributions*. https://doi.org/10.1111/ddi.13860

Capblancq, T. & Forester, B. R. (2021). Redundancy analysis: A Swiss Army Knife for landscape genomics. *Methods in Ecology and Evolution*, 12, 2298-2309. https://doi.org/10.1111/2041-210X.13722
