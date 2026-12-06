# Convenções dos roteiros

Notas de trabalho sobre como os roteiros deste tutorial são escritos, para manter todos no mesmo formato.

## Arquivos

- `roteiros/`: um roteiro `.R` por tipo de análise, com nome começando por número (`01_estrutura_genetica.R`). É a única fonte: a página e o script enxuto saem dele.
- `roteiros/alt_*.R`: páginas de alternativa, no mesmo formato dos roteiros. O roteiro principal aponta para elas com uma caixa discreta (`::: {.alternativa}`) e um link; as que ainda não existem levam o aviso `::: {.em-construcao}`.
- `roteiros/estilo.css`: aparência das páginas.
- `roteiros/figuras/`: figuras prontas usadas no texto. `_figura_introducao.R` refaz a figura da introdução; o mapa elaborado é regravado por `alt_mapa_base.R`.
- `paginas/`: a página de cada roteiro, com texto, código e a saída de cada comando.
- `scripts_enxutos/`: o mesmo roteiro sem o texto longo.
- `outputs/`: tudo o que os roteiros gravam, uma subpasta por roteiro.
- `dados/`: dados de entrada. Não vai para o GitHub.

Para gerar as páginas e os scripts enxutos depois de mudar um roteiro, rodar `roteiros/_gerar_paginas.R` do início ao fim.

## Dentro de um roteiro

- Linhas que começam com `#'` são o texto da página (explicação antes de cada bloco, em Markdown).
- Linhas que começam com `#` são comentários curtos, de uma linha só, logo acima do comando.
- Linhas que começam com `#+` ajustam o tamanho da figura seguinte na página.
- Um título (`#' # Título`) que vem depois de um parágrafo de texto precisa de uma linha `#'` vazia antes dele, no mesmo bloco. Com uma linha totalmente em branco no meio, o título gruda no parágrafo anterior.
- Depois de cada resultado que merece leitura, uma ou duas frases de texto dizendo o que ele mostra. Dentro do script, cada comando que não é óbvio leva um comentário dizendo o que faz e por quê.
- Nos mapas da estrutura genética, as células do raster são chamadas de localidades; nas análises de associação com o clima, de populações.
- Uma linha em branco entre comandos.
- `base_dir` e `setwd(base_dir)` no começo; daí em diante, só caminhos relativos.
- Ao ler qualquer dado: mostrar `dim()`, `head()` ou `str()`.
- Depois de ler, filtrar ou recortar dados espaciais: um mapa simples de conferência.
- Antes de um laço, mostrar um exemplo do que ele faz.
- Ao gravar um arquivo: avisar com `cat("Salvo em: ", ...)`.
- Poucas variáveis no topo; o resto é definido perto de onde é usado.
- Nomes de espécie e de gênero em itálico nas figuras.
- Mesmos nomes de objeto dos scripts originais do estudo (`genotipes`, `genotipes_t`, `bestK`, `bestrun`, `qmatrix`, `my.colors`, `AllFreq`, `Coordinates`).

## Decisões do tutorial

- A rota principal segue os métodos de Azevedo et al. (2024). Métodos alternativos ficam em páginas de desvio, ligadas por link.
- As análises de associação genoma-ambiente são feitas por população: as 35 células do raster climático com pelo menos um indivíduo (coluna `loc_id`).
- Estrutura genética: sNMF com K = 6.
- Filtros de SNPs: MAF de 0,05 e um SNP por locus no VCFtools; até 20% de dados faltantes por SNP; depois da imputação, frequência média entre populações entre 0,05 e 0,95.
