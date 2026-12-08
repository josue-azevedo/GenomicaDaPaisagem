# Convenções dos roteiros

Notas de trabalho sobre como os roteiros deste tutorial são escritos, para manter todos no mesmo formato.

## Arquivos

- `roteiros/`: um roteiro `.R` por tipo de análise, com nome começando por número (`01_estrutura_genetica.R`). É a única fonte: a página e o script enxuto saem dele.
- `roteiros/alt_*.R`: páginas de alternativa, no mesmo formato dos roteiros. O roteiro principal aponta para elas com uma caixa discreta (`::: {.alternativa}`) e um link; as que ainda não existem levam o aviso `::: {.em-construcao}`.
- `roteiros/_simular_ressequenciamento.R` e `roteiros/_pipeline_ressequenciamento.sh`: preparam os dados de `alt_genomas_completos.R`. O primeiro inventa um genoma de referência pequeno e as leituras (FASTQ) de cada indivíduo; o segundo leva as leituras até o VCF com os comandos do Guia de processamento de dados genômicos do INCT-GB. Os arquivos grandes ficam fora do projeto, em `~/ressequenciamento_simulado`; para `dados/ressequenciamento_simulado/` vão só o VCF, os relatórios e o gabarito. Os dados são inventados; nenhum dado real de sequenciamento entra ou sai deles.
- `roteiros/estilo.css`: aparência das páginas.
- `roteiros/figuras/`: figuras prontas usadas no texto. `_figura_introducao.R` refaz a figura da introdução; `_figura_fluxo.R` grava as figuras da sequência do tutorial (`fluxo_geral*.svg`) e deve ser rodado de novo quando um roteiro entra ou muda de nome; o mapa elaborado é regravado por `alt_mapa_base.R`.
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
- `base_dir` e `setwd(base_dir)` no começo; daí em diante, só caminhos relativos. O caminho escrito no roteiro é um exemplo genérico (`C:/Users/SeuNome/...`), nunca o de um computador real. Esse bloco leva `#+ eval=FALSE` antes e `#+ eval=TRUE` depois: ao gerar as páginas ele não é rodado, porque o gerador já trabalha dentro da pasta do projeto.
- O gerador (`_gerar_paginas.R`) e os scripts das figuras devem ser rodados com o R já na pasta do projeto.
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

## Navegação entre páginas

- O gerador (`_gerar_paginas.R`) monta a lista dos roteiros principais a partir dos nomes dos arquivos (os que começam com número) e do título de cada um, e coloca em todas as páginas o código de `_navegacao.js`. Não é preciso escrever nada no roteiro.
- No índice lateral aparecem "Início" e todos os roteiros; o roteiro aberto mostra as suas seções logo abaixo. No fim de cada roteiro aparecem os links para o anterior e o próximo.
- A página inicial do site é `index.R`. Ela e o `README.md` trazem o resumo do passo a passo, com links para as seções de cada roteiro. Ao criar um roteiro novo ou mudar o título de uma seção, atualizar os dois.
- As alternativas não entram na página inicial nem no índice lateral: ficam como links dentro do roteiro, no ponto em que fazem sentido.
- Cada roteiro abre com a figura da sequência do tutorial com o seu passo em destaque (`figuras/fluxo_geral_N.svg`; a `fluxo_geral_0.svg`, sem destaque, é a da página inicial).

## Estilo do texto

- Entre o título de cada seção e o primeiro bloco de código vai uma frase curta dizendo o que será feito ali.
- O texto explicativo depois de cada bloco fica, e os comentários dentro do código também.
- No texto dos roteiros 2 em diante, escrever sempre "populações (localidades)", porque "populações" sozinho se confunde com os grupos genéticos. Vale só para o texto, não para o código nem para as figuras.
- Evitar dois-pontos e ponto e vírgula para emendar frases, e evitar frases muito curtas soltas. Preferir frases completas, ligadas por conectivos.
- Longe do início de um roteiro, ao escrever "no artigo", repetir a citação com o link.
- Ao mudar o título de uma seção que tem link na página inicial, manter a âncora antiga escrevendo `{#ancora-antiga}` no fim do título, ou atualizar o `index.R` e o `README.md`.

## Outros cuidados

- Tudo o que depende de sorteio (permutações, k-means) leva `set.seed()` logo antes, com um comentário dizendo por quê.
- Um ajuste de bloco (`#+ ...`) vale até o próximo texto ou o próximo `#+`. Depois de esconder a saída de um comando (`#+ results="hide"`), voltar ao normal com `#+ results="markup"`.
- Para a posição de populações e SNPs numa RDA, usar `scores()`, não `summary()$sites`: nas versões novas do vegan o `summary()` não traz mais essas tabelas.
- Um roteiro ainda não revisado leva, no topo, a caixa `.em-construcao` com "Roteiro em revisão".

## Citação e dados que não são públicos

- Todas as páginas mostram, abaixo do título, a linha com o artigo em que o tutorial se baseia (Azevedo et al. 2024). Ela é posta pelo `_navegacao.js`. A referência completa fica na página inicial e no `README.md`.
- Funções e nomes de objetos que vêm do tutorial de Capblancq & Forester (2021) são sempre creditados no texto, com o link do artigo e do repositório deles, no ponto em que aparecem.
- Os arquivos de saída do iPyrad (`.loci`, `.vcf` e os demais) não são públicos e nunca entram no repositório, nem inteiros nem em parte. Passos que dependem deles aparecem no tutorial como código de exemplo, sem ser rodado.
