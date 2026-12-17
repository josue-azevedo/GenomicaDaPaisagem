// Navegação entre as páginas do tutorial. O gerador de páginas coloca este código em todas elas,
// junto com a lista dos roteiros (roteiros_do_tutorial). Ele faz três coisas:
// 1. no índice lateral, mostra todos os roteiros; o da página aberta aparece com as suas seções logo abaixo;
// 2. abaixo do título, indica o artigo em que o tutorial se baseia;
// 3. no fim de cada roteiro, põe os links para o roteiro anterior e para o próximo.
// 4. no fim de todas as páginas, põe a declaração de uso de IA.
// 5. no topo do índice lateral de todas as páginas, põe o logo do INCT-GB (a imagem vem do gerador, em logo_do_inct); numa página sem índice lateral, o logo entra acima do título.
window.addEventListener("load", function () {

  var pagina = decodeURIComponent(window.location.pathname.split("/").pop());

  if (pagina === "") pagina = "index.html";

  var lista = [{arquivo: "index.html", titulo: "Início"}].concat(roteiros_do_tutorial);

  var posicao = -1;

  for (var i = 0; i < lista.length; i++) {
    if (lista[i].arquivo === pagina) posicao = i;
  }

  function criar_link(item, atual) {
    var a = document.createElement("a");
    a.href = item.arquivo;
    a.textContent = item.titulo;
    a.className = atual ? "nav-roteiro nav-roteiro-atual" : "nav-roteiro";
    return a;
  }

  // 1. Índice lateral. Os roteiros até o atual ficam acima das seções; os seguintes, abaixo.
  // Numa página de alternativa (que não está na lista), todos os roteiros ficam acima, e depois deles
  // entra uma linha com o título da própria página, recuada, para as seções não parecerem do último roteiro.
  var indice = document.getElementById("TOC");

  if (indice) {
    var acima = document.createElement("div");
    var abaixo = document.createElement("div");
    var ultimo_acima = posicao === -1 ? lista.length - 1 : posicao;
    for (var j = 0; j < lista.length; j++) {
      if (j <= ultimo_acima) acima.appendChild(criar_link(lista[j], j === posicao));
      else abaixo.appendChild(criar_link(lista[j], false));
    }
    if (posicao === -1) {
      var esta = document.createElement("div");
      esta.className = "nav-alternativa";
      esta.textContent = document.title;
      acima.appendChild(esta);
      indice.className += " nav-pagina-alternativa";
    }
    indice.insertBefore(acima, indice.firstChild);
    indice.appendChild(abaixo);
  }

  // 2. Logo abaixo do título de todas as páginas: o artigo em que o tutorial se baseia.
  // A segunda parte da frase só entra na página inicial e nas páginas em que a RDA é a análise principal.
  var cabecalho = document.getElementById("header");

  if (cabecalho) {
    var paginas_com_rda = ["index.html", "02_associacao_genoma_ambiente.html", "03_genotipos_adaptados_ao_clima.html", "04_desajuste_genomico.html", "alt_conjuntos_snps.html", "alt_genomas_completos.html"];
    var tem_rda = paginas_com_rda.indexOf(pagina) !== -1;
    var frase = 'Este tutorial se baseia em <a href="https://doi.org/10.1111/ddi.13860">Azevedo et al. (2024, <em>Diversity and Distributions</em>)</a>';
    if (tem_rda) frase += ', e as análises com RDA seguem de perto <a href="https://doi.org/10.1111/2041-210X.13722">Capblancq &amp; Forester (2021, <em>Methods in Ecology and Evolution</em>)</a>';
    var citar = document.createElement("p");
    citar.className = "como-citar";
    citar.innerHTML = frase + ".";
    cabecalho.appendChild(citar);
  }

  // 5. Logo do INCT-GB, pequeno: acima de tudo no índice lateral. Numa página sem índice lateral, entra acima do título.
  if (typeof logo_do_inct !== "undefined") {
    var selo = document.createElement("a");
    selo.href = "https://github.com/inct-gb";
    selo.className = "logo-inct-lateral";
    selo.innerHTML = '<img src="' + logo_do_inct + '" alt="INCT Genômica da Biodiversidade (INCT-GB)">';
    if (indice) {
      indice.insertBefore(selo, indice.firstChild);
    } else if (cabecalho) {
      selo.className += " logo-inct-sem-indice";
      cabecalho.parentNode.insertBefore(selo, cabecalho);
    }
  }

  var corpo = document.querySelector(".toc-content") || document.querySelector(".main-container");

  if (!corpo) return;

  // 4. Declaração de uso de IA, no fim de todas as páginas. É criada aqui e entra depois do rodapé de navegação.
  var declaracao = document.createElement("div");
  declaracao.className = "declaracao-ia";
  declaracao.innerHTML = '<strong>Declaração de uso de IA.</strong> Os roteiros foram produzidos a partir dos códigos e scripts originais do autor, usados em <a href="https://doi.org/10.1111/ddi.13860">Azevedo et al. (2024)</a>, e atualizados com o auxílio de modelos Claude, da Anthropic (Claude Opus 5.5 e Claude Fable 5.2, no aplicativo Claude e no Claude Code), usados para escrever e testar o código e para redigir versões iniciais dos textos. O autor revisou o conteúdo e é responsável por ele. As páginas que ainda estão em revisão trazem um aviso no topo.';

  // 3. Rodapé com o roteiro anterior e o próximo. Só nas páginas da lista.
  if (posicao === -1) {
    corpo.appendChild(declaracao);
    return;
  }

  var rodape = document.createElement("div");
  rodape.className = "nav-rodape";

  if (posicao > 0) {
    var anterior = criar_link(lista[posicao - 1], false);
    anterior.className = "nav-anterior";
    anterior.textContent = "← " + lista[posicao - 1].titulo;
    rodape.appendChild(anterior);
  }

  if (posicao < lista.length - 1) {
    var proximo = criar_link(lista[posicao + 1], false);
    proximo.className = "nav-proximo";
    proximo.textContent = (posicao === 0 ? "Começar: " : "Próximo: ") + lista[posicao + 1].titulo + " →";
    rodape.appendChild(proximo);
  }

  corpo.appendChild(rodape);

  corpo.appendChild(declaracao);
});
