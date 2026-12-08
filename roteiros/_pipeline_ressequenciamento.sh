#!/usr/bin/env bash
# Leva as leituras simuladas de Kentropyx calcarata (gravadas por _simular_ressequenciamento.R) até o arquivo VCF.
# Os comandos são os do Guia de processamento de dados genômicos do INCT-GB (https://github.com/inct-gb/GuiaDadosGenomicos_INCT-GB), seção de controle de qualidade, mapeamento e chamada de variantes, postos num laço que repete os passos para cada indivíduo.
# Não é um roteiro do tutorial e roda no terminal, fora do R, a partir da pasta do projeto:
#   bash roteiros/_pipeline_ressequenciamento.sh
# Programas necessários: fastp, bwa-mem2, samtools, sambamba, bcftools e vcftools.

set -euo pipefail

# Pasta de trabalho, a mesma do script de simulação. Os arquivos grandes e passageiros (leituras, arquivos BAM) ficam nela, fora da pasta do projeto.
pasta_trabalho="${1:-$HOME/ressequenciamento_simulado}"

# Número de núcleos do computador a usar.
nucleos="${2:-4}"

if [ ! -d roteiros ] || [ ! -d dados ]; then
  echo "O terminal não está na pasta do projeto. Use cd para ir até ela e rode de novo."
  exit 1
fi

# O que for pequeno e servir ao tutorial é copiado para cá no fim.
pasta_saida="$(pwd)/dados/ressequenciamento_simulado"

cd "$pasta_trabalho"

mkdir -p limpas mapeadas relatorios

# 1. Indexar o genoma de referência (uma vez só) ---------------------------------
# No guia a linha é "bwa index". O bwa-mem2, usado no mapeamento, precisa do índice feito por ele mesmo.
if [ ! -f referencia_simulada.fasta.bwt.2bit.64 ]; then
  bwa-mem2 index referencia_simulada.fasta
fi

# 2. Um indivíduo de cada vez: limpar as leituras, mapear, marcar duplicatas ------
for arquivo_1 in leituras/*_1.fastq.gz; do

  ind=$(basename "$arquivo_1" _1.fastq.gz)

  # Se o indivíduo já foi processado numa rodada anterior, com estas mesmas leituras, segue para o próximo.
  if [ -f "mapeadas/dupmark_${ind}_ref.bam.bai" ] && [ "mapeadas/dupmark_${ind}_ref.bam.bai" -nt "$arquivo_1" ]; then
    continue
  fi

  echo "Indivíduo: $ind"

  # Limpeza das leituras com o fastp.
  fastp -i "leituras/${ind}_1.fastq.gz" -I "leituras/${ind}_2.fastq.gz" -o "limpas/${ind}_1_trimmed.fq.gz" -O "limpas/${ind}_2_trimmed.fq.gz" --qualified_quality_phred 15 --unqualified_percent_limit 40 --length_required 0 -h "relatorios/${ind}_fastp.html" -j "relatorios/${ind}_fastp.json" -w "$nucleos" 2> "relatorios/${ind}_fastp.log"

  # Mapeamento no genoma de referência com o bwa-mem2; o samtools ordena as leituras pela posição no genoma e grava o arquivo BAM.
  bwa-mem2 mem -t "$nucleos" referencia_simulada.fasta "limpas/${ind}_1_trimmed.fq.gz" "limpas/${ind}_2_trimmed.fq.gz" 2> "relatorios/${ind}_bwa.log" | samtools sort -O bam -o "mapeadas/${ind}_ref.bam"

  # Marcar as leituras duplicadas e indexar o BAM.
  sambamba markdup -t "$nucleos" "mapeadas/${ind}_ref.bam" "mapeadas/dupmark_${ind}_ref.bam" 2> "relatorios/${ind}_markdup.log"

  samtools index "mapeadas/dupmark_${ind}_ref.bam"

  # Relatório do mapeamento.
  samtools flagstat "mapeadas/dupmark_${ind}_ref.bam" > "relatorios/${ind}_flagstat.txt"

  # Apagar os arquivos intermediários deste indivíduo, que não são mais necessários.
  rm "limpas/${ind}_1_trimmed.fq.gz" "limpas/${ind}_2_trimmed.fq.gz" "mapeadas/${ind}_ref.bam"

done

# 3. Chamada de variantes com todos os indivíduos juntos -------------------------
# Lista com o caminho do BAM de cada indivíduo.
ls mapeadas/dupmark_*_ref.bam > bamlist

bcftools mpileup -b bamlist -C50 -f referencia_simulada.fasta -d 100 -Q30 -q30 --threads "$nucleos" -a FORMAT/AD,FORMAT/DP,INFO/AD -I | bcftools call -o kentropyx_simulado_bruto.vcf.gz -Oz -f GQ,GP -v -V indels -m --threads "$nucleos"

# 4. Estatísticas básicas do VCF -------------------------------------------------
# Qualidade, número de alelos e profundidade de cada posição.
bcftools query -f'%CHROM\t%POS\t%REF\t%ALT\t%QUAL\t%AN\t%DP\n' kentropyx_simulado_bruto.vcf.gz | gzip -c > report_de_qualidade.tab.gz

# Profundidade média por indivíduo e por posição.
vcftools --gzvcf kentropyx_simulado_bruto.vcf.gz --depth --out report_de_profundidade_por_ind 2> relatorios/vcftools_depth.log

vcftools --gzvcf kentropyx_simulado_bruto.vcf.gz --site-mean-depth --out report_de_profundidade_por_sitio 2> relatorios/vcftools_site_depth.log

# 5. Profundidade em janelas ao longo do genoma ------------------------------------
# Este passo não está no guia. Conta quantas bases lidas cobrem cada janela de mil bases, em cada indivíduo, direto dos arquivos BAM. Serve para procurar trechos com número de cópias diferente.
awk '{ for (inicio = 0; inicio < $2; inicio += 1000) { fim = inicio + 1000; if (fim > $2) fim = $2; print $1 "\t" inicio "\t" fim } }' referencia_simulada.fasta.fai > janelas_1kb.bed

{
  printf "scaffold\tinicio\tfim"
  for bam in mapeadas/dupmark_*_ref.bam; do
    printf "\t%s" "$(basename "$bam" _ref.bam | sed 's/^dupmark_//')"
  done
  printf "\n"
  samtools bedcov janelas_1kb.bed mapeadas/dupmark_*_ref.bam
} | gzip -c > profundidade_janelas.txt.gz

# 6. Manter só os SNPs bialélicos -------------------------------------------------
# Os filtros de dados faltantes, de profundidade e de frequência do alelo ficam para o R, na página do tutorial, onde dá para ver o efeito de cada um.
bcftools view -m2 -M2 -v snps -Oz -o kentropyx_simulado.vcf.gz kentropyx_simulado_bruto.vcf.gz

# 7. Copiar para a pasta de dados do projeto o que o tutorial usa ------------------
cp kentropyx_simulado.vcf.gz report_de_qualidade.tab.gz report_de_profundidade_por_ind.idepth report_de_profundidade_por_sitio.ldepth.mean profundidade_janelas.txt.gz "$pasta_saida/"

# O relatório de mapeamento de todos os indivíduos, num arquivo só.
for arquivo in relatorios/*_flagstat.txt; do
  echo "== $(basename "$arquivo" _flagstat.txt)"
  cat "$arquivo"
done > "$pasta_saida/flagstat_todos.txt"

echo "Número de variantes no VCF bruto e no VCF só com SNPs bialélicos:"
bcftools view -H kentropyx_simulado_bruto.vcf.gz | wc -l
bcftools view -H kentropyx_simulado.vcf.gz | wc -l

echo "Salvo em: $pasta_saida"
