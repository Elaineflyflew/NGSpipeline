#!/usr/bin/env bash
# 一次性拉齐参考数据，目录结构与 config/organisms/*.yaml 严格对应。
#
#   resources/hg19/hg19.fa
#   resources/hg19/hg19.chrom.sizes
#   resources/hg19/bowtie2/hg19.*.bt2
#   resources/hg19/gencode.v19.annotation.gtf.gz
#   resources/hg19/hg19-blacklist.v2.bed
#   resources/motifs/JASPAR2024_vertebrates.meme
#
# 用法：bash resources/download_resources.sh hg19
# 磁盘：FASTA ~1 GB + 索引 ~1 GB，两个基因组都下约 4 GB
set -euo pipefail

GENOME=${1:-hg19}
RES=$(cd "$(dirname "$0")" && pwd)
case "$GENOME" in
  hg19)
    FASTA_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.fa.gz"
    BLACKLIST_URL="https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg19-blacklist.v2.bed.gz"
    GTF_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz"
    ;;
  hg38)
    FASTA_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/hg38.fa.gz"
    BLACKLIST_URL="https://raw.githubusercontent.com/Boyle-Lab/Blacklist/master/lists/hg38-blacklist.v2.bed.gz"
    GTF_URL="https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/gencode.v44.annotation.gtf.gz"
    ;;
  *) echo "用法：$0 hg19|hg38" >&2; exit 2 ;;
esac

D="$RES/$GENOME"
mkdir -p "$D/bowtie2" "$RES/motifs"

echo "[1/5] FASTA"
[ -s "$D/$GENOME.fa" ] || { curl -L --retry 3 -o "$D/$GENOME.fa.gz" "$FASTA_URL"; gunzip -c "$D/$GENOME.fa.gz" > "$D/$GENOME.fa"; }

echo "[2/5] bowtie2 索引"
if [ ! -s "$D/bowtie2/$GENOME.1.bt2" ] && [ ! -s "$D/bowtie2/$GENOME.1.bt2l" ]; then
  bowtie2-build --threads 8 "$D/$GENOME.fa" "$D/bowtie2/$GENOME"
fi

echo "[3/5] chrom.sizes + faidx"
samtools faidx "$D/$GENOME.fa"
cut -f1,2 "$D/$GENOME.fa.fai" > "$D/$GENOME.chrom.sizes"

echo "[4/5] 黑名单"
[ -s "$D/$GENOME-blacklist.v2.bed" ] || {
  curl -L --retry 3 -o "$D/$GENOME-blacklist.v2.bed.gz" "$BLACKLIST_URL"
  gunzip -c "$D/$GENOME-blacklist.v2.bed.gz" > "$D/$GENOME-blacklist.v2.bed"
}

echo "[5/5] GENCODE GTF"
[ -s "$D/$(basename "$GTF_URL")" ] || curl -L --retry 3 -O --output-dir "$D" "$GTF_URL"

echo "[extra] JASPAR2024 脊椎动物非冗余 motif（BINDetect / AME 用）"
[ -s "$RES/motifs/JASPAR2024_vertebrates.meme" ] || \
  curl -L --retry 3 -o "$RES/motifs/JASPAR2024_vertebrates.meme" \
    "https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"

echo "[done] $D"
