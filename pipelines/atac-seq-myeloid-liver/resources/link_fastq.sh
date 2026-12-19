#!/usr/bin/env bash
# 把下载的 fastq 链到 data/fastq/{sample}_R1.fastq.gz 的规范名字。
#
# 流程约定文件名为 <sample>_R1.fastq.gz / <sample>_R2.fastq.gz；
# SRA 下载下来叫 SRRxxxxxxx_1.fastq.gz，直接改配置也行，但统一命名后
# 换数据集不用动 workflow 里任何一行。
#
# 用法：bash resources/link_fastq.sh <sample> <SRR_run>
set -euo pipefail
sample=$1
run=$2
src=${3:-data/sra}
mkdir -p data/fastq
ln -sf "$(cd "$(dirname "$src")" && pwd)/$(basename "$src")/${run}_1.fastq.gz" "data/fastq/${sample}_R1.fastq.gz"
ln -sf "$(cd "$(dirname "$src")" && pwd)/$(basename "$src")/${run}_2.fastq.gz" "data/fastq/${sample}_R2.fastq.gz"
ls -l "data/fastq/${sample}_R1.fastq.gz" "data/fastq/${sample}_R2.fastq.gz"
