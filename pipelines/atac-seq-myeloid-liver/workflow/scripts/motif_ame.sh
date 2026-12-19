#!/usr/bin/env bash
# MEME Suite AME：Fisher 精确检验做 motif 富集，作为 HOMER 之外的第二套统计。
#
# =-= 为什么用 --text 而不是 --oc =-=
# 这台机器的 MEME Suite 5.5.8 是 conda 装的，HTML 模板被放在
#   /home/biotools/miniforge3/envs/motif/share/meme-5.5.8/ame_template.html
# 而 ame 二进制是去 <env>/etc/ 下找（那个 etc 里只有 conda/、wgetrc）。
# 后果：`ame --oc DIR ...` 必然失败，且失败方式很误导：
#   Bad file name.
#   Bad file name. ...
#   FATAL: Template does not contain data section.
# 更麻烦的是它在崩溃前会先把 ame.html / ame.tsv / sequences.tsv 建出来，
# 其中 ame.tsv 是 **0 字节** —— 文件存在、后缀合法、内容是空的。
# 实测（2026-12-05）：50 条序列也照样崩，所以不是数据规模问题；
# 设 MEME_ETC 指向 share/ 也不解决（二进制里就写着
# "Failed to open HTML template file."）。
# `ame --text` 走纯文本输出、不碰模板，实测正常出结果
# （1000 vs 1000 序列、841 个 JASPAR motif，18 秒）。
#
# 代价：没有 ame.html。本项目只用 ame.tsv 做第二套统计的交叉核对，
# 不需要 HTML；真要图，用 ame.tsv 自己画。
set -euo pipefail

TARGET=$1
BACKGROUND=$2
GENOME_FA=$3
MOTIFS=$4
OUTDIR=$5

mkdir -p "$OUTDIR"

if [ ! -s "$TARGET" ]; then
  echo -e "motif\tdirection\tp-value\tadj.p-value" > "${OUTDIR}/ame.tsv"
  echo "target 为空，跳过 AME" > "${OUTDIR}/SKIPPED.txt"
  exit 0
fi

bedtools getfasta -fi "$GENOME_FA" -bed "$TARGET"     -fo "${OUTDIR}/target.fa"
bedtools getfasta -fi "$GENOME_FA" -bed "$BACKGROUND" -fo "${OUTDIR}/background.fa"

# --text：结果表走 stdout，进度（MOTIF/SEQ 计数）走 stderr，单独留档
ame --text \
    --control "${OUTDIR}/background.fa" \
    --method fisher \
    "${OUTDIR}/target.fa" "$MOTIFS" \
    > "${OUTDIR}/ame.tsv" 2> "${OUTDIR}/ame.progress.log"

# =-= 空表必须判失败 =-=
# AME 出错时可以留下 0 字节的 ame.tsv 并以非零状态退出；但只信 exit code
# 不够稳（--text 下 motif 文件读不了也可能留空文件）。再确认一次有表头 + 行。
if [ ! -s "${OUTDIR}/ame.tsv" ]; then
  echo "[ame] ame.tsv 为空：${OUTDIR}/ame.tsv" >&2
  tail -5 "${OUTDIR}/ame.progress.log" >&2 || true
  exit 1
fi

N_ROWS=$(($(wc -l < "${OUTDIR}/ame.tsv") - 1))
echo "[ame] target $(grep -c '^>' "${OUTDIR}/target.fa") 条，背景 $(grep -c '^>' "${OUTDIR}/background.fa") 条，motif 结果 ${N_ROWS} 行"

# 只有表头没有结果行：可能是"确实没有 motif 达标"，也可能是序列取错了。
# 不判失败（前者是合法结果），但把条数打出来，避免把"没算"当成"没有"。
if [ "$N_ROWS" -lt 1 ]; then
  echo "[ame] 警告：没有任何 motif 达到 E-value 阈值（默认 10）" >&2
fi
