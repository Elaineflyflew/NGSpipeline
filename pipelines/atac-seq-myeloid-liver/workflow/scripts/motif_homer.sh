#!/usr/bin/env bash
# HOMER known + de novo motif 富集，背景显式指定。
#
# 用法：motif_homer.sh TARGET BED BACKGROUND BED GENOME OUTDIR THREADS [KNOWN] [HOMER_EXTRA] [DENOVO_FLAG]
#   DENOVO_FLAG = "-nomotif" 时只比对已知库（快 10 倍以上，4 样本规模够用）
#
# 两个必须的细节：
#   1) -size given：走固定 300 bp 窗，不要用 -size 200 让 HOMER 重新取窗
#   2) -bg：显式背景，否则 HOMER 用自己抽的基因组序列当背景，GC 组成不匹配，
#      NRF1/SP1 这类 GC-box 因子会一律假阳性
set -euo pipefail

TARGET=$1
BACKGROUND=$2
GENOME=$3
OUTDIR=$4
THREADS=$5
KNOWN=${6:-}
HOMER_EXTRA=${7:-}
DENOVO_FLAG=${8:-}

mkdir -p "$OUTDIR"

# 区域太少 / 文件为空：写一个只有表头的 knownResults，并 touch html，
# 保证下游规则声明的 output 一定存在（Snakemake 缺文件会直接判失败）
if [ ! -s "$TARGET" ] || [ "$(wc -l < "$TARGET")" -lt 1 ]; then
  printf 'Motif\tP-value\tFDR\t#Target\t%%Target\t#Background\t%%Background\n' \
    > "${OUTDIR}/knownResults.txt"
  : > "${OUTDIR}/homerResults.html"
  echo "target 为空，跳过 HOMER：${TARGET}" > "${OUTDIR}/SKIPPED.txt"
  exit 0
fi

EXTRA_ARGS=()
if [ -n "$KNOWN" ] && [ -s "$KNOWN" ]; then
  EXTRA_ARGS+=( -mknown "$KNOWN" )
fi
if [ -n "$DENOVO_FLAG" ]; then
  EXTRA_ARGS+=( "$DENOVO_FLAG" )
fi

# shellcheck disable=SC2086
findMotifsGenome.pl "$TARGET" "$GENOME" "$OUTDIR" \
  -size given -bg "$BACKGROUND" -p "$THREADS" $HOMER_EXTRA "${EXTRA_ARGS[@]}"

# HOMER 在已知库无显著结果时不会写 knownResults.txt，这里兜底
if [ ! -s "${OUTDIR}/knownResults.txt" ]; then
  printf 'Motif\tP-value\tFDR\t#Target\t%%Target\t#Background\t%%Background\n' \
    > "${OUTDIR}/knownResults.txt"
fi

# =-= -nomotif / -noknown 时不会生成 homerResults.html 或 knownResults.html =-=
# 这两个文件是 Snakemake 声明的 output，缺了 rule 直接判 failed —— 报错是
# "Missing output files"，看起来像 HOMER 崩了，其实是根本没让人家跑 de novo。
# 这里补一个**内容说明真因**的文件：不是伪装成结果，而是明确写"本次未请求"。
if [ ! -e "${OUTDIR}/homerResults.html" ]; then
  printf '<html><body><p>本次运行未请求 de novo motif（findMotifsGenome.pl -nomotif），'
  printf '故无 de novo 结果。已知 motif 富集见 knownResults.html。</p></body></html>\n' \
    > "${OUTDIR}/homerResults.html"
  echo "未请求 de novo（-nomotif）：homerResults.html 只写了说明" \
    >> "${OUTDIR}/SKIPPED.txt"
fi
if [ ! -e "${OUTDIR}/knownResults.html" ]; then
  printf '<html><body><p>本次运行未请求已知 motif 富集（-noknown）。</p></body></html>\n' \
    > "${OUTDIR}/knownResults.html"
fi
