#!/usr/bin/env bash
# =============================================================================
#  src/50_stage_consensus.sh —— ★ 合并所有样本的 peak，得到 consensus peak 集
#
#  为什么需要 consensus：
#    DiffBind 要比较"同一个区域在不同样本里的信号"。如果每个样本各用自己的
#    peak 集，跨样本就没有可比区间 —— 样本 A 有 peak 的地方样本 B 可能没 call
#    到，但那不代表 B 那里不开放，可能只是没到阈值。固定一个 consensus 集，
#    再回头数每个样本在该区域的 reads，才是可比的口径。
#
#  MIN_SAMPLES 怎么选：
#    1 = 并集。peak 数最多，DiffBind 的 DESeq2 会用所有区域的计数做归一化，
#        所以并集不会引入太多噪声，反而避免了"真差异区域被漏掉"。
#    2 = 至少两个样本共享。适合重复实验，能去掉单样本的假阳性，
#        代价是"只在一个组里出现的差异 peak"会被削掉。
#
#  产物：
#    10_consensus/consensus.bed        3 列，已 merge
#    10_consensus/membership.tsv       每区域在每个样本里有没有 peak（0/1）
#    10_consensus/consensus_stats.tsv  数量、宽度、共享分布
# =============================================================================

stage_consensus() {
  section "★ consensus peak 集（${#SAMPLES[@]} 个样本，MIN_SAMPLES=${MIN_SAMPLES}）"
  need bedtools
  need python3

  local i s peaks
  local -a files=()
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    peaks=$(peaks_of "$s" "all")
    need_file "$peaks" "[$s] ⑨ 的 all peak（先跑 --stages peaks）"
    # multiinter 要求输入按坐标排序；MACS2 的 narrowPeak 是字符串序（chr10 在 chr2 前），
    # 显式重排一次，避免 "Input file is not sorted" 直接退出
    runpipe "sort -k1,1 -k2,2n '$peaks' | cut -f1-3 > '$TMPD/.cons_$s.bed'"
    files+=("$TMPD/.cons_$s.bed")
  done

  # multiinter 输出：chrom start end num list
  #   num  = 重叠的区间数（一个文件可能有多个区间叠在这里）
  #   list = 覆盖该区间的文件编号（1-based，逗号分隔）
  # 所以"几个样本覆盖"要数 list 的长度，不是看 num。
  runpipe "bedtools multiinter -i ${files[*]} > '$CONS/multiinter.tsv'"

  # 用 IFS 拼接，别用 printf '%s,' —— 那样末尾会多一个逗号，
  # consensus.py 会把它当成一个空样本名，membership.tsv 就多出一列。
  local samples_csv
  samples_csv=$(IFS=,; printf '%s' "${SAMPLES[*]}")

  run "$PYTHON" "$PROJECT_ROOT/src/py/consensus.py" \
      --multiinter "$CONS/multiinter.tsv" \
      --samples "$samples_csv" \
      --min-samples "$MIN_SAMPLES" \
      --bed "$CONSENSUS_BED" \
      --matrix "$CONS/membership.tsv" \
      --stats "$CONS/consensus_stats.tsv"

  (( DRY_RUN )) && { mark_done consensus; return 0; }

  local n mean hist
  n=$(awk -F'\t' '$1=="consensus_peaks"{print $2}' "$CONS/consensus_stats.tsv")
  mean=$(awk -F'\t' '$1=="consensus_mean_width"{print $2}' "$CONS/consensus_stats.tsv")
  metric "20_consensus" "consensus_peaks"      "${n:-NA}"    "peaks" ""        ""
  metric "20_consensus" "consensus_mean_width" "${mean:-NA}" "bp"    "200-1000" ""

  # 共享分布：多少个区域被 1/2/3… 个样本覆盖。这是判断样本间一致性的第一手数据
  local k
  for k in $(seq 1 "${#SAMPLES[@]}"); do
    hist=$(awk -F'\t' -v k="peaks_in_${k}_samples" '$1==k{print $2}' "$CONS/consensus_stats.tsv")
    if [[ -n "$hist" ]]; then metric "20_consensus" "peaks_in_${k}_samples" "$hist" "peaks" "" ""; fi
  done

  ok "consensus: ${n} 个区域，平均宽 ${mean} bp → $CONSENSUS_BED"
  mark_done consensus
}
