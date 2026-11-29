#!/usr/bin/env bash
# =============================================================================
#  src/30_stage_qc.sh —— ① 原始数据质控（每样本）
#
#  多样本的 QC 不是"每个样本都过一遍"就完了：真正的价值在于横向比较。
#  某个样本 reads 数只有别人的一半、或者 GC 明显偏，后面的差异分析就要小心——
#  那可能不是生物学差异，是建库质量差异。横向对比在 ⑩ 的 multi_qc 表里做。
# =============================================================================

stage_qc() {
  section "① FastQC 原始质检（${#SAMPLES[@]} 个样本）"
  need fastqc
  # FastQC 的 -t 是"每个文件几个线程"，内部封顶 4；传 24 只会刷
  # 一排 "You can't use more than 4 threads per file" 的警告。
  local FQ_THREADS=$THREADS
  if (( FQ_THREADS > 4 )); then FQ_THREADS=4; fi
  fastqc_probe

  local i s r1 r2
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"; r1="${S_R1[$i]}"; r2="${S_R2[$i]}"
    log "[$s] FastQC"
    run fastqc -t "$FQ_THREADS" ${FASTQC_EXTRA[@]+"${FASTQC_EXTRA[@]}"} \
        --outdir "$QC/$s" "$r1" "$r2"
  done
  (( DRY_RUN )) && { mark_done qc; return 0; }

  local stem z n gc
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    stem=$(fastqc_stem "${S_R1[$i]}")
    z="$QC/$s/${stem}_fastqc.zip"
    n=$(fastqc_field "$z" "Total Sequences" || true)
    # 字段名就是 "%GC"，写成 "total %GC" 会静默拿到空值（报告里显示 "GC ?%"）
    gc=$(fastqc_field "$z" "%GC" || true)
    if [[ -n "$n" ]];  then metric "01_fastqc" "total_sequences" "$n"  "reads" "" "$s"; fi
    # ATAC-seq 开放染色质 GC 偏高，用 40-55 而不是 WGS 的 38-42
    if [[ -n "$gc" ]]; then metric "01_fastqc" "gc_content"      "$gc" "%"     "40-55" "$s"; fi
  done

  ok "FastQC 完成：$QC/<sample>/*_fastqc.html"
  mark_done qc
}
