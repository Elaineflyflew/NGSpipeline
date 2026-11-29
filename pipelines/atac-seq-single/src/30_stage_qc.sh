#!/usr/bin/env bash
# =============================================================================
#  src/30_stage_qc.sh —— ① 原始数据质控
#
#  看什么：reads 数、GC 分布、per-base quality、adapter content
#  结论用来定 ② 的参数：有接头才开 --detect_adapter_for_pe，Q30 低就压 -q
# =============================================================================

stage_qc() {
  section "① FastQC 原始质检"
  need fastqc
  # FastQC 的 -t 是"每个文件几个线程"，内部封顶 4；传 24 只会刷
  # 一排 "You can't use more than 4 threads per file" 的警告。
  local FQ_THREADS=$THREADS
  if (( FQ_THREADS > 4 )); then FQ_THREADS=4; fi
  fastqc_probe

  run fastqc -t "$FQ_THREADS" ${FASTQC_EXTRA[@]+"${FASTQC_EXTRA[@]}"} --outdir "$QC" "$R1" "$R2"
  (( DRY_RUN )) && { mark_done qc; return 0; }

  local stem z n gc
  stem=$(fastqc_stem "$R1")
  z="$QC/${stem}_fastqc.zip"
  n=$(fastqc_field "$z" "Total Sequences" || true)
  # FastQC 的 fastqc_data.txt 里这一行就叫 "%GC"（不是 "total %GC"），
  # 写错名字不会报错，只会静默拿到空值，报告里显示成 "GC ?%"。
  gc=$(fastqc_field "$z" "%GC" || true)

  [[ -n "$n" ]]  && metric "01_fastqc" "total_sequences" "$n"  "reads" ""
  # ATAC-seq 的开放染色质本身 GC 偏高，套 WGS 的 38-42 会每个样本都报警，
  # 这里用 40-55；确实怀疑 GC 偏差时看 FastQC 的 per-sequence GC 曲线更直接。
  [[ -n "$gc" ]] && metric "01_fastqc" "gc_content"      "$gc" "%"     "40-55"

  ok "FastQC 报告: $QC/*_fastqc.html（reads ${n:-?}，GC ${gc:-?}%）"
  mark_done qc
}
