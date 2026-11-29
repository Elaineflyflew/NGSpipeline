#!/usr/bin/env bash
# =============================================================================
#  src/31_stage_trim.sh —— ② fastp 修剪 + 清洗后复检（每样本）
#
#  ATAC 的两个注意点（和单样本一致）：
#    · 不开 --trim_poly_g：非 NovaSeq 建库没有 polyG 偏好，开了会误削真实碱基
#    · -q 不压到 20 以上：Tn5 插入位点附近的低质量碱基被削掉，切割位点会偏移
#
#  多样本额外要盯一件事：**保留率的一致性**。某个样本保留率 60%、其他 95%，
#  往往说明那个样本接头污染严重或降解，后面它的 peak 数会明显偏少。
# =============================================================================

stage_trim() {
  section "② fastp 修剪 + 清洗后复检（${#SAMPLES[@]} 个样本）"
  need fastp
  need fastqc
  fastqc_probe

  local i s r1 r2 o1 o2 json html
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"; r1="${S_R1[$i]}"; r2="${S_R2[$i]}"
    o1="$TRIM/$s/${s}.clean_R1.fastq.gz"
    o2="$TRIM/$s/${s}.clean_R2.fastq.gz"
    json="$TRIM/$s/${s}.fastp.json"
    html="$TRIM/$s/${s}.fastp.html"
    log "[$s] fastp"
    run fastp -i "$r1" -I "$r2" -o "$o1" -O "$o2" \
              "${FASTP_OPTS[@]}" -w "$THREADS" -j "$json" -h "$html"
    run fastqc -t "$THREADS" ${FASTQC_EXTRA[@]+"${FASTQC_EXTRA[@]}"} --outdir "$QCC/$s" "$o1" "$o2"
    run "$PYTHON" "$PROJECT_ROOT/src/py/fastp_stats.py" \
        --json "$json" --out "$METRIC/02_fastp.${s}.tsv" --step 02_fastp
  done

  (( DRY_RUN )) && { mark_done trim; return 0; }

  local kept q30
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    kept=$(awk -F'\t' '$2=="reads_retained"{print $3}' "$METRIC/02_fastp.${s}.tsv" 2>/dev/null | head -1)
    q30=$(awk  -F'\t' '$2=="q30_after_trim"{print $3}'  "$METRIC/02_fastp.${s}.tsv" 2>/dev/null | head -1)
    log "[$s] 保留率 ${kept:-?}，Q30 ${q30:-?}"
  done
  ok "fastp 完成：$TRIM/<sample>/"
  mark_done trim
}
