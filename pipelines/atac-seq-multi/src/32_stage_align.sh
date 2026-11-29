#!/usr/bin/env bash
# =============================================================================
#  src/32_stage_align.sh —— ③ bowtie2 比对（每样本）
#
#  产物是 raw.bam（全部比对上的 reads，**未过滤**），不是 srt.bam。
#  为什么多留这一层：
#    · chrM 占比只能在过滤前算 —— 过滤后 chrM 已经没了，回头再想算就没数据
#    · 过滤前后 reads 数的差值就是"被丢弃的比例"，这是判断 MAPQ 阈值是否
#      过严的唯一依据
#    · ④ 重跑时不用重新比对
#  代价是每样本多一份 BAM（20M reads 约 1.5 GB），用 KEEP_RAW=0 可以跳过。
# =============================================================================

stage_align() {
  section "③ bowtie2 比对（${#SAMPLES[@]} 个样本）"
  need bowtie2
  need samtools

  need_var "$BT2" "没找到 bowtie2 索引 —— 跑 deploy/deploy.sh bt2"
  if [[ -n "$BT2" ]]; then need_bt2 "$BT2"; fi

  local i s r1 r2 raw txt sam
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"; r1="$TRIM/$s/${s}.clean_R1.fastq.gz"; r2="$TRIM/$s/${s}.clean_R2.fastq.gz"
    raw="$MAP/$s/${s}.raw.bam"
    txt="$MAP/$s/${s}.bowtie2.txt"
    need_file "$r1" "[$s] ② 的清洗后 R1（先跑 --stages trim）"

    log "[$s] bowtie2 → $(basename "$raw")"
    if (( KEEP_SAM )); then
      sam="$MAP/$s/${s}.sam"
      run bowtie2 "${BT2_OPTS[@]}" -p "$THREADS" -x "$BT2" -1 "$r1" -2 "$r2" \
          --rg-id "$s" --rg "SM:$s" --rg PL:ILLUMINA -S "$sam" 2> "$txt"
      runpipe "samtools sort -@ $THREADS -m $SORT_MEM -T '$TMPD/.tmp_$s' -o '$raw' '$sam'"
    else
      runpipe "bowtie2 ${BT2_OPTS[*]} -p $THREADS -x '$BT2' -1 '$r1' -2 '$r2' \
               --rg-id $s --rg SM:$s --rg PL:ILLUMINA 2> '$txt' \
               | samtools sort -@ $THREADS -m $SORT_MEM -T '$TMPD/.tmp_$s' -o '$raw' -"
    fi
    run samtools index -@ "$THREADS" "$raw"
  done

  (( DRY_RUN )) && { mark_done align; return 0; }

  local rate total chrm frac
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    raw="$MAP/$s/${s}.raw.bam"
    txt="$MAP/$s/${s}.bowtie2.txt"

    rate=$(awk '/overall alignment rate/ {gsub(/%/,"",$1); print $1; exit}' "$txt" 2>/dev/null || true)
    if [[ -n "$rate" ]]; then metric "03_bowtie2" "overall_alignment_rate" "$rate" "%" ">95" "$s"; fi

    # idxstats 每行：contig  length  mapped  unmapped
    # 用 awk 一次扫完，比 grep chrM 稳（chrM_alt 不会被误算）
    local counts
    counts=$(samtools idxstats "$raw" 2>/dev/null \
             | awk -F'\t' '$1=="*"{next} {t+=$3; if($1=="chrM") m+=$3} END{printf "%d\t%d", t, m+0}')
    total=${counts%%$'\t'*}; chrm=${counts##*$'\t'}
    if [[ "${total:-0}" -gt 0 ]]; then
      frac=$(awk -v m="$chrm" -v t="$total" 'BEGIN{printf "%.4f", m/t}')
      metric "03_bowtie2" "chrm_reads"     "$chrm"  "reads" ""      "$s"
      metric "03_bowtie2" "chrm_fraction"  "$frac"  "ratio" "<0.05" "$s"
      log "[$s] 比对率 ${rate}%，chrM 占 ${frac}"
    fi
  done

  ok "比对完成：$MAP/<sample>/*.raw.bam"
  mark_done align
}
