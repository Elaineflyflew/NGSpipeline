#!/usr/bin/env bash
# =============================================================================
#  src/33_stage_bam.sh —— ④ 过滤排序  ⑤ Tn5 偏移  ⑥ 重排（每样本）
#
#  顺序不能改：
#    ④ 先去掉 chrM 和低 MAPQ。chrM 占 20–30% 是 ATAC 常态，不去掉后面
#      的 TLEN 分箱和 peak calling 都会被线粒体信号淹没。
#    ⑤ alignmentSieve --ATACshift 把每条 read 的 5' 端 +4 / 3' 端 −5。
#    ⑥ shift 之后**必须重排**：alignmentSieve 只保留前 11 个字段，
#      坐标被挪动后顺序已乱，直接 index 会得到错误的区间索引。
# =============================================================================

stage_bam() {
  section "④⑤⑥ 过滤 → Tn5 偏移 → 重排（${#SAMPLES[@]} 个样本）"
  need samtools
  need alignmentSieve

  local expr; expr=$(contig_expr)

  local i s raw srt shift srt2
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    raw="$MAP/$s/${s}.raw.bam"
    srt=$(bam_srt "$s"); shift=$(bam_shift "$s"); srt2=$(bam_srt2 "$s")
    need_file "$raw" "[$s] ③ 的 raw.bam（先跑 --stages align）"

    log "[$s] ④ 过滤 MAPQ>=$MIN_MAPQ + 去 chrM"
    runpipe "samtools view -@ $THREADS -b -q $MIN_MAPQ -e '$expr' '$raw' \
             | samtools sort -@ $THREADS -m $SORT_MEM -T '$TMPD/.tmp4_$s' -o '$srt' -"
    run samtools index -@ "$THREADS" "$srt"

    log "[$s] ⑤ alignmentSieve --ATACshift"
    # deeptools 每线程开一个临时 BAM，线程数超过文件句柄上限会 Too many open files
    local st="$SIEVE_THREADS"
    (( st > THREADS )) && st="$THREADS"
    run alignmentSieve -p "$st" --ATACshift -b "$srt" -o "$shift"

    log "[$s] ⑥ 重排"
    run samtools sort -@ "$THREADS" -m "$SORT_MEM" -T "$TMPD/.tmp6_$s" -o "$srt2" "$shift"
    run samtools index -@ "$THREADS" "$srt2"
  done

  (( DRY_RUN )) && { mark_done bam; return 0; }

  local total pp dup_n dup_pct ins nf fstat
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    srt=$(bam_srt "$s"); srt2=$(bam_srt2 "$s")
    fstat="$BAM/$s/${s}.srt.flagstat.txt"
    samtools flagstat -@ "$THREADS" "$srt" > "$fstat"
    samtools stats    -@ "$THREADS" "$srt" > "$BAM/$s/${s}.srt.stats.txt"

    # "20000000 + 0 in total (QC-passed reads + QC-failed reads)"
    # "25177548 + 0 properly paired (25177548 : 100.00%)"
    # properly paired 的百分号在最后一个字段，老版本写成 "(100.00% : N/A)"，
    # 所以不能取固定列号 —— 扫第一个含 % 的字段。
    total=$(awk '$2=="+" && $5=="total" {print $1; exit}' "$fstat")
    pp=$(awk '/properly paired/ {
                for (i = 1; i <= NF; i++)
                  if ($i ~ /%/) { gsub(/[()%]/, "", $i); print $i; exit }
              }' "$fstat")
    dup_n=$(awk '$4=="duplicates" {print $1; exit}' "$fstat")
    dup_pct=$(awk -v d="${dup_n:-0}" -v t="${total:-0}" 'BEGIN{printf "%.2f", (t>0? d*100/t : 0)}')
    ins=$(stats_field "$BAM/$s/${s}.srt.stats.txt" "insert size average")

    metric "04_bam_filter" "reads_after_filter" "${total:-NA}" "reads" ""      "$s"
    metric "04_bam_filter" "proper_pair_rate"   "${pp:-NA}"    "%"     ">80"   "$s"
    # 本流程不做 markdup（MACS2 用 --keep-dup all），flagstat 的 duplicates 恒为 0。
    # 报成 0% 会被读成"没有重复"——这是假信息，所以显式 NA，
    # 真实重复水平看 ② 的 fastp 估计值。
    metric "04_bam_filter" "duplicates_flagged" "$dup_pct"    "%"     ""      "$s"
    metric "04_bam_filter" "duplicate_rate"     "NA"          "%"     ""      "$s"
    metric "04_bam_filter" "insert_size_mean"   "${ins:-NA}"  "bp"    "150-500" "$s"

    # 字段数必须是 11：少一个说明 tag 被丢，后续 bedtools / HOMER 读不出链方向
    samtools view "$srt2" 2>/dev/null | head -1 > "$TMPD/.f1_$s.sam" || true
    nf=$(awk -F'\t' 'NF{print NF; exit}' "$TMPD/.f1_$s.sam")
    rm -f "$TMPD/.f1_$s.sam"
    [[ "${nf:-0}" == "11" ]] || die "[$s] ⑥ 之后 SAM 字段数为 ${nf}（应为 11）"
    metric "06_resort" "bam_field_count" "11" "fields" "11-11" "$s"

    log "[$s] 过滤后 ${total} reads，重复率标记 ${dup_pct}%，插入长度 ${ins:-?}"
  done

  ok "④⑤⑥ 完成：$BAM/<sample>/*.srt2.bam"
  mark_done bam
}
