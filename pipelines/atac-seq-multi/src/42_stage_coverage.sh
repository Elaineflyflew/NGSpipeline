#!/usr/bin/env bash
# =============================================================================
#  src/42_stage_coverage.sh —— ⑪ bigWig 信号轨 + TSS 富集（每样本）
#
#  bamCoverage 的三个开关都有理由：
#    --ignoreDuplicates        PCR 重复会在信号图上造成"假高峰"
#    --blackListFileName       着丝粒/端粒/rDNA 高拷贝区同理
#    --extendReads            双端数据按真实片段延伸，这才是 ATAC 的信号单位
#
#  多样本多做一步：把所有样本的 bigWig 放进同一个 computeMatrix，
#  画一张叠加的 TSS profile。单样本的 TSS 图只能看"有没有富集"，
#  叠加图能直接看出"哪个样本的富集弱"，这比逐个翻 PDF 快得多。
# =============================================================================

stage_coverage() {
  section "⑪ bigWig + TSS 富集（${#SAMPLES[@]} 个样本）"
  need bamCoverage
  need computeMatrix
  need plotProfile
  need python3

  local i s srt2 bw
  local bl=() ig=()
  if [[ -n "$BLACKLIST" ]]; then bl=(--blackListFileName "$BLACKLIST"); fi
  if [[ -n "$IGNORE_FOR_NORM" ]]; then ig=(--ignoreForNormalization "$IGNORE_FOR_NORM"); fi

  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    srt2=$(bam_srt2 "$s"); bw=$(bw_of "$s")
    need_file "$srt2" "[$s] ⑥ 的 srt2.bam（先跑 --stages bam）"
    log "[$s] bamCoverage"
    run bamCoverage -p "$THREADS" --ignoreDuplicates \
        ${bl[@]+"${bl[@]}"} ${ig[@]+"${ig[@]}"} \
        -bs "$BW_BINSIZE" --normalizeUsing "$BW_NORM" --extendReads \
        -b "$srt2" -o "$bw"
  done

  # ---- TSS BED：全样本共用，做一次就够 ----
  if tss_bed_ready; then
    log "TSS BED 已存在，复用: $TSS_BED"
  elif [[ -n "$GTF" ]]; then
    run "$PYTHON" "$PROJECT_ROOT/src/py/tss_prep.py" --gtf "$GTF" --out "$TSS_BED"
  else
    warn "没有 GTF，跳过 TSS 富集（deploy/deploy.sh annotation 可补）"
    mark_done coverage
    return 0
  fi

  # ---- 每样本单独的 matrix + score ----
  local matrix
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    matrix="$TSS/$s/${s}.tss_matrix.gz"
    log "[$s] computeMatrix"
    run computeMatrix reference-point -S "$(bw_of "$s")" -R "$TSS_BED" \
        -b "$TSS_FLANK" -a "$TSS_FLANK" -bs "$TSS_BIN" \
        --referencePoint TSS --missingDataAsZero \
        -p "$THREADS" -o "$matrix"

    run plotProfile -m "$matrix" -o "$TSS/$s/${s}.tss_profile.pdf" \
        --outFileNameData "$TSS/$s/${s}.tss_profile_data.tsv" \
        --plotTitle "TSS enrichment ($s)" \
        --yAxisLabel "mean coverage ($BW_NORM)"

    run "$PYTHON" "$PROJECT_ROOT/src/py/tss_score.py" \
        --matrix "$matrix" --flank "$TSS_FLANK" --window "$TSS_WINDOW" \
        --out "$TSS/$s/${s}.tss_score.tsv"
  done

  # ---- 所有样本叠加图 ----
  local -a bws=() labels=()
  for i in "${!SAMPLES[@]}"; do
    bws+=("$(bw_of "${SAMPLES[$i]}")")
    labels+=("${SAMPLES[$i]}")
  done
  local allmx="$TSS/all_samples.tss_matrix.gz"
  run computeMatrix reference-point -S "${bws[@]}" -R "$TSS_BED" \
      -b "$TSS_FLANK" -a "$TSS_FLANK" -bs "$TSS_BIN" \
      --referencePoint TSS --missingDataAsZero \
      -p "$THREADS" -o "$allmx"
  run plotProfile -m "$allmx" -o "$TSS/all_samples.tss_profile.pdf" \
      --plotTitle "TSS enrichment (all samples)" \
      --yAxisLabel "mean coverage ($BW_NORM)" \
      --samplesLabel "${labels[@]}" --perGroup

  (( DRY_RUN )) && { mark_done coverage; return 0; }

  local key val
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    while IFS=$'\t' read -r key val; do
      case "$key" in
        tss_enrichment_score) metric "11_coverage" "tss_enrichment_score" "$val" "fold" ">6" "$s" ;;
        tss_signal_mean)      metric "11_coverage" "tss_signal_mean"      "$val" ""     ""   "$s" ;;
        flank_signal_mean)    metric "11_coverage" "flank_signal_mean"    "$val" ""     ""   "$s" ;;
        n_tss_regions)        metric "11_coverage" "n_tss_regions"        "$val" "genes" ""  "$s" ;;
        *) ;;
      esac
    done < "$TSS/$s/${s}.tss_score.tsv"

    log "[$s] TSS 富集 $(awk -F'\t' '$1=="tss_enrichment_score"{print $2}' "$TSS/$s/${s}.tss_score.tsv")×"
  done

  ok "coverage 完成：$COV/, $TSS/"
  mark_done coverage
}
