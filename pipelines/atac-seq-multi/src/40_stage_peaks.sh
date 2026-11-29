#!/usr/bin/env bash
# =============================================================================
#  src/40_stage_peaks.sh —— ⑧ MACS2 peak calling  ⑨ 去 ENCODE 黑名单（每样本）
#
#  默认只跑 all 路线（FRACS="all"）。原因：
#    · IDR 和 DiffBind 用的都是全部片段的 peak
#    · NFR / mono 在多样本下只是 N 倍耗时，而且不参与差异分析
#  要对比片段子集就 --fracs all,nfr,mono，产物会按 <sample>.<frac> 分开。
#
#  -f BAMPE 用 reads 的真实跨度定义片段；此时 MACS2 会把 --shift/--extsize
#  强制归零，传了不报错但静默无效，所以不传。
# =============================================================================

stage_peaks() {
  section "⑧ MACS2 peak calling（${#SAMPLES[@]} 样本 × ${FRACS} 路线）"
  need macs2
  need bedtools

  local i s frac bam
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for frac in $FRACS; do
      bam=$(frac_bam "$s" "$frac")
      need_file "$bam" "[$s] ⑦ 的 ${frac} 路线 BAM（先跑 --stages frag）"
      log "[$s] MACS2 路线 $frac"
      run macs2 callpeak -t "$bam" -f BAMPE "${MACS2_OPTS[@]}" \
          -g "$MACS2_GSIZE" -q "$MACS2_QVALUE" \
          -n "${s}.${frac}" --outdir "$PEAK/$s" 2> "$PEAK/$s/${s}.${frac}.macs2.log"
    done
  done

  # ---- ⑨ 黑名单 ----
  section "⑨ 去 ENCODE 黑名单"
  if [[ -z "$BLACKLIST" ]]; then
    warn "没有黑名单 BED，⑨ 退化成原样拷贝（跑 deploy/deploy.sh blacklist 可补）"
  fi

  local raw filt
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for frac in $FRACS; do
      raw=$(peaks_raw "$s" "$frac")
      filt=$(peaks_of  "$s" "$frac")
      if [[ -n "$BLACKLIST" ]]; then
        runpipe "bedtools intersect -v -a '$raw' -b '$BLACKLIST' > '$filt'"
      else
        runpipe "cp '$raw' '$filt'"
      fi
    done
  done

  (( DRY_RUN )) && { mark_done peaks; return 0; }

  local n before after pct
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for frac in $FRACS; do
      raw=$(peaks_raw "$s" "$frac"); filt=$(peaks_of "$s" "$frac")
      n=$(wc -l < "$filt" 2>/dev/null || echo 0)
      metric "08_macs2" "peaks_${frac}" "$n" "peaks" "20k-120k" "$s"

      before=$(wc -l < "$raw" 2>/dev/null || echo 0)
      after=$(wc -l  < "$filt" 2>/dev/null || echo 0)
      pct=$(awk -v a="$before" -v b="$after" 'BEGIN{printf "%.2f", (a>0? (a-b)*100/a : 0)}')
      metric "09_blacklist" "peaks_${frac}_before_blacklist" "$before" "peaks" ""   "$s"
      metric "09_blacklist" "peaks_${frac}_after_blacklist"  "$after"  "peaks" "20k-120k" "$s"
      metric "09_blacklist" "blacklist_removed_${frac}"      "$pct"    "%"     "<1" "$s"
      log "[$s] 路线 ${frac}: ${before} → ${after}（剔除 ${pct}%）"
    done
  done

  ok "peak calling 完成：$PEAK/<sample>/"
  mark_done peaks
}
