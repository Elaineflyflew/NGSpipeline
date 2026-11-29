#!/usr/bin/env bash
# =============================================================================
#  src/34_stage_frag.sh —— ⑦ 按 |TLEN| 分箱（每样本）
#
#  147 bp 是"缠绕一个核小体"的长度，这个阈值只在**已做 Tn5 偏移**的
#  srt2.bam 上才成立。用未偏移的 srt.bam 分档，判定窗口整体错位约 9 bp，
#  NFR 档会系统性偏少。
#
#  多样本的用处：横向看 NFR 占比。某个样本 NFR 明显偏低，通常是消化不足
#  或细胞状态差 —— 它的 peak 数偏少就找到了原因，而不是"生物学差异"。
# =============================================================================

frag_bench() {
  case "$1" in
    nfr)  printf '>0.30' ;;
    mono) printf '0.20-0.40' ;;
    *)    printf '' ;;
  esac
}

stage_frag() {
  section "⑦ TLEN 分箱（${#SAMPLES[@]} 个样本）"
  need samtools
  need python3

  local i s srt2
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    srt2=$(bam_srt2 "$s")
    need_file "$srt2" "[$s] ⑥ 的 srt2.bam（先跑 --stages bam）"
    log "[$s] 分档"
    run "$PYTHON" "$PROJECT_ROOT/src/py/frag_bin.py" \
        --bam "$srt2" --outdir "$FRAG/$s" --bamdir "$BAM/$s" \
        --sample "$s" \
        --nfr-max "$TLEN_NFR_MAX" --mono-max "$TLEN_MONO_MAX" \
        --threads "$THREADS"
  done

  (( DRY_RUN )) && { mark_done frag; return 0; }

  local stats bin frags frac mean med nfr mono poly
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    stats="$FRAG/$s/${s}.fragbin_stats.tsv"
    [[ -s "$stats" ]] || { warn "[$s] 没有 fragbin_stats.tsv，跳过指标"; continue; }
    while IFS=$'\t' read -r bin frags frac mean med; do
      [[ "$bin" == "bin" || -z "$bin" ]] && continue
      metric "07_fragbin" "${bin}_fragments"     "$frags" "fragments" ""              "$s"
      metric "07_fragbin" "${bin}_fraction"      "$frac"  "ratio"     "$(frag_bench "$bin")" "$s"
      metric "07_fragbin" "${bin}_median_length" "$med"   "bp"        ""              "$s"
    done < "$stats"

    nfr=$(awk -F'\t' '$1=="nfr"{print $3}'  "$stats")
    mono=$(awk -F'\t' '$1=="mono"{print $3}' "$stats")
    poly=$(awk -F'\t' '$1=="poly"{print $3}' "$stats")
    log "[$s] NFR ${nfr} / 单核小体 ${mono} / 多核小体 ${poly}"
  done

  ok "分档完成：$FRAG/<sample>/"
  mark_done frag
}
