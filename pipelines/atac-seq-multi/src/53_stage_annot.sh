#!/usr/bin/env bash
# =============================================================================
#  src/53_stage_annot.sh —— ⑫ consensus peak 的基因组注释
#
#  注释对象是 **consensus peak**，不是某个样本自己的 peak。原因：
#    "这组差异 peak 落在启动子还是增强子"是组水平的结论，用单样本的 peak 集
#    回答不了。consensus 集是所有样本共享的口径，注释结果才能和 ⑫ 的差异表对上。
#
#  判读要点：ATAC 的 peak 应该以 distal intergenic + intron 为主（合计 50–70%），
#  promoter 20–35%。promoter 超过 60% 通常是 TSS 附近高信号把 peak 全吸过去了。
# =============================================================================

stage_annot() {
  section "⑫ consensus peak 注释"
  need annotatePeaks.pl
  need python3
  need_file "$CONSENSUS_BED" "★ consensus peak（先跑 --stages consensus）"

  local outdir="$ANN/all"
  mkdir -p "$outdir"
  local stats="$outdir/annostats.txt"

  runpipe "annotatePeaks.pl '$CONSENSUS_BED' '$HOMER_GENOME' -annStats '$stats' > '$outdir/annotated_peaks.txt'"

  run "$PYTHON" "$PROJECT_ROOT/src/py/annot_dist.py" \
      --annstats "$stats" \
      --out "$outdir/annotation_distribution.tsv" \
      --png "$outdir/annotation_distribution.png"

  # 第二条注释路线（可选）：和 HOMER 用不同的注释库，promoter 占比接近才可信
  if (( DRY_RUN )) || Rscript -e \
      'if (!requireNamespace("ChIPpeakAnno", quietly=TRUE)) quit(status=1)' >/dev/null 2>&1; then
    local ca="$ANN/chippeakanno"
    mkdir -p "$ca"
    run Rscript "$PROJECT_ROOT/src/py/chippeakanno.R" \
        --peaks "$CONSENSUS_BED" --outdir "$ca" --sample "consensus"
  else
    warn "R 里没有 ChIPpeakAnno，跳过第二条注释路线（HOMER 的结果不受影响）"
  fi

  (( DRY_RUN )) && { mark_done annot; return 0; }

  local name count pct n=0
  while IFS=$'\t' read -r name count pct; do
    [[ "$name" == "annotation" || -z "$name" ]] && continue
    case "$name" in
      Total|total|TOTAL)
        metric "23_annotate" "peaks_annotated" "$count" "peaks" ""
        continue ;;
    esac
    n=$(( n + 1 ))
    metric "23_annotate" "$(slug "$name")_pct"   "$pct"   "%"     ""
    metric "23_annotate" "$(slug "$name")_count" "$count" "peaks" ""
  done < "$outdir/annotation_distribution.tsv"

  ok "注释完成：${n} 类 → $outdir/"
  mark_done annot
}
