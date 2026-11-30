#!/usr/bin/env bash
# =============================================================================
#  src/55_stage_diffmotif.sh —— ★ 差异 peak 的 motif 富集
#
#  为什么 UP 和 DOWN 要分开跑：
#    "差异开放"的方向本身就是生物学结论。上调区域富集到的 motif 是"这组
#    条件下被激活的调控因子"，下调区域富集到的是"被关闭的"。混在一起跑，
#    两套 motif 互相稀释，最强的那个往往只是数量多的那一侧的。
#
#  输入是 ⑫ 输出的 narrowPeak（按 |log2FC| 降序，已按 DIFF_MOTIF_TOPN 截断）。
# =============================================================================

stage_diffmotif() {
  section "★ 差异 peak 的 motif（UP / DOWN 分开）"
  need findMotifsGenome.pl
  need_var "$HOMER_MOTIFS" "没找到 HOMER 的 known.motifs —— 跑 deploy/deploy.sh homer"

  local mt="${MOTIF_THREADS:-8}"
  (( mt > THREADS )) && mt="$THREADS"
  (( mt < 1 )) && mt=1

  local denovo_opt="-nomotif"
  (( ${MOTIF_DENOVO:-0} )) && denovo_opt=""

  if (( DRY_RUN )); then
    # dry-run 时 ⑫ 还没跑，UP/DOWN 文件不存在。用占位名演示命令形状，
    # 让 --dry-run 的输出仍然能核对参数拼得对不对。
    printf '[dry-run] findMotifsGenome.pl %s/<contrast>.UP.narrowPeak %s %s/<contrast>/UP -size %s -mask -mknown %s %s -p %s\n' \
        "$DB" "$HOMER_GENOME" "$DIFFMOTIF" "$MOTIF_SIZE" "$HOMER_MOTIFS" "$denovo_opt" "$mt"
    printf '[dry-run] findMotifsGenome.pl %s/<contrast>.DOWN.narrowPeak %s %s/<contrast>/DOWN -size %s -mask -mknown %s %s -p %s\n' \
        "$DB" "$HOMER_GENOME" "$DIFFMOTIF" "$MOTIF_SIZE" "$HOMER_MOTIFS" "$denovo_opt" "$mt"
    mark_done diffmotif
    return 0
  fi

  local f slug dir n
  local npair=0
  # 重跑时先清旧指标：对比名/方向名一变，旧行会以另一套 bench 值留着，
  # 报告里就会出现已经不存在的对比。
  clear_metrics 25_diffmotif
  for f in "$DB"/*.UP.narrowPeak "$DB"/*.DOWN.narrowPeak; do
    [[ -s "$f" ]] || continue
    slug=$(basename "$f" .narrowPeak)          # <contrast>.UP
    dir="$DIFFMOTIF/$slug"

    n=$(wc -l < "$f" | tr -d ' ')
    # HOMER 在 <10 个区域上给出的富集没有统计意义，直接跳过并说明原因
    if (( n < 10 )); then
      warn "[$slug] 只有 ${n} 个区域，太少不做 motif"
      continue
    fi

    log "[$slug] findMotifsGenome（${n} 个区域）"
    runpipe "findMotifsGenome.pl '$f' '$HOMER_GENOME' '$dir' \
             -size $MOTIF_SIZE -mask -mknown '$HOMER_MOTIFS' $denovo_opt -p $mt \
             > '$LOGS/${slug}.diffmotif.log' 2>&1"

    npair=$(( npair + 1 ))
  done

  if (( npair == 0 )); then
    warn "没有可用的 UP/DOWN peak（⑫ 没跑或差异 peak 太少），跳过差异 motif"
    mark_done diffmotif
    return 0
  fi

  # ---- 指标 + 整理表 ----
  local known best nmotif
  for f in "$DB"/*.UP.narrowPeak "$DB"/*.DOWN.narrowPeak; do
    [[ -s "$f" ]] || continue
    slug=$(basename "$f" .narrowPeak)
    dir="$DIFFMOTIF/$slug"
    known="$dir/knownResults.txt"
    [[ -s "$known" ]] || continue

    best=$(awk -F'\t' 'NR==2{print $1}' "$known")
    nmotif=$(awk 'END{print NR-1}' "$known")
    run "$PYTHON" "$PROJECT_ROOT/src/py/motif_top.py" \
        --known "$known" --out "$dir/top_motifs.tsv" --top 15

    metric "25_diffmotif" "top_motif" "$best"   ""        "$slug"
    metric "25_diffmotif" "n_motifs"  "$nmotif" "motifs"  "$slug"
    log "[$slug] 最强 motif: ${best:-无}"
  done

  ok "差异 motif 完成：$DIFFMOTIF/"
  mark_done diffmotif
}
