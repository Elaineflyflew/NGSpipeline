#!/usr/bin/env bash
# =============================================================================
#  src/52_stage_diffbind.sh —— ★ DiffBind 差异可及性分析
#
#  这一步是多样本流程和单样本流程的分水岭：
#    单样本只能说"这个样本哪里开放"
#    多样本 + DiffBind 才能说"两组之间哪里差异开放，差多少，有多显著"
#
#  为什么固定 consensus peak 集：
#    见 diffbind.R 头部注释 —— 各样本各用自己的 peak，跨样本就没有可比区间。
#
#  三道产出：
#    12_diffbind/<contrast>.report.tsv   DiffBind 全量结果（未过滤阈值）
#    12_diffbind/<contrast>.UP/DOWN.narrowPeak  给 ⑮ 差异 motif 用
#    12_diffbind/<contrast>.volcano.png 火山图
#
#  失败处理：DiffBind 依赖 R + Bioconductor，装不上的机器不少。缺包时
#  只警告并跳过，不中断主链 —— 上游 QC 和 consensus 结果仍然有效。
# =============================================================================

stage_diffbind() {
  section "★ DiffBind 差异可及性"

  local ngroups
  ngroups=$(groups_list | wc -l | tr -d ' ')
  if (( ngroups < 2 )); then
    warn "只有 ${ngroups} 个分组，跳过 DiffBind（至少需要 2 组）"
    mark_done diffbind
    return 0
  fi

  need_file "$CONSENSUS_BED" "★ consensus peak（先跑 --stages consensus）"

  # ---- 1. 生成 DiffBind 的 sample sheet ----
  # 列名是 DiffBind 规定的，不能改：
  #   SampleID Condition Replicate bamReads Peaks PeakCaller
  local csv="$DB/diffbind_sample_sheet.csv"
  local i s
  if (( DRY_RUN )); then
    printf '[dry-run] 写 %s（%d 行）\n' "$csv" "${#SAMPLES[@]}"
  else
    {
      printf 'SampleID,Condition,Replicate,bamReads,Peaks,PeakCaller\n'
      for i in "${!SAMPLES[@]}"; do
        s="${SAMPLES[$i]}"
        printf '%s,%s,%s,%s,%s,narrow\n' \
          "$s" "${S_GROUP[$i]}" "${S_REP[$i]}" "$(bam_srt2 "$s")" "$(peaks_of "$s" "all")"
      done
    } > "$csv"
    log "DiffBind 样本表: $csv"
  fi

  # ---- 2. 选一个装了 DiffBind 的 R ----
  local rscript=""
  if rscript=$(pick_rscript DiffBind 2>/dev/null); then
    log "R: ${rscript}（有 DiffBind）"
  else
    rscript=$(find_tool Rscript 2>/dev/null || true)
    if [[ -z "$rscript" ]]; then
      warn "没有 Rscript，跳过 DiffBind（装：mamba install -c bioconda r-diffbind）"
      mark_done diffbind
      return 0
    fi
    warn "找到 $rscript 但里面没有 DiffBind —— 大概率会失败，先试一次"
  fi

  # ---- 3. 跑 DiffBind ----
  # 重跑前先清掉上一次的产物。对比名是由组名拼出来的，改过样本表或改过命名
  # 规则之后，旧的 <旧对比名>.report.tsv 会留在目录里，报告一 glob 就把同一组
  # 对比读两遍（实测残留 1.report.tsv + Mock_vs_HCV.report.tsv，报告里出现两个对比）。
  if (( ! DRY_RUN )); then
    rm -f "$DB"/*.report.tsv "$DB"/*.diff.tsv "$DB"/*.stats.tsv \
          "$DB"/*.narrowPeak "$DB"/*.volcano.png \
          "$DB"/diffbind_contrasts.tsv "$DB"/diffbind_norm_counts.tsv \
          "$DB"/diffbind_pca.pdf "$DB"/diffbind_method.txt 2>/dev/null || true
    # 指标同理：对比名一改，旧的 22_diffbind.<旧名>.tsv 会留在 metrics/ 里，
    # 报告就会把同一个对比当成两套结果。
    clear_metrics 22_diffbind
  fi

  local rc=0
  if (( DRY_RUN )); then
    printf '[dry-run] '
    show "$rscript" "$PROJECT_ROOT/src/py/diffbind.R" --sheet "$csv" \
         --outdir "$DB" --method "$DIFF_METHOD" --fdr "$DIFF_FDR" \
         --lfc "$DIFF_LFC" --consensus "$CONSENSUS_BED" \
         --min-members "$DIFF_MIN_MEMBERS"
  else
    printf '+ '
    show "$rscript" "$PROJECT_ROOT/src/py/diffbind.R" --sheet "$csv" \
         --outdir "$DB" --method "$DIFF_METHOD" --fdr "$DIFF_FDR" \
         --lfc "$DIFF_LFC" --consensus "$CONSENSUS_BED" \
         --min-members "$DIFF_MIN_MEMBERS"
    "$rscript" "$PROJECT_ROOT/src/py/diffbind.R" --sheet "$csv" \
        --outdir "$DB" --method "$DIFF_METHOD" --fdr "$DIFF_FDR" \
        --lfc "$DIFF_LFC" --consensus "$CONSENSUS_BED" \
        --min-members "$DIFF_MIN_MEMBERS" || rc=$?
    if (( rc != 0 )); then
      warn "DiffBind 失败（退出码 ${rc}）—— 跳过差异分析，上游结果不受影响"
      warn "常见原因：R 里没有 DiffBind / DESeq2，或 bamReads 缺 .bai"
      mark_done diffbind
      return 0
    fi
  fi

  # ---- 4. 每个对比切 UP / DOWN + 火山图 ----
  local rep slug contrast
  for rep in "$DB"/*.report.tsv; do
    [[ -s "$rep" ]] || continue
    slug=$(basename "$rep" .report.tsv)
    # 文件名是 slug 化的，真实对比名从 diffbind_contrasts.tsv 里找回来
    contrast=$(awk -F'\t' -v s="$slug" '
      function slugify(x,  y) {
        y = tolower(x); gsub(/[^a-z0-9]+/, "_", y); gsub(/^_+|_+$/, "", y); return y
      }
      NR > 1 && slugify($1) == s { print $1; exit }' "$DB/diffbind_contrasts.tsv" 2>/dev/null)
    [[ -n "$contrast" ]] || contrast="$slug"

    run "$PYTHON" "$PROJECT_ROOT/src/py/diff_peaks.py" \
        --report "$rep" --outdir "$DB" --contrast "$slug" \
        --fdr "$DIFF_FDR" --lfc "$DIFF_LFC"

    run "$PYTHON" "$PROJECT_ROOT/src/py/volcano.py" \
        --diff "$DB/${slug}.diff.tsv" --out "$DB/${slug}.volcano.png" \
        --title "$contrast" --fdr "$DIFF_FDR" --lfc "$DIFF_LFC"
  done

  (( DRY_RUN )) && { mark_done diffbind; return 0; }

  # ---- 5. 指标 ----
  local f up down tested
  for f in "$DB"/*.stats.tsv; do
    [[ -s "$f" ]] || continue
    slug=$(basename "$f" .stats.tsv)
    up=$(awk -F'\t' '$1=="up_peaks"{print $2}' "$f")
    down=$(awk -F'\t' '$1=="down_peaks"{print $2}' "$f")
    tested=$(awk -F'\t' '$1=="tested_peaks"{print $2}' "$f")
    metric "22_diffbind" "up_peaks"     "${up:-NA}"     "peaks" ""     "$slug"
    metric "22_diffbind" "down_peaks"   "${down:-NA}"   "peaks" ""     "$slug"
    metric "22_diffbind" "tested_peaks" "${tested:-NA}" "peaks" ""     "$slug"
    log "[$slug] UP ${up} / DOWN ${down}（共检验 ${tested} 个区域）"
  done

  ok "DiffBind 完成：$DB/"
  mark_done diffbind
}
