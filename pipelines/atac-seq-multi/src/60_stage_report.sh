#!/usr/bin/env bash
# =============================================================================
#  src/60_stage_report.sh —— ★ 汇总与报告
#
#  四件事：
#    1. metrics/*.tsv → summary.tsv（长表，逐指标 PASS/WARN）
#    2. metrics/*.tsv → multi_qc.tsv（宽表，行=样本，横向对比）
#    3. 两者 + 所有图 → 自包含 HTML 报告
#    4. MultiQC 聚合 fastqc / fastp / samtools（可选）
#
#  报告的重心不是"跑完了吗"，而是"这批数据能不能做差异分析，结论可不可信"。
# =============================================================================

stage_report() {
  section "★ 指标汇总 + 报告"
  need python3

  local samples_csv groups_csv
  samples_csv=$(printf '%s,' "${SAMPLES[@]}")
  groups_csv=$(printf '%s,' "${S_GROUP[@]}")

  run "$PYTHON" "$PROJECT_ROOT/src/py/collect_metrics.py" \
      --metrics "$METRIC" --out "$REP/summary.tsv"

  run "$PYTHON" "$PROJECT_ROOT/src/py/multi_qc.py" \
      --metrics "$METRIC" --samples "$samples_csv" --out "$REP/multi_qc.tsv"

  run "$PYTHON" "$PROJECT_ROOT/src/py/make_report_multi.py" \
      --results "$OUTDIR" --outdir "$REP" \
      --samples "$samples_csv" --groups "$groups_csv"

  if find_tool multiqc >/dev/null 2>&1; then
    need multiqc
    run multiqc -f -o "$REP" -n multiqc_report.html "$OUTDIR"
  else
    warn "没有 multiqc，跳过聚合页（report.html 不受影响）"
  fi

  (( DRY_RUN )) && { mark_done report; return 0; }

  local np nw nf
  np=$(awk -F'\t' 'NR>1 && $6=="PASS"' "$REP/summary.tsv" | wc -l | tr -d ' ')
  nw=$(awk -F'\t' 'NR>1 && $6=="WARN"' "$REP/summary.tsv" | wc -l | tr -d ' ')
  nf=$(awk -F'\t' 'NR>1 && $6=="FAIL"' "$REP/summary.tsv" | wc -l | tr -d ' ')
  metric "99_report" "metrics_pass" "$np" "metrics" ""
  metric "99_report" "metrics_warn" "$nw" "metrics" ""
  metric "99_report" "metrics_fail" "$nf" "metrics" ""

  ok "指标 PASS ${np} / WARN ${nw} / FAIL ${nf}"
  ok "报告: $REP/report.html"
  mark_done report
}
