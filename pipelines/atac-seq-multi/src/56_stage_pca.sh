#!/usr/bin/env bash
# =============================================================================
#  src/56_stage_pca.sh —— ★ 样本 PCA 与相关性
#
#  这是多样本分析里最便宜、最有价值的一张图：
#    · 样本按分组聚在一起 → 分组效应 > 批次效应，DiffBind 的结论可信
#    · 样本按建库日期/批次聚在一起 → 批次效应主导，差异 peak 里有一大半是假的
#    · 某个样本离所有点都很远 → 离群样本，考虑剔除后重跑 DiffBind
#
#  用 multiBamSummary 在 50 kb bin 上数 reads，再做 PCA 和 Pearson 相关。
#  不直接用 peak 区域：PCA 要看全局结构，用 peak 会人为放大差异。
# =============================================================================

stage_pca() {
  section "★ 样本 PCA + 相关性（${#SAMPLES[@]} 个样本）"
  need multiBamSummary
  need plotPCA
  need plotCorrelation

  local -a bams=() labels=()
  local i
  for i in "${!SAMPLES[@]}"; do
    bams+=("$(bam_srt2 "${SAMPLES[$i]}")")
    labels+=("${SAMPLES[$i]}")
    need_file "$(bam_srt2 "${SAMPLES[$i]}")" "[${SAMPLES[$i]}] ⑥ 的 srt2.bam"
  done

  local npz="$PCA/bam_summary.npz"

  # 不要给 multiBamSummary 加采样参数：它只有 bins / BED-file 两种模式，
  # 都没有 --downsample / --numberOfSamples（后者是 plotFingerprint 的）。
  # 实测传 --numberOfSamples 直接 "unrecognized arguments" 退出 2。
  # 50 kb bin 对 hg38 只有 ~6 万行，本来就不需要降采样。
  log "multiBamSummary bins（bin=${PCA_BINS}）"
  run multiBamSummary bins --bamfiles "${bams[@]}" --labels "${labels[@]}" \
      --binSize "$PCA_BINS" -p "$THREADS" -out "$npz"

  # 样本少于 3 个时 PCA 退化成一条线，没有解读价值，只出相关性图
  if (( ${#SAMPLES[@]} >= 3 )); then
    run plotPCA -in "$npz" -o "$PCA/pca.png" \
        --plotTitle "PCA of bin counts" --transpose
  else
    warn "只有 ${#SAMPLES[@]} 个样本，PCA 意义有限（至少 3 个才有结构）"
    run plotPCA -in "$npz" -o "$PCA/pca.png" --plotTitle "PCA of bin counts" --transpose || true
  fi

  run plotCorrelation -in "$npz" --corMethod pearson --whatToPlot heatmap \
      --plotNumbers --plotTitle "Pearson correlation (bin counts)" \
      -o "$PCA/correlation_pearson.png"

  (( DRY_RUN )) && { mark_done pca; return 0; }

  # 相关系数矩阵落成表：报告里要显示"组内 vs 组间"的平均相关
  run "$PYTHON" "$PROJECT_ROOT/src/py/corr_summary.py" \
      --npz "$npz" --out "$PCA/correlation_summary.tsv" \
      --groups "$(printf '%s,' "${S_GROUP[@]}")" \
      --samples "$(printf '%s,' "${SAMPLES[@]}")"

  if [[ -s "$PCA/correlation_summary.tsv" ]]; then
    local within between
    within=$(awk -F'\t' '$1=="mean_within_group_corr"{print $2}' "$PCA/correlation_summary.tsv")
    between=$(awk -F'\t' '$1=="mean_between_group_corr"{print $2}' "$PCA/correlation_summary.tsv")
    metric "26_pca" "mean_within_group_corr"  "${within:-NA}"  "r" ">0.9" ""
    metric "26_pca" "mean_between_group_corr" "${between:-NA}" "r" ""     ""
    log "组内平均相关 ${within:-?}，组间 ${between:-?}"
  fi

  ok "PCA 完成：$PCA/"
  mark_done pca
}
