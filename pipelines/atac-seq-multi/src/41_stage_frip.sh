#!/usr/bin/env bash
# =============================================================================
#  src/41_stage_frip.sh —— ⑩ FRiP + signal-to-noise（每样本）
#
#  FRiP 算两遍是有意的：
#    A 路  samtools view -c -L        走 htslib 的区间索引
#    B 路  bedtools bamtobed|intersect 走完全不同的区间求交实现
#  两个数一致，说明 BED 与 BAM 的染色体命名、坐标体系、排序状态都对得上。
#
#  plotFingerprint 把**所有样本画在同一张图**上：多样本场景下，曲线之间的
#  相对位置比单条曲线的绝对形状更有用 —— 某个样本明显贴对角线，它的 peak
#  可信度就要打问号，后面 DiffBind 里它贡献的差异也要打折看。
# =============================================================================

stage_frip() {
  section "⑩ FRiP 双算法交叉验证（${#SAMPLES[@]} 个样本）"
  need samtools
  need bedtools
  need python3

  local i s frac bam peaks
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for frac in $FRACS; do
      bam=$(frac_bam "$s" "$frac")
      peaks=$(peaks_of "$s" "$frac")
      need_file "$peaks" "[$s] ⑨ 的 ${frac} peak（先跑 --stages peaks）"
      log "[$s] FRiP 路线 $frac"
      run "$PYTHON" "$PROJECT_ROOT/src/py/frip.py" \
          --bam "$bam" --peaks "$peaks" --label "$frac" \
          --outdir "$FRIP/$s" --bedtools --threads "$THREADS"
    done
  done

  # 注意：这里**不能**提前 return。下面还有 signal-to-noise 的 plotFingerprint，
  # 它在 dry-run 下也要打印出来 —— 否则 --dry-run 少一条命令，
  # 看的人会以为这一步不存在。指标汇总靠 [[ -s "$f" ]] 自己跳过空文件。
  local label key val unit bench
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for frac in $FRACS; do
      local f="$FRIP/$s/${frac}.frip.tsv"
      [[ -s "$f" ]] || continue
      while IFS=$'\t' read -r label key val unit bench; do
        [[ -z "$key" ]] && continue
        case "$key" in
          frip_samtools) metric "10_frip" "frip_${frac}" "$val" "$unit" "$bench" "$s" ;;
          frip_delta)    metric "10_frip" "frip_delta_${frac}" "$val" "$unit" "$bench" "$s" ;;
          *)             metric "10_frip" "${frac}_${key}" "$val" "$unit" "$bench" "$s" ;;
        esac
      done < "$f"
    done
  done

  # ---- signal-to-noise：所有样本一张图 ----
  if find_tool plotFingerprint >/dev/null 2>&1 || (( DRY_RUN )); then
    need plotFingerprint
    local -a bams=() labels=()
    for i in "${!SAMPLES[@]}"; do
      bams+=("$(bam_srt2 "${SAMPLES[$i]}")")
      labels+=("${SAMPLES[$i]}")
    done
    run plotFingerprint -b "${bams[@]}" --labels "${labels[@]}" \
        --plotFile "$FRIP/all_samples.plotFingerprint.png" \
        --outQualityMetrics "$FRIP/all_samples.plotFingerprint.qc.tsv" \
        --numberOfSamples 100000 -p "$THREADS"
  else
    warn "没有 plotFingerprint（deeptools），跳过 signal-to-noise 曲线"
  fi

  (( DRY_RUN )) && { mark_done frip; return 0; }

  local f
  for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    f=$(awk -F'\t' '$2=="frip_all"{print $3}' "$METRIC/10_frip.${s}.tsv" 2>/dev/null | head -1)
    log "[$s] FRiP = ${f:-?}"
  done
  ok "FRiP 完成：$FRIP/<sample>/"
  mark_done frip
}
