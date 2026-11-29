#!/usr/bin/env bash
# =============================================================================
#  src/70_preflight.sh —— 跑数据前的体检
#
#  工具部分只检查"当前 STAGES 里真正会用到的"：
#  跑 --stages peaks 时不该因为没装 DiffBind 就拦下来。
#
#  参考数据部分同理：只跑 qc,trim 时不读基因组，不该被"没有参考"拦住。
# =============================================================================

stage_tools() {
  case "$1" in
    qc)        printf 'fastqc' ;;
    trim)      printf 'fastp fastqc python3' ;;
    align)     printf 'bowtie2 samtools' ;;
    bam)       printf 'samtools alignmentSieve' ;;
    frag)      printf 'samtools python3' ;;
    peaks)     printf 'macs2 samtools bedtools' ;;
    frip)      printf 'samtools bedtools python3' ;;
    coverage)  printf 'bamCoverage computeMatrix plotProfile python3' ;;
    consensus) printf 'bedtools python3' ;;
    idr)       printf 'idr python3' ;;
    diffbind)  printf 'Rscript python3' ;;
    annot)     printf 'annotatePeaks.pl python3' ;;
    motif)     printf 'findMotifsGenome.pl python3' ;;
    diffmotif) printf 'findMotifsGenome.pl python3' ;;
    pca)       printf 'multiBamSummary plotPCA plotCorrelation python3' ;;
    report)    printf 'python3 multiqc' ;;
    *)         printf '' ;;
  esac
}

# 参考数据缺失的三种处理：dry-run 只提示 / --check 记账 / 正常运行退出
ref_missing() {
  local what="$1" hint="$2"
  if (( DRY_RUN )); then
    printf '[dry-run] 缺 %s（实际运行会报错）\n' "$what"
    SOFT_MISSING=$(( SOFT_MISSING + 1 ))
    return 0
  fi
  if (( CHECK_ONLY )); then
    warn "缺 $what"
    MISSING_TOOLS=$(( MISSING_TOOLS + 1 ))
    return 0
  fi
  die "缺 $what —— $hint"
}

preflight() {
  section "体检：工具与参考数据"

  local t s seen=" "
  for s in ${STAGES//,/ }; do
    for t in $(stage_tools "$s"); do
      case "$seen" in *" $t "*) continue ;; esac
      seen="$seen$t "

      # 这几个是"锦上添花"的：缺了只降级，不拦流程
      case "$t" in
        multiqc)
          if ! find_tool multiqc >/dev/null 2>&1; then
            warn "没有 multiqc，报告里的聚合页会跳过（不影响 report.html）"
            continue
          fi ;;
        plotFingerprint)
          if ! find_tool plotFingerprint >/dev/null 2>&1; then
            warn "没有 plotFingerprint，跳过 signal-to-noise 曲线"
            continue
          fi ;;
        idr)
          if ! find_tool idr >/dev/null 2>&1; then
            warn "没有 idr，IDR 阶段会被跳过（DiffBind / consensus 不受影响）"
            continue
          fi ;;
      esac
      need "$t"
    done
  done

  # ---- 可选依赖：有就提示，没有就说明会降级 ----
  # （idr 已经在上面的 case 里处理了，这里只剩 DiffBind）
  if stage_enabled diffbind; then
    if ! pick_rscript DiffBind >/dev/null 2>&1 && (( ! DRY_RUN )); then
      warn "没有装了 DiffBind 的 R —— ⑰ 会被跳过（mamba install -c bioconda r-diffbind）"
    fi
  fi

  # ---- 参考数据 ----
  local needs_genome=0 needs_bt2=0
  for s in ${STAGES//,/ }; do
    case "$s" in
      align) needs_genome=1; needs_bt2=1 ;;
      bam|frag|peaks|frip|coverage|consensus|annot|motif|diffmotif|pca) needs_genome=1 ;;
    esac
  done

  if (( ! needs_genome )); then
    log "本次只跑 ${STAGES}，不读基因组"
  elif [[ -z "$GENOME" || ! -s "$GENOME" ]]; then
    ref_missing "基因组 fasta（reference/genome/）" "跑 deploy/deploy.sh genome，或用 -g 指定"
  else
    log "基因组:   $GENOME"
  fi

  if (( needs_bt2 )); then
    if [[ -z "$BT2" ]]; then
      ref_missing "bowtie2 索引（reference/genome/bt2/）" "跑 deploy/deploy.sh bt2"
    else
      need_bt2 "$BT2"
      log "bt2 索引: $BT2"
    fi
  fi

  if stage_enabled coverage; then
    if [[ -z "$GTF" ]]; then
      warn "没找到 GTF，⑪ 的 TSS 富集会被跳过（deploy/deploy.sh annotation）"
    else
      log "GTF:      $GTF"
    fi
  fi

  if stage_enabled peaks || stage_enabled coverage; then
    if [[ -z "$BLACKLIST" ]]; then
      warn "没找到黑名单 BED，⑨ 会退化成「原样拷贝」（deploy/deploy.sh blacklist）"
    else
      log "黑名单:   $BLACKLIST"
    fi
  fi

  if stage_enabled motif || stage_enabled diffmotif; then
    if [[ -z "$HOMER_MOTIFS" ]]; then
      warn "没找到 HOMER known.motifs，⑬/⑮ 会被跳过（deploy/deploy.sh homer）"
    else
      log "motif 库: $HOMER_MOTIFS"
    fi
  fi

  if (( MISSING_TOOLS > 0 )); then
    warn "共缺 ${MISSING_TOOLS} 项（见上）"
  elif (( SOFT_MISSING > 0 )); then
    warn "dry-run：另有 ${SOFT_MISSING} 项参考数据缺失，实际运行会在这里停下（见上）"
  else
    ok "工具与参考数据齐全"
  fi
}
