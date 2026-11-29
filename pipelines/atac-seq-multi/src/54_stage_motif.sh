#!/usr/bin/env bash
# =============================================================================
#  src/54_stage_motif.sh —— ⑬ consensus peak 的 motif 富集
#
#  为什么要按"被多少样本覆盖"排序取 top：
#    consensus.bed 只有 3 列，没有信号强度（fold enrichment）可用。
#    但 membership.tsv 里有"这个区域在几个样本里被 call 到" ——
#    被 4 个样本都 call 到的 peak 比只被 1 个样本 call 到的更可信，
#    用它来排序比随机取更合理，也比按宽度排序有意义。
#
#  只跑 all 路线：consensus 本身就是基于 all 路线的 peak 合并的。
# =============================================================================

stage_motif() {
  section "⑬ consensus peak 的 motif 富集"
  need findMotifsGenome.pl
  need python3
  need_var "$HOMER_MOTIFS" "没找到 HOMER 的 known.motifs —— 跑 deploy/deploy.sh homer"
  need_file "$CONSENSUS_BED" "★ consensus peak（先跑 --stages consensus）"
  need_file "$CONS/membership.tsv" "★ membership 矩阵（先跑 --stages consensus）"

  local denovo_opt="-nomotif"
  (( ${MOTIF_DENOVO:-0} )) && denovo_opt=""
  (( ${MOTIF_DENOVO:-0} )) || log "只比对已知库（-nomotif）；要 de novo 设 MOTIF_DENOVO=1"

  local mt="${MOTIF_THREADS:-8}"
  (( mt > THREADS )) && mt="$THREADS"
  (( mt < 1 )) && mt=1

  local top="$CONS/consensus.top.narrowPeak"
  local outdir="$MOTIF/consensus"

  # 取前 MOTIF_TOPN 个用 awk NR<=n，不用 head：head 读够就关管道，
  # 上游 sort 收到 SIGPIPE 退出 141，在 pipefail 下整条命令被判失败
  # （实测报 [FAIL] 命令退出码 141，motif 阶段直接挂掉）。
  runpipe "awk -F'\t' 'NR>1 {print \$4\"\t\"\$1\"\t\"\$2\"\t\"\$3}' '$CONS/membership.tsv' \
           | sort -k1,1nr -k2,2 -k3,3n \
           | awk -v n=$MOTIF_TOPN -F'\t' 'BEGIN{OFS=\"\t\"} NR<=n {print \$2, \$3, \$4, \"consensus_\"NR, \$1, \".\"}' \
           > '$top'"

  runpipe "findMotifsGenome.pl '$top' '$HOMER_GENOME' '$outdir' \
           -size $MOTIF_SIZE -mask -mknown '$HOMER_MOTIFS' $denovo_opt -p $mt \
           > '$LOGS/consensus.motif.log' 2>&1"

  (( DRY_RUN )) && { mark_done motif; return 0; }

  local known="$outdir/knownResults.txt"
  local best="" nmotif=""
  if [[ -s "$known" ]]; then
    best=$(awk -F'\t' 'NR==2{print $1}' "$known")
    nmotif=$(awk 'END{print NR-1}' "$known")
    run "$PYTHON" "$PROJECT_ROOT/src/py/motif_top.py" \
        --known "$known" --out "$outdir/top_motifs.tsv" --top 15
  fi

  metric "24_motif" "top_motif_consensus"    "$best"   ""        ""
  metric "24_motif" "motifs_tested_consensus" "$nmotif" "motifs" ""

  ok "最强 motif（consensus）: ${best:-无}"
  mark_done motif
}
