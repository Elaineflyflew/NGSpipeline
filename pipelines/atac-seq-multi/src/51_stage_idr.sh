#!/usr/bin/env bash
# =============================================================================
#  src/51_stage_idr.sh —— ★ 组内重复样本的 IDR 一致性
#
#  IDR（Irreproducible Discovery Rate）回答的是"两个重复在多大程度上重复"：
#  把两个样本的 peak 按信号强度排序后合并，算每个 rank 上的可复现概率。
#  通过 IDR<0.05 的 peak 数，就是"这套重复能稳定检出的 peak 数"。
#
#  和 consensus 的区别（很容易混）：
#    consensus  是"哪些区域在所有样本里都被 call 到"—— 只看有/没有
#    IDR        是"在信号强度排序上，两个重复的一致性有多高"—— 看强弱顺序
#  所以 consensus 用并集/交集，IDR 用的是 rank 一致性，两者不能互相替代。
#
#  配对策略：组内取前 IDR_MAX_REPS 个重复做两两组合。
#    2 个重复 → 1 对；3 个 → 3 对；5 个 → 10 对（所以默认封顶 3）。
#
#  没有重复的组直接跳过：IDR 需要两个独立的重复，单样本无从谈起。
# =============================================================================

stage_idr() {
  section "★ IDR（组内重复一致性）"

  if [[ "${IDR_ENABLE:-1}" != "1" ]]; then
    log "IDR 已关闭（--no-idr），跳过"
    mark_done idr
    return 0
  fi

  # idr 是可选依赖：装不上不该拦住整条流程（DiffBind / consensus 都不依赖它）。
  # 这里不 mark_done —— 等装好 idr 再跑同一条命令就会自动补上。
  if (( ! DRY_RUN )) && ! find_tool idr >/dev/null 2>&1; then
    warn "没有 idr，IDR 阶段跳过（mamba install -c bioconda idr 后重跑即可）"
    return 0
  fi

  local g members n k a b r1 r2 pa pb outdir out log_f npair=0
  for g in $(groups_list); do
    members=($(group_members "$g"))
    n=${#members[@]}
    if (( n < 2 )); then
      warn "分组 $g 只有 ${n} 个样本，跳过 IDR（需要至少 2 个重复）"
      continue
    fi

    k=$n
    (( k > IDR_MAX_REPS )) && k=$IDR_MAX_REPS
    (( k < n )) && log "分组 $g 有 ${n} 个重复，只用前 ${k} 个做 IDR"

    outdir="$IDR/$g"
    mkdir -p "$outdir"

    for (( a = 0; a < k; a++ )); do
      for (( b = a + 1; b < k; b++ )); do
        r1="${members[$a]}"; r2="${members[$b]}"
        pa=$(peaks_of "$r1" "all"); pb=$(peaks_of "$r2" "all")
        need_file "$pa" "[$r1] ⑨ 的 all peak（先跑 --stages peaks）"
        need_file "$pb" "[$r2] ⑨ 的 all peak（先跑 --stages peaks）"

        out="$outdir/${r1}_vs_${r2}.idr.txt"
        log_f="$outdir/${r1}_vs_${r2}.idr.log"
        log "IDR: $r1 vs $r2"

        # IDR 在 peak 数很少或两者差异悬殊时会返回非零但仍有输出，
        # 所以用 try_run：这一步失败不该让已经跑完的上游作废。
        try_run idr --samples "$pa" "$pb" \
            --input-file-type narrowPeak \
            --rank "$IDR_RANK" \
            --soft-idr-threshold "$IDR_THRESHOLD" \
            --output-file "$out" \
            --plot \
            --log-output-file "$log_f"

        run "$PYTHON" "$PROJECT_ROOT/src/py/idr_summary.py" \
            --idr "$out" --peaks-a "$pa" --peaks-b "$pb" \
            --threshold "$IDR_THRESHOLD" \
            --sample-a "$r1" --sample-b "$r2" --group "$g" \
            --out "$outdir/${r1}_vs_${r2}.idr_summary.tsv"

        npair=$(( npair + 1 ))
      done
    done
  done

  (( DRY_RUN )) && { mark_done idr; return 0; }

  if (( npair == 0 )); then
    warn "没有任何分组有 >=2 个重复，IDR 全部跳过（DiffBind 仍然可以做）"
    mark_done idr
    return 0
  fi

  # ---- 汇总所有配对，并写进指标 ----
  local summ="$IDR/idr_summary.tsv"
  printf 'group\tsample_a\tsample_b\tpeaks_a\tpeaks_b\tidr_pass\tidr_total\treproducible_fraction\n' > "$summ"
  local f label val
  for f in "$IDR"/*/*.idr_summary.tsv; do
    [[ -s "$f" ]] || continue
    awk -F'\t' '
      { v[$1] = $2 }
      END {
        printf "%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n",
          v["group"], v["sample_a"], v["sample_b"],
          v["peaks_a"], v["peaks_b"],
          v["idr_pass_global"], v["idr_total"], v["reproducible_fraction"]
      }' "$f" >> "$summ"

    label=$(awk -F'\t' '$1=="sample_a"{a=$2} $1=="sample_b"{b=$2} END{print a"_vs_"b}' "$f")
    val=$(awk -F'\t' '$1=="reproducible_fraction"{print $2}' "$f")
    metric "21_idr" "reproducible_fraction" "${val:-NA}" "ratio" ">0.5" "$label"
  done

  # 每个分组的平均值：报告里按组给一行更直观
  local g2 v2
  for g2 in $(groups_list); do
    v2=$(awk -F'\t' -v g="$g2" 'NR>1 && $1==g {s+=$8; n++} END{if(n>0) printf "%.4f", s/n; else printf "NA"}' "$summ")
    if [[ "$v2" != "NA" ]]; then metric "21_idr" "group_mean_reproducible_fraction" "$v2" "ratio" ">0.5" "$g2"; fi
  done

  ok "IDR 完成：${npair} 对 → $summ"
  mark_done idr
}
