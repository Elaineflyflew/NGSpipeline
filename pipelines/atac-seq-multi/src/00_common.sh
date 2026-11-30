#!/usr/bin/env bash
# =============================================================================
#  src/00_common.sh —— 本流程特有的公共部分
#
#  通用基础设施（日志 / 命令执行 / 工具定位 / 断点状态 / 解释器选择）在
#  pipelines/_shared/common.sh，所有流程共用一份。
#
#  这里只留"换到别的流程就不成立"的东西：
#    参考基因组和 bowtie2 索引怎么探测（ATAC 用 bowtie2，WES 用 bwa）
#    bowtie2 索引完整性检查（缺 rev 文件时 bowtie2 是 segfault，不是报错）
#    指标六列格式（metric，多一列样本名，因为多样本共用 metrics/ 目录）
#    contig 过滤表达式（依赖 DROP_CONTIGS）
#    sample sheet 的查询辅助（样本名 → 下标 → 各列）
#
#  约定：只定义函数，source 时不产生任何副作用。
# =============================================================================

VERSION="1.0.0"
PROG="atac-multi"

_SHARED_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/../../_shared" && pwd)"
# shellcheck source=../../_shared/common.sh
source "$_SHARED_DIR/common.sh"
unset _SHARED_DIR

# ---------------------------------------------------------------- 参考数据探测
# 在 reference/genome 里找基因组 fasta。不依赖固定文件名，按索引完整度打分。
discover_genome() {
  local dir="${1:-$PROJECT_ROOT/reference/genome}"
  [[ -d "$dir" ]] || return 0

  local f score best="" best_score=-1
  for f in "$dir"/*.fa "$dir"/*.fasta "$dir"/*.fna; do
    [[ -f "$f" ]] || continue
    score=0
    if [[ -s "$f.fai" ]]; then score=$(( score + 2 )); fi
    case "$(basename "$f")" in
      *hg38*|*GRCh38*|*GRCH38*|*assembly38*) score=$(( score + 1 )) ;;
    esac
    if (( score > best_score )); then best="$f"; best_score=$score; fi
  done
  printf '%s' "$best"
}

discover_bt2() {
  local dir="${1:-$PROJECT_ROOT/reference/genome/bt2}"
  [[ -d "$dir" ]] || return 0
  local f
  for f in "$dir"/*.1.bt2 "$dir"/*.1.bt2l; do
    [[ -f "$f" ]] || continue
    f="${f%.1.bt2}"; f="${f%.1.bt2l}"
    printf '%s' "$f"
    return 0
  done
  printf ''
}

discover_one() {
  local dir="$1"; shift
  local pat f
  for pat in "$@"; do
    for f in "$dir"/$pat; do
      if [[ -f "$f" ]]; then printf '%s' "$f"; return 0; fi
    done
  done
  printf ''
}

# ---------------------------------------------------------------- 索引完整性
# bowtie2 索引是 6 个文件一组。缺 rev.1/rev.2 时 bowtie2 直接 segfault，
# 不会说"索引不全"，所以必须提前查全。
need_bt2() {
  local p="$1" ext s
  local -a miss=()
  [[ -n "$p" ]] || return 0

  if [[ -f "$p.1.bt2" ]]; then
    ext="bt2"
  elif [[ -f "$p.1.bt2l" ]]; then
    ext="bt2l"
  else
    (( ${DRY_RUN:-0} )) && { printf '[dry-run] 没有 bowtie2 索引: %s.1.bt2\n' "$p"; return 0; }
    if (( ${CHECK_ONLY:-0} )); then
      warn "没有 bowtie2 索引: $p.1.bt2"
      MISSING_TOOLS=$(( MISSING_TOOLS + 1 ))
      return 0
    fi
    die "没有 bowtie2 索引: $p.1.bt2 —— 跑 deploy/deploy.sh bt2"
  fi

  for s in 2 3 4 rev.1 rev.2; do
    [[ -f "$p.$s.$ext" ]] || miss+=("$p.$s.$ext")
  done
  (( ${#miss[@]} == 0 )) && return 0

  if (( ${DRY_RUN:-0} )); then
    printf '[dry-run] bowtie2 索引缺 %s 个: %s\n' "${#miss[@]}" "${miss[*]}"
    return 0
  fi
  if (( ${CHECK_ONLY:-0} )); then
    warn "bowtie2 索引缺 ${#miss[@]} 个: ${miss[*]}"
    MISSING_TOOLS=$(( MISSING_TOOLS + 1 ))
    return 0
  fi
  die "bowtie2 索引不完整，缺 ${#miss[@]} 个: ${miss[*]} —— bowtie2 会直接 segfault"
}

# ---------------------------------------------------------------- 指标落盘
# 五列 + 样本名：step / key / value / unit / benchmark，文件名带样本。
# 多样本共用 metrics/ 目录，所以样本必须进文件名，否则后跑的样本会覆盖前一个。
#   metric 03_bowtie2 overall_alignment_rate 95.2 % >95 HCV_rep1
#   → metrics/03_bowtie2.HCV_rep1.tsv
# 不给样本名时写 metrics/<step>.tsv（用于 consensus / diffbind 这类全局指标）。
metric() {
  local step="$1" key="$2" value="$3" unit="${4:-}" bench="${5:-}" sample="${6:-}"
  (( ${DRY_RUN:-0} )) && return 0
  mkdir -p "$METRIC"
  local f
  if [[ -n "$sample" ]]; then
    f="$METRIC/${step}.${sample}.tsv"
  else
    f="$METRIC/${step}.tsv"
  fi
  # 同一个 step+key+bench 重跑时覆盖而不是追加（否则断点续跑几次后表里出现重复行）。
  # 注意 bench 也要参与比对：diffmotif 这类步骤会对同一个 step+key 写多行
  # （每个对比/方向一行，区分信息就放在 bench 列），只按 step+key 去重会把
  # 前面几个对比全删掉，最后只剩最后一个。
  if [[ -s "$f" ]]; then
    awk -F'\t' -v s="$step" -v k="$key" -v b="$bench" \
      '!($1==s && $2==k && $5==b)' "$f" > "$f.tmp" \
      && mv "$f.tmp" "$f"
  fi
  printf '%s\t%s\t%s\t%s\t%s\n' "$step" "$key" "$value" "$unit" "$bench" >> "$f"
}

# 清掉某一步骤上次留下的指标文件。
# 指标文件名里带样本名/对比名，一旦样本表或对比命名规则变了，旧文件会以
# 另一套名字留在 metrics/ 里 —— metric() 只会在同一个文件内去重，跨文件
# 的重复它看不见，报告里同一组对比就会显示成两套结果。
# 实测：改过对比命名后残留 22_diffbind.1.tsv 与 22_diffbind.Mock_vs_HCV.tsv。
# 只在真正跑该阶段时清（mark_done 已保证非 --force 不会重跑）。
clear_metrics() {
  local step="$1"
  (( ${DRY_RUN:-0} )) && return 0
  [[ -d "$METRIC" ]] || return 0
  rm -f "$METRIC/${step}".*.tsv "$METRIC/${step}.tsv" 2>/dev/null || true
}

# ---------------------------------------------------------------- contig 过滤
# 把 DROP_CONTIGS（含 * 通配）翻成 samtools -e 表达式。
contig_expr() {
  local c parts=()
  for c in ${DROP_CONTIGS[@]+"${DROP_CONTIGS[@]}"}; do
    if [[ -z "$c" ]]; then continue; fi
    if [[ "$c" == *"*"* ]]; then
      parts+=("rname !~ \"${c//\*/.*}\"")
    else
      parts+=("rname != \"$c\"")
    fi
  done
  if (( ${#parts[@]} == 0 )); then printf 'true'; return 0; fi

  # 不能用 "${parts[*]}" 配 IFS=' && '：[*] 只认 IFS 第一个字符，分隔符会退化成空格
  local out="" p
  for p in "${parts[@]}"; do
    out="${out:+$out && }$p"
  done
  printf '%s' "$out"
}

# TSS BED 所有样本共用，做一次就够
tss_bed_ready() { [[ -s "$TSS_BED" ]]; }

# ---------------------------------------------------------------- sample sheet
# bash 3.2 没有关联数组，所以用并行数组 + 下标查找。
# SAMPLES / S_R1 / S_R2 / S_GROUP / S_REP / S_CTRL 由 20_context.sh 填充。

sample_idx() {
  local i=0 s
  for s in ${SAMPLES[@]+"${SAMPLES[@]}"}; do
    if [[ "$s" == "$1" ]]; then printf '%s' "$i"; return 0; fi
    i=$(( i + 1 ))
  done
  return 1
}

sample_field() {
  local i
  i=$(sample_idx "$1") || { warn "sample_field: 未知样本 $1"; return 1; }
  case "$2" in
    r1)    printf '%s' "${S_R1[$i]}" ;;
    r2)    printf '%s' "${S_R2[$i]}" ;;
    group) printf '%s' "${S_GROUP[$i]}" ;;
    rep)   printf '%s' "${S_REP[$i]}" ;;
    ctrl)  printf '%s' "${S_CTRL[$i]:-}" ;;
    *)     die "sample_field: 未知列 $2（可用 r1 r2 group rep ctrl）" ;;
  esac
}

# 所有分组，去重并保持 sample sheet 里的出现顺序
groups_list() {
  local i g seen=" "
  for i in "${!SAMPLES[@]}"; do
    g="${S_GROUP[$i]}"
    case "$seen" in *" $g "*) continue ;; esac
    seen="$seen$g "
    printf '%s\n' "$g"
  done
}

# 某组的成员，按 replicate 升序输出样本名（一行一个）
#
# 循环体用 if 而不是 `[[ ]] && printf`：后者在条件为假时返回 1，
# 而 pipefail 下 `for ... done | sort | cut` 的退出码会取到这个 1，
# 函数跟着返回非零，调用处 `members=($(...))` 就在 set -e 下直接退出。
group_members() {
  local g="$1" i
  for i in "${!SAMPLES[@]}"; do
    if [[ "${S_GROUP[$i]}" == "$g" ]]; then
      printf '%s\t%s\n' "${S_REP[$i]}" "${SAMPLES[$i]}"
    fi
  done | sort -k1,1n -k2,2 | cut -f2
  return 0
}

# 组内样本数
group_size() {
  local g="$1" i n=0
  for i in "${!SAMPLES[@]}"; do
    if [[ "${S_GROUP[$i]}" == "$g" ]]; then n=$(( n + 1 )); fi
  done
  printf '%s' "$n"
}

# 样本 → 该样本的产物目录（每样本一个子目录，避免文件数爆炸）
sample_dir() {
  local base="$1" s="$2"
  printf '%s/%s' "$base" "$s"
}
