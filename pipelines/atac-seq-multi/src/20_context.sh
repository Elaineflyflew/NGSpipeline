#!/usr/bin/env bash
# =============================================================================
#  src/20_context.sh —— 上下文初始化
#
#  职责：加载额外配置 → 解析并校验 sample sheet → 探测参考 → 建目录 →
#        改 PATH → 落日志。这是唯一会"改全局状态"的模块，阶段只读不写。
#
#  与单样本流程的关键差别：所有产物路径都带 <sample> 子目录，
#  因此路径一律通过函数派生（bam_srt2 / peaks_of / frac_bam），不在全局变量里写死。
# =============================================================================

ALL_STAGES="qc,trim,align,bam,frag,peaks,frip,coverage,consensus,idr,diffbind,annot,motif,diffmotif,pca,report"

init_context() {
  # ---- 0. 额外配置文件（命令行最后说了算，所以这里只补空缺）----
  if [[ -n "$CONFIG_FILE" ]]; then
    [[ -s "$CONFIG_FILE" ]] || die "配置文件不存在: $CONFIG_FILE"
    # shellcheck source=/dev/null
    source "$CONFIG_FILE"
    log "已加载配置文件: $CONFIG_FILE"
  fi

  # ---- 1. 阶段列表校验（写错一个字母不该静默跳过整段流程）----
  STAGES="${STAGES:-$ALL_STAGES}"
  local s
  for s in ${STAGES//,/ }; do
    case ",$ALL_STAGES," in
      *",$s,"*) ;;
      *) die "未知阶段: ${s}（可用: ${ALL_STAGES}）" ;;
    esac
  done

  # ---- 2. 阶段开关：--no-idr / --no-diffbind 从 STAGES 里摘掉对应阶段 ----
  if [[ "${IDR_ENABLE_FLAG:-}" == "0" ]]; then
    IDR_ENABLE=0
    STAGES=$(printf '%s' "$STAGES" | tr ',' '\n' | grep -v '^idr$' | paste -sd, -)
    log "--no-idr：IDR 阶段已移除"
  fi
  if [[ "${DIFF_ENABLE_FLAG:-}" == "0" ]]; then
    STAGES=$(printf '%s' "$STAGES" | tr ',' '\n' \
             | grep -vE '^(diffbind|diffmotif)$' | paste -sd, -)
    log "--no-diffbind：diffbind / diffmotif 阶段已移除"
  fi

  # ---- 3. 解释器（sample sheet 解析要用；后面 ⑦⑫ 画图也要用）----
  PYTHON=$(pick_python)

  # 日志/状态/临时目录必须在 load_sample_sheet 之前就定好 ——
  # 它会把规范化后的样本表落到 $LOGS/samples.used.tsv（复现"当时用的哪张表"）。
  # 放在后面的话，真跑时这里就是 set -u 下的 unbound variable，
  # 而 --dry-run 因为跳过这段完全看不出来。
  LOGS="$OUTDIR/00_logs"; STATUS="$OUTDIR/.status"; TMPD="$OUTDIR/.tmp"
  mkdir -p "$LOGS" "$STATUS" "$TMPD"

  # ---- 4. sample sheet ----
  SAMPLES=(); S_R1=(); S_R2=(); S_GROUP=(); S_REP=(); S_CTRL=()
  load_sample_sheet

  # ---- 5. 参考数据：空则自动探测 ----
  [[ -n "$GENOME" ]] || GENOME=$(discover_genome)
  [[ -n "$BT2" ]]    || BT2=$(discover_bt2)
  [[ -n "$GTF" ]]    || GTF=$(discover_one "$PROJECT_ROOT/reference/annotation" '*.gtf' '*.gtf.gz')
  [[ -n "$BLACKLIST" ]] || BLACKLIST=$(discover_one "$PROJECT_ROOT/reference/blacklist" '*.bed' '*.bed.gz')

  # ---- 6. peak 路线校验 ----
  local frac
  for frac in $FRACS; do
    case " all nfr mono " in
      *" $frac "*) ;;
      *) die "未知 peak 路线: ${frac}（可用: all nfr mono）" ;;
    esac
  done

  # ---- 7. 目录骨架 ----
  QC="$OUTDIR/01_fastqc";  QCC="$QC/clean"
  TRIM="$OUTDIR/02_fastp"; MAP="$OUTDIR/03_map"; BAM="$OUTDIR/04_bam"
  FRAG="$OUTDIR/05_fragbin"; PEAK="$OUTDIR/06_peaks"; FRIP="$OUTDIR/07_frip"
  COV="$OUTDIR/08_bigwig"; TSS="$OUTDIR/09_tss"
  CONS="$OUTDIR/10_consensus"; IDR="$OUTDIR/11_idr"; DB="$OUTDIR/12_diffbind"
  ANN="$OUTDIR/13_annot"; MOTIF="$OUTDIR/14_motif"; DIFFMOTIF="$OUTDIR/15_diffmotif"
  PCA="$OUTDIR/16_pca"
  METRIC="$OUTDIR/metrics"; REP="$OUTDIR/99_report"
  # LOGS / STATUS / TMPD 已在第 3 步之前定义（load_sample_sheet 要用）

  mkdir -p "$QCC" "$TRIM" "$MAP" "$BAM" "$FRAG" "$PEAK" "$FRIP" \
           "$COV" "$TSS" "$CONS" "$IDR" "$DB" "$ANN" "$MOTIF" "$DIFFMOTIF" \
           "$PCA" "$METRIC" "$REP" "$LOGS" "$STATUS" "$TMPD"

  # 每样本一个子目录：N 个样本 × 十几个文件挤在同一层，ls 都看不清
  local i
  for i in "${!SAMPLES[@]}"; do
    local sm="${SAMPLES[$i]}"
    mkdir -p "$QC/$sm" "$QCC/$sm" "$TRIM/$sm" "$MAP/$sm" "$BAM/$sm" \
             "$FRAG/$sm" "$PEAK/$sm" "$FRIP/$sm" "$COV/$sm" "$TSS/$sm"
  done

  # ---- 8. 共用路径 ----
  TSS_BED="$TSS/genes.tss.bed"
  CONSENSUS_BED="$CONS/consensus.bed"

  # ---- 9. 文件句柄上限 ----
  local _cur _hard
  _cur=$(ulimit -n 2>/dev/null || echo 1024)
  if [[ "$_cur" != "unlimited" ]]; then
    _hard=$(ulimit -Hn 2>/dev/null || echo "$_cur")
    if [[ "$_hard" == "unlimited" ]] || { [[ "$_hard" =~ ^[0-9]+$ ]] && (( _hard > _cur )); }; then
      ulimit -n "$_hard" 2>/dev/null || true
      _cur=$(ulimit -n 2>/dev/null || echo "$_cur")
    fi
    if [[ "$_cur" != "unlimited" ]] && (( _cur < 4096 )); then
      warn "文件句柄上限只有 ${_cur}，alignmentSieve 可能报 Too many open files（跑前先 ulimit -n 8192）"
    fi
  fi

  # ---- 10. PATH：项目自带工具优先，其次配置里的外部目录 ----
  local p
  for p in "$PROJECT_ROOT/extratools/bin" ${EXTRA_PATH//:/ }; do
    if [[ -d "$p" ]] && [[ ":$PATH:" != *":$p:"* ]]; then export PATH="$p:$PATH"; fi
  done

  # ---- 11. 日志：dry-run / --check 留在屏幕，否则落文件 ----
  LOG="$LOGS/multi.$(date +%Y%m%d_%H%M%S).log"
  if (( DRY_RUN || CHECK_ONLY )); then
    :
  elif [[ -t 1 ]]; then
    exec > >(tee -a "$LOG") 2>&1
  else
    exec >> "$LOG" 2>&1
  fi
}

# ---------------------------------------------------------------- sample sheet
# 用 python 解析成并行数组。为什么不在 shell 里自己 split：
#   · 表里可能有引号、空字段、CRLF
#   · 需要校验重名、非法字符、文件存在
#   · bash 3.2 没有关联数组，按样本名查 group 得靠线性扫
# python 那边一次性做完，这里只负责 eval 数组赋值。
load_sample_sheet() {
  if [[ -z "$SAMPLE_SHEET" ]]; then
    if (( CHECK_ONLY || DRY_RUN )); then
      warn "没有 -i/--sheet，只做工具体检（不解析样本表）"
      return 0
    fi
    die "必须提供 -i/--sheet 样本表（格式见 config/samples.example.tsv）"
  fi

  if [[ ! -s "$SAMPLE_SHEET" ]]; then
    if (( CHECK_ONLY || DRY_RUN )); then
      warn "样本表不存在: ${SAMPLE_SHEET}（--check/--dry-run 下跳过解析）"
      return 0
    fi
    die "样本表不存在: $SAMPLE_SHEET"
  fi

  # python3 都没有的话，preflight 会报；这里先跳过，避免刷两条同样的错
  if ! command -v "$PYTHON" >/dev/null 2>&1; then
    warn "没有可用的 python3，跳过 sample sheet 解析（体检会报告这一项）"
    return 0
  fi

  local -a args=("$PROJECT_ROOT/src/py/sample_sheet.py" "$SAMPLE_SHEET" --emit bash --quiet)
  (( CHECK_ONLY || DRY_RUN )) && args+=(--no-file-check)

  local out rc=0
  out=$("$PYTHON" "${args[@]}" 2>&1) || rc=$?
  if (( rc != 0 )); then
    printf '%s\n' "$out" >&2
    if (( CHECK_ONLY )); then
      warn "sample sheet 校验未通过（见上）"
      MISSING_TOOLS=$(( MISSING_TOOLS + 1 ))
      return 0
    fi
    die "sample sheet 校验未通过（见上）"
  fi
  # python 把摘要打在 stderr，已随 2>&1 进 $out；这里只 eval 数组部分
  local arrays
  # 只取数组赋值行（python 可能还会往 stdout 混别的）
  # 注意 S_R1 / S_R2 里的数字：字符类必须带 0-9，只写 [A-Z] 会把这两个漏掉，
  # 后面 ${S_R1[$i]} 就在 set -u 下报 unbound variable。
  arrays=$(printf '%s\n' "$out" | grep -E '^(SAMPLES|S_[A-Z0-9]+)=\(' || true)
  [[ -n "$arrays" ]] || die "sample sheet 解析结果为空"
  eval "$arrays"

  local n=${#SAMPLES[@]}
  if (( n == 0 )); then
    (( CHECK_ONLY || DRY_RUN )) && { warn "样本表里没有样本"; return 0; }
    die "样本表里没有样本: $SAMPLE_SHEET"
  fi

  # 校验通过后，把规范化表格落到 00_logs，方便复现"当时用的是哪张表"
  if (( ! DRY_RUN && ! CHECK_ONLY )); then
    "$PYTHON" "$PROJECT_ROOT/src/py/sample_sheet.py" "$SAMPLE_SHEET" \
        --emit tsv --quiet --out "$LOGS/samples.used.tsv" 2>/dev/null || true
  fi

  log "样本表: ${SAMPLE_SHEET}（${n} 个样本，$(groups_list | wc -l | tr -d ' ') 个分组）"
}

# 启动横幅
header() {
  printf '\n=== %s %s | %s 个样本 ===\n' "$PROG" "$VERSION" "${#SAMPLES[@]}"
  printf '样本表: %s\n' "$SAMPLE_SHEET"
  local i g
  for i in "${!SAMPLES[@]}"; do
    printf '  %-20s group=%-10s rep=%s\n' "${SAMPLES[$i]}" "${S_GROUP[$i]}" "${S_REP[$i]}"
  done
  printf '参考: %s\n' "${GENOME:-（未找到）}"
  printf '输出: %s\n日志: %s\n\n' "$OUTDIR" "$LOG"
}

# ---------------------------------------------------------------- 路径派生
# 全项目只在这里出现一次，阶段函数不自己拼路径。
# 换目录结构时只改这几个函数。

bam_srt()    { printf '%s/%s/%s.srt.bam'        "$BAM" "$1" "$1"; }
bam_shift()  { printf '%s/%s/%s.shift.bam'      "$BAM" "$1" "$1"; }
bam_srt2()   { printf '%s/%s/%s.srt2.bam'       "$BAM" "$1" "$1"; }
bam_nfr()    { printf '%s/%s/%s_nucleosome_free.bam' "$BAM" "$1" "$1"; }
bam_mono()   { printf '%s/%s/%s_mono_nucleosome.bam' "$BAM" "$1" "$1"; }
bam_poly()   { printf '%s/%s/%s_multi_nucleosome.bam' "$BAM" "$1" "$1"; }

# 某样本某路线的 BAM（⑧ 和 ⑩ 共用，避免两处各写一遍 case）
frac_bam() {
  case "$2" in
    all)  bam_srt2 "$1" ;;
    nfr)  bam_nfr  "$1" ;;
    mono) bam_mono "$1" ;;
    *)    die "未知路线: $2（可用: all nfr mono）" ;;
  esac
}

# 某样本某路线的 peak（去黑名单后）
peaks_of() { printf '%s/%s/%s.%s.filtered.narrowPeak' "$PEAK" "$1" "$1" "$2"; }
# 某样本某路线的原始 peak（去黑名单前）
peaks_raw() { printf '%s/%s/%s.%s_peaks.narrowPeak' "$PEAK" "$1" "$1" "$2"; }

# 某样本的 bigWig
bw_of() { printf '%s/%s/%s.bamCoverage.bw' "$COV" "$1" "$1"; }
