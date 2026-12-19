#!/usr/bin/env bash
# 流程入口：只做参数拼装，不做任何分析逻辑
#
#   bash run.sh            # 先看 DAG（dry-run），确认要跑多少 job
#   bash run.sh run        # 实跑
#   bash run.sh dag        # 导出 DAG 图到 docs/dag.png
#   bash run.sh unlock     # 上次被 Ctrl-C 打断后解锁
#   bash run.sh report     # 只重跑报告与 metrics
#
# 环境变量（都在服务器上按机器改，不用改文件）：
#   THREADS=32        总并发核数（默认 32）
#   USE_CONDA=1       让 Snakemake 按 envs/atac.yaml 自己建环境（默认 0 = 用已激活环境）
#   RSCRIPT_BIN=...   显式指定 Rscript（缺 DiffBind 时强烈建议指定，见下）
#   QUIET_ENV=1       不打印版本清单
#
# 其余参数原样透传给 snakemake：
#   bash run.sh run --forcerun macs3_narrow
#   THREADS=64 bash run.sh run --until bindetect
set -euo pipefail
cd "$(dirname "$0")"

# logs/ 必须存在：外层常见写法 `... | tee logs/run_xxx.log` 由 shell 先打开文件，
# 目录不存在时 tee 会立刻报 "No such file or directory" 退出。
mkdir -p logs

SMK=${SMK:-snakemake}
THREADS=${THREADS:-32}
USE_CONDA=${USE_CONDA:-0}
OUTDIR=$(python3 -c "import yaml;print(yaml.safe_load(open('config/config.yaml'))['outdir'])" 2>/dev/null || echo results)

# ---------------------------------------------------------------------------
# R 解释器：显式优先，兜底次之，但**一定留痕**
#
# 之前是"默认 Rscript 缺 DiffBind 就静默换一个，只打一行提示"。问题不是换，
# 而是不可追溯：同一份代码在不同机器、不同时间可能用了不同的 R 和不同的
# DiffBind 版本，结果差异无从解释，methods 里也写不清楚。
# 现在：RSCRIPT_BIN 优先 → 否则探测 → 无论哪条路都写进 $OUTDIR/env_versions.txt。
# ---------------------------------------------------------------------------
R_BIN="${RSCRIPT_BIN:-}"
R_WHY="RSCRIPT_BIN 显式指定"
if [ -z "$R_BIN" ]; then
  _cands=()
  command -v Rscript >/dev/null 2>&1 && _cands+=("$(command -v Rscript)")
  _cands+=(/usr/bin/Rscript /usr/local/bin/Rscript)
  R_BIN=""
  for cand in "${_cands[@]}"; do
    [ -x "$cand" ] || continue
    if "$cand" -e 'suppressMessages(library(DiffBind))' >/dev/null 2>&1; then
      R_BIN="$cand"
      R_WHY="自动探测（该解释器能加载 DiffBind）"
      break
    fi
  done
  if [ -z "$R_BIN" ]; then
    R_BIN=$(command -v Rscript 2>/dev/null || echo "")
    R_WHY="警告：没有任何 Rscript 能加载 DiffBind，diffbind 规则会失败"
  fi
fi
if [ -n "$R_BIN" ]; then
  _shim=$(mktemp -d "${TMPDIR:-/tmp}/atac_rshim.XXXXXX")
  ln -sf "$R_BIN" "$_shim/Rscript"
  export PATH="$_shim:$PATH"
  echo "[run.sh] Rscript = $R_BIN（$R_WHY）" >&2
fi

# ---------------------------------------------------------------------------
# pyBigWig 预检
# 只有 tss_enrichment.py 和 bedgraph_to_bw.py 需要它。Snakemake 解析时会在
# 00_common.smk 里自动探测有 pyBigWig 的解释器，这里只是提前把结论告诉你。
# ---------------------------------------------------------------------------
PYBW=$(python3 - <<'PY' 2>/dev/null || true
import glob, os, shutil, subprocess, sys
cands = [sys.executable, "python3"]
cands += ["/home/biotools/miniforge3/envs/deeptools/bin/python3",
          "/home/biotools/miniforge3/envs/tobias/bin/python3"]
cands += sorted(glob.glob("/home/biotools/miniforge3/envs/*/bin/python3"))[:6]
seen = set()
for p in cands:
    if not p: continue
    exe = p if os.path.isfile(p) else shutil.which(p)
    if not exe or exe in seen: continue
    seen.add(exe)
    try:
        if subprocess.run([exe, "-c", "import pyBigWig"],
                          stdout=subprocess.DEVNULL,
                          stderr=subprocess.DEVNULL, timeout=20).returncode == 0:
            print(exe); break
    except Exception:
        pass
PY
)
if [ -n "$PYBW" ]; then
  echo "[run.sh] pyBigWig 解释器 = $PYBW" >&2
else
  echo "[run.sh] 警告：找不到能 import pyBigWig 的 python3；tss_enrichment / bw_cutsite 会失败。" >&2
  echo "[run.sh]       解决：pip install pyBigWig，或在 config.yaml 里设 pybigwig_python" >&2
fi

# ---------------------------------------------------------------------------
# 版本清单：随结果留档，methods 可以直接引用
# ---------------------------------------------------------------------------
# =-= 版本探测必须区分"没装"和"装了但报版本失败" =-=
# 原来的写法 `v=$("$tool" --version 2>&1 | head -1 || echo 'NA')` 有两个毛病：
#   1) 管道的退出码是 `head` 的（恒为 0），`|| echo NA` 永远不会触发；
#   2) `2>&1` 会把 shell 的报错当成版本号捕获下来。
# 实测后果：env_versions.txt 里出现
#       bowtie2	run.sh: line 119: bowtie2: command not found
# 然后下一行又是一个 NA —— 一份要写进 methods 的表里出现这种值，比留空更糟：
# 读者会以为"装了但版本不明"，实际是这个 shell 的 PATH 里根本没有工具。
# 现在先 `command -v` 判定存在性，再取版本；缺工具单独汇总告警。
probe_version() {
  local t="$1" out
  if ! command -v "$t" >/dev/null 2>&1; then
    printf 'NOT_INSTALLED'
    return
  fi
  out=$("$t" --version 2>&1 | head -1)
  if [ -n "$out" ]; then printf '%s' "$out"; else printf 'VERSION_UNAVAILABLE'; fi
}

MISSING_TOOLS=""
if [ "${QUIET_ENV:-0}" != "1" ]; then
  mkdir -p "$OUTDIR"
  # 工具版本单独先探，**不能写在上面的 { } > file 块里**：
  # 那个块是子 shell，块内对 MISSING_TOOLS 的赋值出了块就丢了，
  # 告警永远不会触发。
  TOOL_TSV=$(mktemp)
  for tool in bowtie2 samtools bedtools macs3 deeptools TOBIAS fastp multiqc; do
    v=$(probe_version "$tool")
    printf '%s\t%s\n' "$tool" "$v" >> "$TOOL_TSV"
    if [ "$v" = "NOT_INSTALLED" ]; then
      MISSING_TOOLS="$MISSING_TOOLS $tool"
    fi
  done

  {
    printf 'key\tvalue\n'
    printf 'date\t%s\n' "$(date '+%F %T')"
    printf 'host\t%s\n' "$(hostname 2>/dev/null || echo '?')"
    printf 'cwd\t%s\n' "$(pwd)"
    printf 'PATH\t%s\n' "$PATH"
    printf 'snakemake\t%s\n' "$(probe_version "$SMK")"
    printf 'python3_path\t%s\n' "$(command -v python3 || echo '?')"
    printf 'python3_version\t%s\n' "$(python3 -V 2>&1 | head -1)"
    printf 'pybigwig_python\t%s\n' "${PYBW:-NOT_FOUND}"
    printf 'Rscript\t%s\n' "${R_BIN:-NOT_FOUND}"
    printf 'R_version\t%s\n' "$([ -n "$R_BIN" ] && "$R_BIN" --version 2>/dev/null | head -1 || echo '?')"
    for pkg in DiffBind DESeq2 edgeR; do
      v=$([ -n "$R_BIN" ] && "$R_BIN" -e "cat(as.character(packageVersion('$pkg')))" 2>/dev/null || echo 'NA')
      printf 'R_pkg_%s\t%s\n' "$pkg" "${v:-NA}"
    done
    cat "$TOOL_TSV"
  } > "$OUTDIR/env_versions.txt" 2>/dev/null || true
  rm -f "$TOOL_TSV"
  echo "[run.sh] 版本清单：$OUTDIR/env_versions.txt" >&2

  if [ -n "$MISSING_TOOLS" ]; then
    {
      echo "[run.sh] 警告：以下工具在**当前 shell 的 PATH 里**找不到：$MISSING_TOOLS"
      echo "[run.sh]       常见原因：这个 shell 没加载你的登录环境（PATH 少了 /bioapps/bin）。"
      echo "[run.sh]       当前 PATH = $PATH"
      echo "[run.sh]       若工具在 /bioapps/bin，用：PATH=/bioapps/bin:\$PATH bash run.sh run"
      echo "[run.sh]       或在交互式终端 / screen 里启动（登录 shell 才会 source 环境）"
    } >&2
  fi
fi

COMMON=(-s workflow/Snakefile --cores "$THREADS" --rerun-incomplete --printshellcmds)

CONDA_ARGS=()
if [ "$USE_CONDA" = "1" ]; then
  CONDA_ARGS=(--use-conda)
fi

# ---------------------------------------------------------------------------
# 运行摘要：让 stdout 有内容可审
#
# =-= 为什么需要这个 =-=
# `THREADS=32 bash run.sh run > x.out 2> x.err` 里，x.out 一直是 0 字节。
# 原因不是重定向写错，而是 Snakemake 的流分配：
#    stderr = Snakemake 自己的全部调度日志（Job stats / rule / Finished job /
#             "N of M steps" / 报错）
#    stdout = **各规则命令自身的输出**，且仅当该规则**没有**声明 log: 时才出现
# 本流程每条规则都声明了 log:，Snakemake 会把规则的 stdout+stderr 一起写进
# logs/<rule>/<sample>.log —— 于是 Snakemake 的 stdout 必然为空。
# 结论：这个项目的 stdout 没有天然内容，必须显式给它派活，否则"分流"只是
# 得到一个空文件 + 一个几十万行的日志。
#
# 分工：
#    *.err = 完整时间线（进度、每条命令、报错原文）—— 排查用
#    *.out = 结论摘要（结束状态、最后进度、失败规则、产物计数、版本清单）
#            —— 归档/写报告/交接用，几百行以内
# ---------------------------------------------------------------------------
emit_run_summary() {
  local rc="$1" smklog="" last_step="" failed_rules="" n
  smklog=$(ls -t .snakemake/log/*.snakemake.log 2>/dev/null | head -1 || true)
  if [ -n "$smklog" ] && [ -s "$smklog" ]; then
    last_step=$(grep -E '^[0-9]+ of [0-9]+ steps' "$smklog" 2>/dev/null | tail -1 || true)
    failed_rules=$(grep -E '^Error in rule ' "$smklog" 2>/dev/null \
                     | sed 's/^Error in rule //; s/:$//' | sort -u | tr '\n' ' ' || true)
  fi

  printf '\n'
  printf '==================== run.sh 摘要 ====================\n'
  printf '结束时间\t%s\n' "$(date '+%F %T')"
  if [ "$rc" -eq 0 ]; then
    printf '结束状态\tSUCCESS\n'
  else
    printf '结束状态\tFAILED (exit=%s)\n' "$rc"
  fi
  printf '最后进度\t%s\n' "${last_step:-（日志里没有进度行）}"
  printf 'snakemake 日志\t%s\n' "${smklog:-（无）}"
  if [ -n "$failed_rules" ]; then
    printf '失败规则\t%s\n' "$failed_rules"
    for r in $failed_rules; do
      printf '  └ 细节\tlogs/%s/<sample>.log\n' "$r"
    done
  fi

  printf '\n---------------- 关键产物计数 ----------------\n'
  printf 'filt.bam\t%s\n'      "$(ls "$OUTDIR"/bam/*.filt.bam 2>/dev/null | wc -l)"
  # 峰在 peaks/<route>/<sample>/<sample>.clean.narrowPeak，层级会随 --narrow/--broad 变，
  # 用 find 而不是写死层数
  printf 'narrowPeak\t%s\n'    "$(find "$OUTDIR/peaks" -name '*.clean.narrowPeak' 2>/dev/null | wc -l)"
  printf 'bigWig\t%s\n'        "$(ls "$OUTDIR"/bigwig/*.bw 2>/dev/null | wc -l)"
  printf 'qc/bam tsv\t%s\n'    "$(ls "$OUTDIR"/qc/bam/*.tsv 2>/dev/null | wc -l)"
  printf 'qc/pair tsv\t%s\n'   "$(ls "$OUTDIR"/qc/pair/*.tsv 2>/dev/null | wc -l)"
  printf 'consensus bed\t%s\n' "$(ls "$OUTDIR"/consensus/*.bed 2>/dev/null | wc -l)"
  printf 'diffbind 报告\t%s\n' "$(ls "$OUTDIR"/diffbind/*.report.tsv 2>/dev/null | wc -l)"
  printf 'motif 结果\t%s\n'    "$(find "$OUTDIR/motif" -name 'knownResults.txt' 2>/dev/null | wc -l)"
  printf 'HTML 报告\t%s\n'     "$(ls "$OUTDIR"/report/report.html 2>/dev/null | wc -l)"

  if [ "${QUIET_ENV:-0}" != "1" ] && [ -s "$OUTDIR/env_versions.txt" ]; then
    printf '\n---------------- 环境版本（methods 可直接引用）----------------\n'
    cat "$OUTDIR/env_versions.txt"
  fi
  printf '=====================================================\n'
}

case "${1:-dry}" in
  dry)    "$SMK" "${COMMON[@]}" -n ;;
  run)
    # 不能直接 `"$SMK" ...`：set -e 会在失败处直接退出，摘要就永远打不出来。
    rc=0
    "$SMK" "${COMMON[@]}" "${CONDA_ARGS[@]}" "${@:2}" || rc=$?
    emit_run_summary "$rc"
    exit "$rc"
    ;;
  dag)    mkdir -p docs && "$SMK" "${COMMON[@]}" --dag | dot -Tpng > docs/dag.png && echo "docs/dag.png" ;;
  unlock) "$SMK" "${COMMON[@]}" --unlock ;;
  report) "$SMK" "${COMMON[@]}" "${OUTDIR}/metrics/metrics.tsv" "${OUTDIR}/report/report.html" ;;
  *)      echo "用法：bash run.sh [dry|run|dag|unlock|report] [额外 snakemake 参数]"; exit 2 ;;
esac
