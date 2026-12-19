#!/usr/bin/env bash
# 装完环境先跑一遍：哪个工具没装、版本够不够，一次说清楚。
# 很多"跑不通"其实是 samtools 1.9 没有 view -e、featureCounts 没有 --countReadPairs。
set -uo pipefail
fail=0

need() {
  # 三个参数都必须有默认值：脚本开了 set -u，而 need 经常只传命令名
  local cmd=$1 min=${2:-} note=${3:-}
  if ! command -v "$cmd" >/dev/null 2>&1; then
    printf '%-22s MISSING  %s\n' "$cmd" "$note"; fail=1; return
  fi
  printf '%-22s ok       %s\n' "$cmd" "$(command -v "$cmd")"
}

need fastqc
need fastp
need bowtie2
need samtools ">=1.16（view -e）"
need bedtools
need macs3
need bamCoverage
need computeMatrix
need plotFingerprint
need featureCounts ">=2.0.2（--countReadPairs）"
need findMotifsGenome.pl
need annotatePeaks.pl
need TOBIAS
need multiqc
need Rscript
need snakemake

# 光有命令行工具不够：流程自己的脚本还要 Python 模块和 R 包。
# 注意 py_mod 测的是 **PATH 上的 python3**，也就是 Snakemake 真正会调用的那个，
# 不是随便一个能用的 python。
py_mod() {
  local m=$1
  if python3 -c "import $m" >/dev/null 2>&1; then
    printf '%-22s ok       python: %s\n' "py:$m" "$m"
  else
    printf '%-22s MISSING  python 模块（%s，当前 python3=%s）\n' "py:$m" "$m" "$(command -v python3)"
    fail=1
  fi
}
py_mod yaml            # Snakefile 与 doctor 自己都要读 yaml
py_mod pyBigWig        # tss_enrichment.py 读 bigWig
need ame "MEME 套件（AME 富集用）"

# 检查用的解释器另找一个能 import yaml 的：PATH 上的 python3 缺 pyyaml 时，
# 后面的参考数据检查不该跟着一起崩（那会掩盖真正的问题）
PY=$(command -v python3 || echo python3)
if ! "$PY" -c "import yaml" >/dev/null 2>&1; then
  for c in /usr/bin/python3 python3.12 python3.11 python3.10; do
    if command -v "$c" >/dev/null 2>&1 && "$c" -c "import yaml" >/dev/null 2>&1; then
      echo "（参考数据检查改用 $c 执行；但流程要跑起来，PATH 上的 python3 仍必须有 yaml + pyBigWig）"
      PY=$(command -v "$c"); break
    fi
  done
fi

echo
echo "---- 版本 ----"
samtools --version 2>/dev/null | head -1
featureCounts -v 2>&1 | grep -i version || true
macs3 --version 2>/dev/null || true
TOBIAS --version 2>/dev/null | head -1

# R 包：默认 Rscript 未必带 DiffBind（/bioapps 这类 root 只读目录装不进去），
# 但系统自带 R 可能有。按 run.sh 完全相同的规则挑一个能用的，避免误报"缺失"。
RS=""
for c in "$(command -v Rscript 2>/dev/null)" /usr/bin/Rscript /usr/local/bin/Rscript; do
  [ -n "$c" ] && [ -x "$c" ] || continue
  if "$c" -e 'suppressMessages({library(DiffBind);library(DESeq2);library(ggplot2)})' >/dev/null 2>&1; then
    RS=$c; break
  fi
done
if [ -n "$RS" ]; then
  printf 'R 包                  ok       %s\n' "$RS"
  "$RS" -e 'cat("  DiffBind ", as.character(packageVersion("DiffBind")),
                "| DESeq2 ", as.character(packageVersion("DESeq2")),
                "| ggplot2 ", as.character(packageVersion("ggplot2")), "\n")' 2>/dev/null
  if [ "$RS" != "$(command -v Rscript 2>/dev/null)" ]; then
    echo "  ↳ 默认 Rscript 缺这些包；run.sh 启动时会自动切到 $RS，不用手工改 PATH"
  fi
else
  echo "R 包                  MISSING  DiffBind/DESeq2/ggplot2（默认 Rscript 与 /usr/bin/Rscript 都没有）"
  fail=1
fi

echo
echo "---- 参考数据 ----"
"$PY" - <<'PY'
import os, sys, yaml
cfg = yaml.safe_load(open("config/config.yaml"))
# organism_file 优先（与 Snakefile 的解析顺序一致），否则按 genome 找 organisms/<genome>.yaml
org_path = cfg.get("organism_file") or os.path.join("config", "organisms", cfg["genome"] + ".yaml")
org = yaml.safe_load(open(org_path))
print(f"genome = {cfg['genome']}   ({org_path})")
bad = False
for k in ("genome_fasta", "bowtie2_index", "gtf", "blacklist", "jaspar_motifs"):
    p = org[k]
    p = p if os.path.isabs(p) else os.path.join(os.getcwd(), p)
    ok = os.path.exists(p) or os.path.exists(p + ".1.bt2") or os.path.exists(p + ".rev.1.bt2")
    print(f"  {k:16s} {'ok' if ok else 'MISSING'}  {p}")
    bad = bad or not ok

# fasta 索引：bedtools getfasta 与 TOBIAS ATACorrect 都要 .fai，缺了会在 mid-run 才报错
fa = org["genome_fasta"]
fa = fa if os.path.isabs(fa) else os.path.join(os.getcwd(), fa)
fai_ok = os.path.exists(fa + ".fai")
print(f"  {'genome_fasta.fai':16s} {'ok' if fai_ok else 'MISSING'}  {fa}.fai")
bad = bad or not fai_ok

# MEME 里必须真有 tf_of_interest，否则 BINDetect 跑完也只是个空图
tfs = (cfg.get("tobias") or {}).get("tf_of_interest") or []
meme = org["jaspar_motifs"]
meme = meme if os.path.isabs(meme) else os.path.join(os.getcwd(), meme)
if tfs and os.path.exists(meme):
    names = set()
    with open(meme) as fh:
        for line in fh:
            if line.startswith("MOTIF"):
                names.add(line.split()[-1])       # "MOTIF MA0506.2 Nrf1" -> Nrf1
    for tf in tfs:
        hit = [n for n in names if n.lower() == tf.lower()]
        print(f"  {'motif:' + tf:16s} {'ok' if hit else 'MISSING'}  在 {os.path.basename(meme)} 里"
              + (f"（实际名字 {hit[0]}）" if hit else "  ← tf_of_interest 与 MEME 命名不一致"))
        bad = bad or not hit

sys.exit(1 if bad else 0)
PY
[ $? -ne 0 ] && fail=1

echo
echo "---- HOMER 基因组包 ----"
# homer 二进制装了 != 装了基因组数据。这里只 WARN 不 fail：不跑 motif 层时不影响前 6 层。
# 定位方式：从 findMotifsGenome.pl 的真实路径反推安装前缀，再从 PATH 里找 configureHomer.pl。
# 不能只看 $CONDA_PREFIX —— 全局装的 homer（/bioapps/bin 之类）根本没有 CONDA_PREFIX。
"$PY" - <<'PY'
import os, shutil, yaml

cfg = yaml.safe_load(open("config/config.yaml"))
org_path = cfg.get("organism_file") or os.path.join("config", "organisms", cfg["genome"] + ".yaml")
g = yaml.safe_load(open(org_path)).get("homer_genome")

cands = []
exe = shutil.which("findMotifsGenome.pl")
if exe:
    # <prefix>/bin/findMotifsGenome.pl -> <prefix>/share/homer/data/genomes
    prefix = os.path.dirname(os.path.dirname(os.path.realpath(exe)))
    cands.append(os.path.join(prefix, "share", "homer", "data", "genomes", g))
    cands.append(os.path.join(prefix, "data", "genomes", g))
if os.environ.get("HOMER_DATA"):
    cands.append(os.path.join(os.environ["HOMER_DATA"], "genomes", g))
if os.environ.get("CONDA_PREFIX"):
    cands.append(os.path.join(os.environ["CONDA_PREFIX"], "share", "homer", "data", "genomes", g))

hit = next((d for d in cands if os.path.isdir(d) and os.listdir(d)), None)
if hit:
    print(f"  homer_genome     ok      {hit}")
    print(f"    （里面有：{', '.join(sorted(os.listdir(hit))[:6])} …）")
elif not cands:
    print(f"  homer_genome     SKIP    找不到 findMotifsGenome.pl，无法判断")
else:
    print(f"  homer_genome     MISSING 试过：")
    for d in cands:
        print(f"    - {d}")
    print(f"    修复：perl <homer>/configureHomer.pl -install {g}")
PY

exit $fail
