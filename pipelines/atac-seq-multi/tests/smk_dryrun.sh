#!/usr/bin/env bash
################################################################################
# tests/smk_dryrun.sh —— 多样本 Snakemake 工作流的离线 DAG 校验
#
#   bash tests/smk_dryrun.sh
#
# 干什么：造一套假数据（4 个样本 / 2 个分组、空 FASTQ、空参考、假的 HOMER），
# 让 snakemake 只构建 DAG 不执行，确认：
#   · 所有 rule 的 input/output/log/benchmark 通配符自洽
#   · 没有 AmbiguousRuleException（同一个文件能被两条 rule 生产）
#   · 没有残留的 {res(...)} 之类非 Snakemake 占位符
#   · 16 个阶段对应的 rule 全部进了 DAG
#   · IDR 只配出"组内"的重复对（不能出现 HCV_rep1_vs_Mock_rep1）
#
# 为什么值得单独写：真正的执行需要 bowtie2/samtools/MACS2/HOMER/DiffBind，
# 本机装不了；但 DAG 能不能建起来跟工具有没有装无关，能在提交前就查出来。
#
# 没装 snakemake 时直接跳过（不算失败）。
################################################################################

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0
ok()  { printf '  \033[32mPASS\033[0m %s\n' "$1"; PASS=$((PASS + 1)); }
bad() { printf '  \033[31mFAIL\033[0m %s\n' "$1"; FAIL=$((FAIL + 1)); }

if ! command -v snakemake >/dev/null 2>&1; then
    printf '\033[33m[SKIP]\033[0m 没有 snakemake，跳过 DAG 校验\n'
    printf '       装：mamba install -c bioconda -c conda-forge snakemake-minimal\n'
    exit 0
fi

echo "== 造假数据 =="
mkdir -p "$TMP"/{bin,rawdata,refs/bt2,out}

# 4 个样本 / 2 个分组 / 每组 2 个重复
# 注意：变量不能叫 GROUPS —— bash 里 GROUPS 是只读内建数组（当前用户的组 ID），
# 赋值会静默失败，分组列就会变成 20/12/61/79 这种数字
SAMPLES=(HCV_rep1 HCV_rep2 Mock_rep1 Mock_rep2)
GRPS=(HCV HCV Mock Mock)
REPS=(1 2 1 2)
for i in "${!SAMPLES[@]}"; do
    s="${SAMPLES[$i]}"
    for r in 1 2; do
        # 写一个 gzip 魔数而不是空文件：sample_sheet.py 会把 0 字节当错误
        printf '\037\213' > "$TMP/rawdata/${s}_R${r}.fastq.gz"
    done
done

{
    printf 'sample\tr1\tr2\tgroup\treplicate\n'
    for i in "${!SAMPLES[@]}"; do
        s="${SAMPLES[$i]}"
        printf '%s\t%s\t%s\t%s\t%s\n' \
            "$s" "$TMP/rawdata/${s}_R1.fastq.gz" "$TMP/rawdata/${s}_R2.fastq.gz" \
            "${GRPS[$i]}" "${REPS[$i]}"
    done
} > "$TMP/samples.tsv"

: > "$TMP/refs/genes.gtf"
: > "$TMP/refs/hg38.fa"
: > "$TMP/refs/blacklist.bed"
: > "$TMP/refs/known.motifs"
for ext in 1.bt2 2.bt2 3.bt2 4.bt2 rev.1.bt2 rev.2.bt2; do
    : > "$TMP/refs/bt2/hg38.$ext"
done

# HOMER 假命令：只为了让 homer_available() 返回 True，把 ⑫⑬ 也拉进 DAG
for t in annotatePeaks.pl findMotifsGenome.pl; do
    printf '#!/bin/sh\nexit 0\n' > "$TMP/bin/$t"
    chmod +x "$TMP/bin/$t"
done

cat > "$TMP/organism.yaml" <<EOF
genome_size: 2900338458
bowtie2_index: "$TMP/refs/bt2/hg38"
genome_fasta: "$TMP/refs/hg38.fa"
genes_gtf: "$TMP/refs/genes.gtf"
blacklist_bed: "$TMP/refs/blacklist.bed"
homer_genome: "hg38"
homer_known_motifs: "$TMP/refs/known.motifs"
ignoreForNormalization: ""
EOF

# 只写需要覆盖的键：config/config.yaml 仍然生效，这个文件叠在上面
cat > "$TMP/config.yaml" <<EOF
organism_file: "$TMP/organism.yaml"
sample_sheet: "$TMP/samples.tsv"
threads: 2
EOF

echo
echo "== 构建 DAG =="
LOG="$TMP/dag.log"
PATH="$TMP/bin:$PATH" snakemake \
    -s "$ROOT/workflow/Snakefile" \
    --configfile "$TMP/config.yaml" \
    -n -j 2 --nolock --printshellcmds \
    > "$LOG" 2>&1
RC=$?

if [[ $RC -eq 0 ]]; then
    ok "snakemake -n 正常退出"
else
    bad "snakemake -n 退出码 $RC"
    echo "        最后 25 行："
    tail -25 "$LOG" | sed 's/^/        /'
fi

# ---------------------------------------------------------------------------
# 逐项断言
# ---------------------------------------------------------------------------
if grep -q "AmbiguousRuleException" "$LOG"; then
    bad "存在规则歧义（AmbiguousRuleException）"
    grep -A3 "AmbiguousRuleException" "$LOG" | sed 's/^/        /'
else
    ok "没有规则歧义"
fi

# 非 Snakemake 占位符漏进 shell 的典型症状
STALE='\{(res\(|SCRIPTS\}|RES\}|LOGS\}|BENCH\}|SAMPLES\[|PROJECT_ROOT\})'
if grep -qE "$STALE" "$LOG"; then
    bad "shell 命令里有未展开的 Python 表达式"
    grep -nE "$STALE" "$LOG" | head -5 | sed 's/^/        /'
else
    ok "没有残留的 Python 占位符"
fi

# 16 个阶段对应的 rule 是否都进了 DAG
expect_rules=(
    fastqc_raw fastp fastqc_clean
    bowtie2 bam_filter atac_shift resort frag_bin
    macs2 blacklist frip fingerprint bamcoverage
    tss_bed tss_profile tss_profile_all
    consensus_sorted_bed multiinter consensus
    idr_pair idr_summary
    diffbind_sheet diffbind
    annotate_peaks motif_consensus
    diffmotif
    bam_summary pca_plot corr_plot corr_summary
    collect_metrics multi_qc report
)
missing=()
for r in "${expect_rules[@]}"; do
    grep -qE "^\s*$r\s+[0-9]+$" "$LOG" || missing+=("$r")
done
if [[ ${#missing[@]} -eq 0 ]]; then
    ok "16 个阶段对应 ${#expect_rules[@]} 条 rule 全部在 DAG 里"
else
    bad "DAG 里缺 rule：${missing[*]}"
fi

# ---- ★ IDR：只配组内重复对 ----
if grep -q "HCV_rep1_vs_HCV_rep2" "$LOG"; then
    ok "IDR 配出了 HCV 组内对（HCV_rep1_vs_HCV_rep2）"
else
    bad "IDR 没有配出 HCV 组内对"
fi
if grep -q "Mock_rep1_vs_Mock_rep2" "$LOG"; then
    ok "IDR 配出了 Mock 组内对（Mock_rep1_vs_Mock_rep2）"
else
    bad "IDR 没有配出 Mock 组内对"
fi
if grep -qE "HCV_rep1_vs_Mock|Mock_rep1_vs_HCV" "$LOG"; then
    bad "IDR 跨组配对了（IDR 只在组内做）"
else
    ok "IDR 没有跨组配对"
fi

# ---- ★ consensus ----
grep -q -- "bedtools multiinter -i" "$LOG" && ok "★ consensus 用 bedtools multiinter" || bad "★ 缺 multiinter"
grep -q -- "consensus.py" "$LOG"          && ok "★ consensus.py 在 DAG 里"        || bad "★ 缺 consensus.py"
grep -q -- "--min-samples" "$LOG"         && ok "★ consensus 带 --min-samples"    || bad "★ 缺 --min-samples"

# ---- ★ DiffBind / 差异 motif ----
grep -q -- "diffbind.R" "$LOG"            && ok "★ diffbind.R 在 DAG 里"          || bad "★ 缺 diffbind.R"
grep -q -- "diff_peaks.py" "$LOG"         && ok "★ diff_peaks.py 切 UP/DOWN"      || bad "★ 缺 diff_peaks.py"
grep -q -- "--consensus" "$LOG"           && ok "★ DiffBind 用固定 consensus 集"  || bad "★ DiffBind 没用 consensus"
grep -q -- "UP.narrowPeak" "$LOG"         && ok "★ 差异 motif 读 UP peak"         || bad "★ 缺 UP.narrowPeak"
grep -q -- "DOWN.narrowPeak" "$LOG"       && ok "★ 差异 motif 读 DOWN peak"       || bad "★ 缺 DOWN.narrowPeak"

# ---- ★ PCA ----
grep -q -- "multiBamSummary bins" "$LOG"  && ok "★ multiBamSummary 在 DAG 里"     || bad "★ 缺 multiBamSummary"
grep -q -- "plotPCA" "$LOG"               && ok "★ plotPCA 在 DAG 里"             || bad "★ 缺 plotPCA"
grep -q -- "plotCorrelation" "$LOG"       && ok "★ plotCorrelation 在 DAG 里"     || bad "★ 缺 plotCorrelation"

# ---- 关键参数是否真的出现在命令行里 ----
grep -q -- "--ATACshift" "$LOG"           && ok "⑤ alignmentSieve 带 --ATACshift" || bad "⑤ 缺 --ATACshift"
grep -q -- "-f BAMPE" "$LOG"              && ok "⑧ MACS2 用 BAMPE 模式"           || bad "⑧ 不是 BAMPE 模式"
grep -q -- "--nomodel" "$LOG"             && ok "⑧ MACS2 带 --nomodel"            || bad "⑧ 缺 --nomodel"
grep -q -- "intersect -v" "$LOG"          && ok "⑨ 黑名单用 intersect -v"         || bad "⑨ 黑名单用法不对"
grep -q -- "--normalizeUsing CPM" "$LOG"  && ok "⑪ bamCoverage CPM 归一"          || bad "⑪ 缺 CPM 归一"
grep -q -- "annotatePeaks.pl" "$LOG"      && ok "⑫ annotatePeaks 在 DAG 里"       || bad "⑫ 缺 annotatePeaks"
grep -q -- "findMotifsGenome.pl" "$LOG"   && ok "⑬ findMotifsGenome 在 DAG 里"    || bad "⑬ 缺 findMotifsGenome"

# MACS2 绝对不能带 --shift/--extsize（BAMPE 模式下会被静默忽略）
if grep -q -- "--shift\|--extsize" "$LOG"; then
    bad "⑧ 出现了 --shift/--extsize（BAMPE 模式下静默无效）"
else
    ok "⑧ 没有误传 --shift/--extsize"
fi

# ---- 负例：样本表缺 group 列时必须报错，不能静默跑 ----
echo
echo "== 负例：样本表缺 group 列 =="
BAD="$TMP/bad_samples.tsv"
{
    printf 'sample\tr1\tr2\treplicate\n'
    printf 'A\t%s\t%s\t1\n' "$TMP/rawdata/HCV_rep1_R1.fastq.gz" "$TMP/rawdata/HCV_rep1_R2.fastq.gz"
} > "$BAD"

cat > "$TMP/bad_config.yaml" <<EOF
organism_file: "$TMP/organism.yaml"
sample_sheet: "$BAD"
threads: 2
EOF

BADLOG="$TMP/bad.log"
PATH="$TMP/bin:$PATH" snakemake \
    -s "$ROOT/workflow/Snakefile" \
    --configfile "$TMP/bad_config.yaml" \
    -n -j 2 --nolock > "$BADLOG" 2>&1
BRC=$?

if [[ $BRC -ne 0 ]] && grep -q "group" "$BADLOG"; then
    ok "缺 group 列时构建失败并指明原因"
else
    bad "缺 group 列时没有正确报错（退出码 $BRC）"
    tail -8 "$BADLOG" | sed 's/^/        /'
fi

echo
printf '== 结果：%d 通过 / %d 失败 ==\n' "$PASS" "$FAIL"
[[ $FAIL -eq 0 ]] || exit 1
