#!/usr/bin/env bash
################################################################################
# 离线单测：不依赖任何生信工具，只用合成数据验证 src/py/ 下的解析与计算逻辑。
#
#   bash tests/run_tests.sh
#
# 覆盖（带 ★ 的是多样本流程独有的脚本）：
#   · sample_sheet     样本表解析 + 校验（缺列/重名/replicate 非数字）
#   · consensus      ★ multiinter → consensus peak（按覆盖样本集合合并）
#   · idr_summary    ★ IDR 12 列输出 → 通过数 + 可复现比例
#   · diff_peaks     ★ DiffBind report → UP / DOWN / 不显著
#   · multi_qc       ★ metrics 长表 → 宽表（行=样本）
#   · collect_metrics  阈值判读 PASS/WARN
#   · make_report_multi ★ 自包含 HTML 报告
#   · corr_summary   ★ npz → 组内/组间相关（没装 numpy 时跳过）
#
# 不在覆盖范围：frag_bin.py（需要真 BAM + samtools）、diffbind.R（需要 Bioconductor）、
# volcano.py（需要 matplotlib，缺了会自己跳过）。
################################################################################

set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(dirname "$HERE")"
SCRIPTS="$ROOT/src/py"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT

PASS=0
FAIL=0

check() {  # check <描述> <期望出现的字符串> <文件>
    local desc="$1" want="$2" file="$3"
    if [[ ! -s "$file" ]]; then
        printf '  \033[31mFAIL\033[0m %s —— 输出文件为空\n' "$desc"
        FAIL=$((FAIL + 1)); return
    fi
    if grep -q -- "$want" "$file"; then
        printf '  \033[32mPASS\033[0m %s\n' "$desc"
        PASS=$((PASS + 1))
    else
        printf '  \033[31mFAIL\033[0m %s —— 没找到 "%s"\n' "$desc" "$want"
        printf '        实际内容：\n'; sed 's/^/          /' "$file" | head -8
        FAIL=$((FAIL + 1))
    fi
}

check_lacks() {
    local desc="$1" bad="$2" file="$3"
    if grep -q -- "$bad" "$file"; then
        printf '  \033[31mFAIL\033[0m %s —— 不该出现 "%s"\n' "$desc" "$bad"
        FAIL=$((FAIL + 1))
    else
        printf '  \033[32mPASS\033[0m %s\n' "$desc"
        PASS=$((PASS + 1))
    fi
}

check_rc() {  # check_rc <描述> <期望退出码> <命令...>
    local desc="$1" want="$2"; shift 2
    "$@" >/dev/null 2>&1
    local rc=$?
    if [[ "$rc" == "$want" ]]; then
        printf '  \033[32mPASS\033[0m %s\n' "$desc"; PASS=$((PASS + 1))
    else
        printf '  \033[31mFAIL\033[0m %s —— 期望退出码 %s，实际 %s\n' "$desc" "$want" "$rc"
        FAIL=$((FAIL + 1))
    fi
}

echo "== 准备合成数据 =="

for s in HCV_rep1 HCV_rep2 Mock_rep1 Mock_rep2; do
    printf '\037\213' > "$TMP/${s}_R1.fastq.gz"
    printf '\037\213' > "$TMP/${s}_R2.fastq.gz"
done

SHEET="$TMP/samples.tsv"
{
    printf 'sample\tr1\tr2\tgroup\treplicate\n'
    for s in HCV_rep1 HCV_rep2; do
        printf '%s\t%s\t%s\tHCV\t%s\n' "$s" "$TMP/${s}_R1.fastq.gz" "$TMP/${s}_R2.fastq.gz" "${s##*rep}"
    done
    for s in Mock_rep1 Mock_rep2; do
        printf '%s\t%s\t%s\tMock\t%s\n' "$s" "$TMP/${s}_R1.fastq.gz" "$TMP/${s}_R2.fastq.gz" "${s##*rep}"
    done
} > "$SHEET"

echo
echo "== sample_sheet =="
python3 "$SCRIPTS/sample_sheet.py" "$SHEET" --emit bash --quiet > "$TMP/sheet.sh" 2>/dev/null
check "解析出 4 个样本"        "SAMPLES=(HCV_rep1 HCV_rep2 Mock_rep1 Mock_rep2)" "$TMP/sheet.sh"
check "分组列正确"            "S_GROUP=(HCV HCV Mock Mock)"                    "$TMP/sheet.sh"
check "重复编号列正确"        "S_REP=(1 2 1 2)"                                "$TMP/sheet.sh"
check "R1 列带路径"           "HCV_rep1_R1.fastq.gz"                           "$TMP/sheet.sh"

# eval 出来的数组必须真的能用（bash 3.2 没有关联数组，靠并行数组）
# shellcheck source=/dev/null
( source "$TMP/sheet.sh"
  [[ "${#SAMPLES[@]}" -eq 4 && "${S_GROUP[2]}" == "Mock" ]] ) \
  && { printf '  \033[32mPASS\033[0m eval 后数组可用\n'; PASS=$((PASS + 1)); } \
  || { printf '  \033[31mFAIL\033[0m eval 后数组不可用\n'; FAIL=$((FAIL + 1)); }

python3 "$SCRIPTS/sample_sheet.py" "$SHEET" --emit tsv --quiet --out "$TMP/sheet_norm.tsv" >/dev/null 2>&1
check "规范化表格保留表头" "sample	r1	r2	group	replicate" "$TMP/sheet_norm.tsv"

BAD1="$TMP/bad1.tsv"
printf 'sample\tr1\tr2\treplicate\nA\t%s\t%s\t1\n' \
    "$TMP/HCV_rep1_R1.fastq.gz" "$TMP/HCV_rep1_R2.fastq.gz" > "$BAD1"
check_rc "缺 group 列时退出码 1" 1 \
    python3 "$SCRIPTS/sample_sheet.py" "$BAD1" --emit bash

BAD2="$TMP/bad2.tsv"
{
    printf 'sample\tr1\tr2\tgroup\treplicate\n'
    printf 'A\t%s\t%s\tHCV\t1\n' "$TMP/HCV_rep1_R1.fastq.gz" "$TMP/HCV_rep1_R2.fastq.gz"
    printf 'A\t%s\t%s\tHCV\t2\n' "$TMP/HCV_rep1_R1.fastq.gz" "$TMP/HCV_rep1_R2.fastq.gz"
} > "$BAD2"
check_rc "样本重名时退出码 1" 1 \
    python3 "$SCRIPTS/sample_sheet.py" "$BAD2" --emit bash

BAD3="$TMP/bad3.tsv"
printf 'sample\tr1\tr2\tgroup\treplicate\nA\t%s\t%s\tHCV\tx\n' \
    "$TMP/HCV_rep1_R1.fastq.gz" "$TMP/HCV_rep1_R2.fastq.gz" > "$BAD3"
check_rc "replicate 非数字时退出码 1" 1 \
    python3 "$SCRIPTS/sample_sheet.py" "$BAD3" --emit bash

echo
echo "== consensus（★ multiinter → consensus peak） =="
# multiinter 5 列：chrom start end num list（list 是覆盖该区间的文件编号）
#   ① 100-200 与 ② 200-300：覆盖集合都是 {1,2}，相邻 → 应该 merge 成 100-300
#   ③ 500-600：覆盖集合 {1,2,3}，和上面不同 → 不能并进去
#   ④ 900-1000：只被 1 个样本覆盖 → min-samples=2 时丢掉
#
# 这个用例专门盯一个很容易写错的点：**只按重叠 merge 是错的**。
# 那样 ③ 会被 ①② 的合并结果吞掉，consensus 就退化成并集了。
cat > "$TMP/mi.tsv" <<'EOF'
chr1	100	200	2	1,2
chr1	200	300	2	1,2
chr1	500	600	3	1,2,3
chr1	900	1000	1	1
EOF
python3 "$SCRIPTS/consensus.py" --multiinter "$TMP/mi.tsv" \
    --samples A,B,C --min-samples 2 \
    --bed "$TMP/cons.bed" --matrix "$TMP/member.tsv" --stats "$TMP/cons_stats.tsv" >/dev/null 2>&1
check "min-samples=2 得到 2 个区域" "consensus_peaks	2" "$TMP/cons_stats.tsv"
check "覆盖集合相同的相邻区间被 merge（100-300）" "chr1	100	300" "$TMP/cons.bed"
check "覆盖集合不同的区间没被吞掉（500-600）"     "chr1	500	600" "$TMP/cons.bed"
check_lacks "只被 1 个样本覆盖的区域被丢掉"       "900"          "$TMP/cons.bed"
check "membership 表头带样本名" "A	B	C" "$TMP/member.tsv"

# min-samples=1 时并集，4 段全在（①②合并后算 1 个，共 3 个区域）
python3 "$SCRIPTS/consensus.py" --multiinter "$TMP/mi.tsv" \
    --samples A,B,C --min-samples 1 \
    --bed "$TMP/cons1.bed" --matrix "$TMP/member1.tsv" --stats "$TMP/cons1_stats.tsv" >/dev/null 2>&1
check "min-samples=1 时是并集（3 个区域）" "consensus_peaks	3" "$TMP/cons1_stats.tsv"

echo
echo "== idr_summary（★ 12 列 IDR 输出） =="
# 12 列：chr start end name score strand signalValue p-value q-value summit localIDR globalIDR
cat > "$TMP/pair.idr.txt" <<'EOF'
chr1	100	200	p1	1000	.	10.5	5.0	4.0	50	0.01	0.01
chr1	300	400	p2	900	.	9.0	4.5	3.5	50	0.02	0.02
chr1	500	600	p3	800	.	8.0	4.0	3.0	50	0.30	0.30
chr1	700	800	p4	700	.	7.0	3.5	2.5	50	0.40	0.40
EOF
printf 'chr1\t100\t200\nchr1\t300\t400\nchr1\t500\t600\nchr1\t700\t800\nchr1\t900\t1000\n' > "$TMP/a.narrowPeak"
printf 'chr1\t100\t200\nchr1\t300\t400\nchr1\t500\t600\nchr1\t700\t800\n' > "$TMP/b.narrowPeak"

python3 "$SCRIPTS/idr_summary.py" --idr "$TMP/pair.idr.txt" \
    --peaks-a "$TMP/a.narrowPeak" --peaks-b "$TMP/b.narrowPeak" \
    --threshold 0.05 --sample-a A --sample-b B --group HCV \
    --out "$TMP/idr_sum.tsv" >/dev/null 2>&1
check "global IDR<0.05 有 2 个"     "idr_pass_global	2"      "$TMP/idr_sum.tsv"
check "总数 4"                      "idr_total	4"            "$TMP/idr_sum.tsv"
check "可复现比例 = 2/min(5,4) = 0.5" "reproducible_fraction	0.5000" "$TMP/idr_sum.tsv"
check_rc "IDR 输出缺失时退出码 1" 1 \
    python3 "$SCRIPTS/idr_summary.py" --idr "$TMP/nope.txt" \
        --peaks-a "$TMP/a.narrowPeak" --peaks-b "$TMP/b.narrowPeak" --out "$TMP/x.tsv"

echo
echo "== diff_peaks（★ DiffBind report → UP/DOWN） =="
# DiffBind report 的列名随版本变，这里用新版本带后缀的形式，验证前缀匹配
{
    printf 'seqnames\tstart\tend\twidth\tstrand\tConc\tConc_Mock\tConc_HCV\tFold\tp.value\tFDR\n'
    printf 'chr1\t100\t300\t200\t*\t5.0\t8.0\t2.0\t3.0\t1e-10\t1e-08\n'   # UP
    printf 'chr1\t400\t600\t200\t*\t5.0\t9.0\t1.5\t4.5\t1e-12\t1e-10\n'   # UP
    printf 'chr1\t700\t900\t200\t*\t5.0\t2.0\t7.0\t-3.2\t1e-9\t1e-07\n'   # DOWN
    printf 'chr1\t950\t1100\t150\t*\t5.0\t5.1\t4.9\t-0.1\t0.8\t0.9\n'     # NS
} > "$TMP/report.tsv"

mkdir -p "$TMP/db"
python3 "$SCRIPTS/diff_peaks.py" --report "$TMP/report.tsv" --outdir "$TMP/db" \
    --contrast HCV_vs_Mock --fdr 0.05 --lfc 1.0 >/dev/null 2>&1
check "UP 2 个"                "up_peaks	2"   "$TMP/db/HCV_vs_Mock.stats.tsv"
check "DOWN 1 个"              "down_peaks	1" "$TMP/db/HCV_vs_Mock.stats.tsv"
check "不显著 1 个"             "not_significant	1" "$TMP/db/HCV_vs_Mock.stats.tsv"
if [[ "$(wc -l < "$TMP/db/HCV_vs_Mock.UP.narrowPeak")" -eq 2 ]]; then
    printf '  \033[32mPASS\033[0m UP.narrowPeak 有 2 行\n'; PASS=$((PASS + 1))
else
    printf '  \033[31mFAIL\033[0m UP.narrowPeak 行数不对\n'; FAIL=$((FAIL + 1))
fi
if [[ "$(awk 'NR==1{print NF}' "$TMP/db/HCV_vs_Mock.UP.narrowPeak")" -eq 10 ]]; then
    printf '  \033[32mPASS\033[0m narrowPeak 是 10 列\n'; PASS=$((PASS + 1))
else
    printf '  \033[31mFAIL\033[0m narrowPeak 列数不对\n'; FAIL=$((FAIL + 1))
fi
check "全量表带 direction 列"  "direction" "$TMP/db/HCV_vs_Mock.diff.tsv"
# 方向要写死在表里：DiffBind 的 Fold = Conc(第一组) - Conc(第二组)，正值表示
# 第一组更高，所以 <A>_vs_<B> 里 UP 一定是在 A 组更高。报告靠这两行才不用猜。
check "UP 说明是前者更高"  "up_in	HCV"  "$TMP/db/HCV_vs_Mock.stats.tsv"
check "DOWN 说明是后者更高" "down_in	Mock" "$TMP/db/HCV_vs_Mock.stats.tsv"

echo
echo "== multi_qc（★ 长表 → 宽表） =="
mkdir -p "$TMP/metrics"
printf '01_fastqc\ttotal_sequences\t40000000\treads\t\n'    > "$TMP/metrics/01_fastqc.S1.tsv"
printf '10_frip\tfrip_all\t0.42\tratio\t>0.20\n'            > "$TMP/metrics/10_frip.S1.tsv"
printf '01_fastqc\ttotal_sequences\t38000000\treads\t\n'    > "$TMP/metrics/01_fastqc.S2.tsv"
printf '10_frip\tfrip_all\t0.38\tratio\t>0.20\n'            > "$TMP/metrics/10_frip.S2.tsv"
printf '20_consensus\tconsensus_peaks\t50000\tpeaks\t\n'    > "$TMP/metrics/20_consensus.tsv"

python3 "$SCRIPTS/multi_qc.py" --metrics "$TMP/metrics" --samples S1,S2 \
    --out "$TMP/multi_qc.tsv" >/dev/null 2>&1
check "宽表有 S1 行"        "S1"      "$TMP/multi_qc.tsv"
check "宽表有 S2 行"        "S2"      "$TMP/multi_qc.tsv"
check "FRiP 落到 S1 行"     "0.42"    "$TMP/multi_qc.tsv"
check_lacks "全局指标不进宽表" "50000" "$TMP/multi_qc.tsv"

echo
echo "== collect_metrics =="
printf '10_frip\tfrip_all\t0.42\tratio\t>0.20\n'  > "$TMP/metrics/10_frip.S3.tsv"
printf '03_bowtie2\tchrm_fraction\t0.27\tratio\t<0.05\n' > "$TMP/metrics/03_bowtie2.S3.tsv"
python3 "$SCRIPTS/collect_metrics.py" --metrics "$TMP/metrics" --out "$TMP/summary.tsv" >/dev/null 2>&1
check "FRiP 0.42 判 PASS"  "0.42	ratio	>0.20	PASS"  "$TMP/summary.tsv"
check "chrM 27% 判 WARN"   "0.27	ratio	<0.05	WARN"  "$TMP/summary.tsv"

# ---- 回归：多样本的行不能互相覆盖 ----------------------------------------
# 曾经的去重键是 (step, key)，01_fastqc.S1/S2 的 total_sequences 会互相顶掉，
# summary.tsv 只剩最后一个样本 —— 不报错，但数据少了。现在键里带变体名。
check "S1 的 total_sequences 保留"  "40000000" "$TMP/summary.tsv"
check "S2 的 total_sequences 保留"  "38000000" "$TMP/summary.tsv"
check "S3 的 FRiP 也保留"           "0.42"     "$TMP/summary.tsv"
if [ "$(awk -F'\t' '$2=="total_sequences"' "$TMP/summary.tsv" | wc -l | tr -d ' ')" = "2" ]; then
    printf '  \033[32mPASS\033[0m 两个样本的 total_sequences 是两行\n'
else
    printf '  \033[31mFAIL\033[0m 两个样本的 total_sequences 被合并成一行\n'; FAIL=$((FAIL + 1))
fi
check "summary 带 sample 列" "sample" "$TMP/summary.tsv"

# ---- 回归：同一个 step+key 的多个对比（bench 区分）不能互相顶掉 ----------
# diffmotif 会对每个对比/方向写一行 top_motif，区分信息在 bench 列。
printf '25_diffmotif\ttop_motif\tNFY\t\tHCV_vs_Mock.UP\n'   > "$TMP/metrics/25_diffmotif.tsv"
printf '25_diffmotif\ttop_motif\tCTCF\t\tHCV_vs_Mock.DOWN\n' >> "$TMP/metrics/25_diffmotif.tsv"
printf '25_diffmotif\ttop_motif\tAP1\t\tMock_vs_HCV.UP\n'    >> "$TMP/metrics/25_diffmotif.tsv"
python3 "$SCRIPTS/collect_metrics.py" --metrics "$TMP/metrics" --out "$TMP/summary2.tsv" >/dev/null 2>&1
check "UP 的 top_motif 保留"   "HCV_vs_Mock.UP"   "$TMP/summary2.tsv"
check "DOWN 的 top_motif 保留" "HCV_vs_Mock.DOWN" "$TMP/summary2.tsv"
check "另一个对比也保留"       "Mock_vs_HCV.UP"   "$TMP/summary2.tsv"

echo
echo "== make_report_multi（★ 自包含 HTML） =="
RES="$TMP/results"
mkdir -p "$RES"/{10_consensus,11_idr,12_diffbind,13_annot/all,16_pca,99_report}
cp "$TMP/summary.tsv" "$RES/99_report/summary.tsv"
cp "$TMP/multi_qc.tsv" "$RES/99_report/multi_qc.tsv"
printf 'consensus_peaks\t50000\nconsensus_mean_width\t450\n' > "$RES/10_consensus/consensus_stats.tsv"
printf 'group\tsample_a\tsample_b\tpeaks_a\tpeaks_b\tidr_pass\tidr_total\treproducible_fraction\n' \
    > "$RES/11_idr/idr_summary.tsv"
printf 'HCV\tHCV_rep1\tHCV_rep2\t40000\t39000\t32000\t36000\t0.82\n' >> "$RES/11_idr/idr_summary.tsv"
printf 'annotation\tcount\tpercent\nPromoter (<=1kb)\t20000\t28.00\nTotal\t71000\t100.00\n' \
    > "$RES/13_annot/all/annotation_distribution.tsv"
printf 'mean_within_group_corr\t0.9612\nmean_between_group_corr\t0.8734\n' \
    > "$RES/16_pca/correlation_summary.tsv"

python3 "$SCRIPTS/make_report_multi.py" --results "$RES" --outdir "$RES/99_report" \
    --samples S1,S2 --groups HCV,Mock >/dev/null 2>&1
check "生成了 HTML 报告"      "<!DOCTYPE html>" "$RES/99_report/report.html"
check "报告带样本概览"        "样本"            "$RES/99_report/report.html"
check "报告带 consensus 一节" "consensus"       "$RES/99_report/report.html"
check "报告带 IDR 一节"       "IDR"             "$RES/99_report/report.html"
check "报告带产物清单"        "12_diffbind"     "$RES/99_report/report.html"

echo
echo "== corr_summary（★ npz → 组内/组间相关） =="
if python3 -c "import numpy" >/dev/null 2>&1; then
    python3 - "$TMP/bam_summary.npz" <<'PY'
import numpy as np, sys
# multiBamSummary 的 npz：matrix（bin × 样本）+ labels
mat = np.array([[10, 11, 2, 3],
                [20, 22, 4, 5],
                [30, 31, 6, 7],
                [40, 41, 8, 9],
                [50, 52, 10, 11]], dtype=float)
np.savez(sys.argv[1], matrix=mat, labels=np.array(["A1", "A2", "B1", "B2"]))
PY
    python3 "$SCRIPTS/corr_summary.py" --npz "$TMP/bam_summary.npz" \
        --out "$TMP/corr.tsv" --groups A,A,B,B --samples A1,A2,B1,B2 >/dev/null 2>&1
    check "算出组内平均相关" "mean_within_group_corr"  "$TMP/corr.tsv"
    check "算出组间平均相关" "mean_between_group_corr" "$TMP/corr.tsv"
else
    printf '  \033[33mSKIP\033[0m 没装 numpy，跳过 corr_summary\n'
fi

echo
echo "== Snakefile 静态检查（不依赖 snakemake） =="
# Snakemake 7.32 起明确禁止同一条 rule 同时写 run: 和 conda:：
#   "Conda environments are only allowed with shell, script, notebook,
#    or wrapper directives (not with run or template_engine)"
# 本地装的是 9.x 时不会报这个错，到服务器上才炸，所以这里静态扫一遍。
if python3 - "$ROOT" <<'PY'
import glob, os, re, sys
root = sys.argv[1]
bad = []
for f in sorted(glob.glob(os.path.join(root, "workflow", "rules", "*.smk"))):
    src = open(f, encoding="utf-8", errors="replace").read()
    starts = [m.start() for m in re.finditer(r"(?m)^rule\s+\w+\s*:", src)] + [len(src)]
    for a, b in zip(starts, starts[1:]):
        blk = src[a:b]
        name = re.match(r"rule\s+(\w+)", blk).group(1)
        if re.search(r"(?m)^    run:\s*$", blk) and re.search(r"(?m)^    conda:", blk):
            bad.append("%s:%s" % (os.path.basename(f), name))
print("\n".join(bad))
sys.exit(1 if bad else 0)
PY
then
    printf '  \033[32mPASS\033[0m 没有 run:+conda: 的 rule\n'
    PASS=$((PASS + 1))
else
    printf '  \033[31mFAIL\033[0m 有 rule 同时用了 run: 和 conda:（7.32 会拒绝）\n'
    FAIL=$((FAIL + 1))
fi

# 每条 rule 都该有 log: —— 出问题时没有日志就只能靠猜
if python3 - "$ROOT" <<'PY'
import glob, os, re, sys
root = sys.argv[1]
missing = []
for f in sorted(glob.glob(os.path.join(root, "workflow", "rules", "*.smk"))):
    src = open(f, encoding="utf-8", errors="replace").read()
    starts = [m.start() for m in re.finditer(r"(?m)^rule\s+\w+\s*:", src)] + [len(src)]
    for a, b in zip(starts, starts[1:]):
        blk = src[a:b]
        name = re.match(r"rule\s+(\w+)", blk).group(1)
        if not re.search(r"(?m)^    log:", blk):
            missing.append("%s:%s" % (os.path.basename(f), name))
print("\n".join(missing))
sys.exit(1 if missing else 0)
PY
then
    printf '  \033[32mPASS\033[0m 每条 rule 都有 log\n'
    PASS=$((PASS + 1))
else
    printf '  \033[31mFAIL\033[0m 有 rule 缺 log:\n'
    FAIL=$((FAIL + 1))
fi

echo
printf '== 结果：%d 通过 / %d 失败 ==\n' "$PASS" "$FAIL"
[[ $FAIL -eq 0 ]] || exit 1
