#!/usr/bin/env bash
# =============================================================================
#  tests/smoke_test.sh —— 多样本流程冒烟测试（不需要任何生信工具）
#
#  只验证"脚手架"是否正确：样本表校验、参数解析、路径派生、阶段跳过、
#  dry-run 不落标记、--stages 真的只跑指定阶段、--no-idr/--no-diffbind
#  真的把对应阶段摘掉。
#
#  真实数据必须上服务器跑，这里连 bowtie2 都不需要装。
#
#    bash tests/smoke_test.sh
# =============================================================================
set -uo pipefail

PROJECT_ROOT=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
PIPE="$PROJECT_ROOT/bin/atac-multi"
DEPLOY="$PROJECT_ROOT/deploy/deploy.sh"

T=$(mktemp -d "${TMPDIR:-/tmp}/atac-multi-smoke.XXXXXX")
trap 'rm -rf "$T"' EXIT

PASS=0; FAIL=0; FAILED_NAMES=()

ok()   { PASS=$((PASS+1)); printf '  \033[32mPASS\033[0m %s\n' "$1"; }
bad()  { FAIL=$((FAIL+1)); FAILED_NAMES+=("$1"); printf '  \033[31mFAIL\033[0m %s\n' "$1"; [[ -n "${2:-}" ]] && printf '       %s\n' "$2"; }

# expect <名称> <期望退出码> <命令...>
expect() {
  local name="$1" want="$2"; shift 2
  local out rc
  out=$("$@" 2>&1); rc=$?
  if [[ "$rc" == "$want" ]]; then ok "$name"; else bad "$name" "期望退出码 ${want}，实际 $rc
       $(printf '%s' "$out" | tail -3 | tr '\n' ' ')"; fi
  LAST_OUT="$out"
}

# 断言上一次 expect 的输出里包含 / 不包含某个字符串
expect_has() {
  local name="$1" pat="$2"
  if printf '%s' "$LAST_OUT" | grep -q -- "$pat"; then ok "$name"
  else bad "$name" "输出里没有 '$pat'"; fi
}
expect_lacks() {
  local name="$1" pat="$2"
  if printf '%s' "$LAST_OUT" | grep -q -- "$pat"; then bad "$name" "输出里不该出现 '$pat'"
  else ok "$name"; fi
}

# ---------------------------------------------------------------------------
# 合成数据：4 个样本 / 2 个分组 / 每组 2 个重复
#
# 变量不能叫 GROUPS —— bash 里 GROUPS 是只读内建数组（当前用户的组 ID），
# 赋值会静默失败，分组列就会变成 20/12/61/79 这种数字。
# ---------------------------------------------------------------------------
SAMPLES=(HCV_rep1 HCV_rep2 Mock_rep1 Mock_rep2)
GRPS=(HCV HCV Mock Mock)
REPS=(1 2 1 2)

mkdir -p "$T/raw"
for i in "${!SAMPLES[@]}"; do
  for r in 1 2; do printf '\037\213' > "$T/raw/${SAMPLES[$i]}_R${r}.fastq.gz"; done
done

SHEET="$T/samples.tsv"
{
  printf 'sample\tr1\tr2\tgroup\treplicate\n'
  for i in "${!SAMPLES[@]}"; do
    printf '%s\t%s\t%s\t%s\t%s\n' "${SAMPLES[$i]}" \
      "$T/raw/${SAMPLES[$i]}_R1.fastq.gz" "$T/raw/${SAMPLES[$i]}_R2.fastq.gz" \
      "${GRPS[$i]}" "${REPS[$i]}"
  done
} > "$SHEET"

BL="$T/hg38-blacklist.v2.bed"
MOTIFS="$T/known.motifs"
OUT="$T/results"

# 给 ⑨ 一个假黑名单，否则会走"原样拷贝"分支，测不到 intersect
printf 'chr1\t10000\t10100\n' > "$BL"
printf '>NFY\nAGCCAATCAG\n' > "$MOTIFS"

# 假 GTF：⑪ 的 TSS 富集需要它；没有 GTF 时该阶段会整体跳过，
# 测不到 computeMatrix
GTF="$T/genes.gtf"
printf 'chr1\tHAVANA\tgene\t1000\t2000\t.\t+\t.\tgene_id "G1"; gene_name "A"; gene_type "protein_coding";\n' > "$GTF"

echo "== 基本接口 =="
expect "--version"             0 "$PIPE" --version
expect_has "--version 有版本号" "atac-multi "
expect "--help"                0 "$PIPE" --help
expect_has "--help 讲样本表"    "样本表"
expect_has "--help 列出 --min-samples" "--min-samples"
expect "--list-stages"         0 "$PIPE" --list-stages
expect_has "列出了 consensus 阶段" "consensus"
expect_has "列出了差异 motif 阶段" "diffmotif"
expect_has "列出了产物目录"      "12_diffbind"
expect "无参数时报错"           1 "$PIPE"
expect "未知参数报错"           2 "$PIPE" --bogus
expect "未知阶段报错"           1 "$PIPE" -i "$SHEET" --stages foo

echo
echo "== 样本表校验 =="
expect "没有 -i 时报错"         1 "$PIPE" -o "$OUT"
expect_has "提示需要样本表"      "样本表"
expect "样本表不存在时报错"      1 "$PIPE" -i "$T/nope.tsv" -o "$OUT"

BAD1="$T/bad_no_group.tsv"
printf 'sample\tr1\tr2\treplicate\nA\t%s\t%s\t1\n' \
  "$T/raw/HCV_rep1_R1.fastq.gz" "$T/raw/HCV_rep1_R2.fastq.gz" > "$BAD1"
expect "缺 group 列时报错"       1 "$PIPE" -i "$BAD1" -o "$OUT"
expect_has "指出缺的是 group"    "group"

BAD2="$T/bad_dup.tsv"
{
  printf 'sample\tr1\tr2\tgroup\treplicate\n'
  for k in 1 2; do
    printf 'A\t%s\t%s\tHCV\t%s\n' \
      "$T/raw/HCV_rep1_R1.fastq.gz" "$T/raw/HCV_rep1_R2.fastq.gz" "$k"
  done
} > "$BAD2"
expect "样本重名时报错"          1 "$PIPE" -i "$BAD2" -o "$OUT"
expect_has "指出重名"            "重名"

BAD3="$T/bad_rep.tsv"
printf 'sample\tr1\tr2\tgroup\treplicate\nA\t%s\t%s\tHCV\tx\n' \
  "$T/raw/HCV_rep1_R1.fastq.gz" "$T/raw/HCV_rep1_R2.fastq.gz" > "$BAD3"
expect "replicate 非数字时报错"  1 "$PIPE" -i "$BAD3" -o "$OUT"
expect_has "指出 replicate"      "replicate"

echo
echo "== dry-run 全链路 =="
expect "dry-run 退出码 0" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --gtf "$GTF" --homer-motifs "$MOTIFS" --dry-run
expect_has "识别出 4 个样本"    "4 个样本"
expect_has "识别出 2 个分组"    "2 个分组"
expect_has "① FastQC"          "fastqc -t"
expect_has "② fastp"           "--detect_adapter_for_pe"
expect_has "③ bowtie2 局部比对" "--very-fast-local"
expect_has "③ 插入片段上限"     "-X 2000"
expect_has "④ 过滤表达式用 && 连接" 'rname != "chrM" && rname'
expect_has "④ 排除 chrM"       "chrM"
expect_has "⑤ Tn5 偏移"        "--ATACshift"
expect_has "⑥ 重排"            "srt2.bam"
expect_has "⑦ 分箱阈值 147"     "--nfr-max 147"
expect_has "⑧ MACS2 BAMPE"     "-f BAMPE"
expect_has "⑧ 不传 --shift"     "--nomodel"
expect_lacks "⑧ 没有 --extsize" "--extsize"
expect_has "⑨ 黑名单用 -v"      "intersect -v"
expect_has "⑩ FRiP 双算法"      "--bedtools"
expect_has "⑩ 全样本指纹图"     "plotFingerprint"
expect_has "⑪ CPM 归一"        "--normalizeUsing CPM"
expect_has "⑪ TSS 矩阵"        "computeMatrix"
expect_has "⑫ 注释 consensus"   "annotatePeaks.pl"
expect_has "⑫ 注释对象是 consensus.bed" "10_consensus/consensus.bed"
expect_has "⑬ motif 用 -mknown" "-mknown"
expect_has "⑬ motif 输入是 top peak" "consensus.top.narrowPeak"

echo
echo "== ★ 多样本专属阶段 =="
expect_has "★ multiinter 合并 peak" "bedtools multiinter"
expect_has "★ consensus.py"         "consensus.py"
expect_has "★ consensus 带 --min-samples" "--min-samples 1"
expect_has "★ IDR: HCV 组内对"       "IDR: HCV_rep1 vs HCV_rep2"
expect_has "★ IDR: Mock 组内对"      "IDR: Mock_rep1 vs Mock_rep2"
expect_lacks "★ IDR 不跨组配对"      "HCV_rep1 vs Mock_rep1"
expect_has "★ diffbind.R"           "diffbind.R"
expect_has "★ DiffBind 用固定 consensus 集" "--consensus"
expect_has "★ DiffBind 方法 DESeq2"  "--method DESeq2"
expect_has "★ 差异 motif 读 UP"      "UP.narrowPeak"
expect_has "★ 差异 motif 读 DOWN"    "DOWN.narrowPeak"
expect_has "★ multiBamSummary"      "multiBamSummary bins"
expect_has "★ plotPCA"              "plotPCA"
expect_has "★ plotCorrelation"      "plotCorrelation"
expect_has "★ 多样本报告"           "make_report_multi.py"
expect_has "★ 宽表 QC"              "multi_qc.py"

echo
echo "== dry-run 的副作用 =="
if compgen -G "$OUT/.status/*.done" >/dev/null; then
  bad "dry-run 不应落完成标记" "发现 $(ls "$OUT/.status" | tr '\n' ' ')"
else
  ok "dry-run 没有落完成标记"
fi
if [[ -d "$OUT/10_consensus" && -d "$OUT/12_diffbind" && -d "$OUT/16_pca" ]]; then
  ok "dry-run 建好了目录骨架（含 ★ 阶段）"
else
  bad "dry-run 没有建目录骨架"
fi
if compgen -G "$OUT/metrics/*.tsv" >/dev/null; then
  bad "dry-run 不应写指标文件"
else
  ok "dry-run 没有写指标文件"
fi

echo
echo "== --stages 只跑指定阶段 =="
expect "--stages consensus 退出码 0" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --stages consensus --dry-run
expect_has "包含 consensus"    "multiinter"
expect_lacks "不含 FastQC"     "fastqc -t"
expect_lacks "不含 IDR"        "idr --samples"
expect_lacks "不含 DiffBind"   "diffbind.R"

echo
echo "== 阶段开关 =="
expect "--no-idr 退出码 0" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --no-idr --dry-run
expect_has "--no-idr 说了跳过"  "IDR 阶段已移除"
expect_lacks "--no-idr 后没有 idr 命令" "idr --samples"

expect "--no-diffbind 退出码 0" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --no-diffbind --dry-run
expect_has "--no-diffbind 说了跳过" "diffbind / diffmotif 阶段已移除"
expect_lacks "--no-diffbind 后没有 diffbind.R" "diffbind.R"
expect_lacks "--no-diffbind 后没有差异 motif" "UP.narrowPeak"

echo
echo "== 参数覆盖 =="
expect "--fracs all,nfr,mono" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --fracs all,nfr,mono --dry-run
expect_has "有 nfr 路线"        "_nucleosome_free.bam"
expect_has "有 mono 路线"       "_mono_nucleosome.bam"
expect_has "NFR 的 peak"        "HCV_rep1.nfr_peaks.narrowPeak"

expect "--min-samples 2" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --min-samples 2 --dry-run
expect_has "阈值传到了脚本"     "--min-samples 2"

expect "--diff-fdr 0.01" 0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --diff-fdr 0.01 --diff-lfc 1.5 --dry-run
expect_has "FDR 传到 DiffBind"  "--fdr 0.01"
expect_has "log2FC 传到 DiffBind" "--lfc 1.5"

echo
echo "== 分组不足时的降级 =="
ONE="$T/one_group.tsv"
{
  printf 'sample\tr1\tr2\tgroup\treplicate\n'
  printf 'A\t%s\t%s\tOnlyGroup\t1\n' "$T/raw/HCV_rep1_R1.fastq.gz" "$T/raw/HCV_rep1_R2.fastq.gz"
} > "$ONE"
expect "单组样本表退出码 0" 0 "$PIPE" -i "$ONE" -o "$T/out1" \
       --blacklist "$BL" --dry-run
expect_has "提示分组不足"   "只有 1 个分组，跳过 DiffBind"
expect_has "提示无法做 IDR" "跳过 IDR"

echo
echo "== 阶段跳过 =="
mkdir -p "$OUT/.status" && : > "$OUT/.status/consensus.done"
expect "已完成阶段被跳过"      0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --stages consensus --dry-run
expect_has "日志里说了跳过"    "已完成，跳过"
expect "--force 强制重跑"      0 "$PIPE" -i "$SHEET" -o "$OUT" \
       --blacklist "$BL" --stages consensus --dry-run --force
expect_has "--force 后真的跑了" "multiinter"

echo
echo "== 真跑一个阶段（dry-run 覆盖不到的路径）=="
# --dry-run 在 load_sample_sheet 之前就 return 了，所以"变量在赋值之前被引用"
# 这类 bug（实测踩过：$LOGS unbound）只有真跑才暴露。这里用一个假 fastqc
# 真跑 qc 阶段 —— 只依赖 bash，不需要任何生信工具。
#
# 下面所有桩调用都带 TOOL_SEARCH_DISABLE=1 + EXTRA_PATH=/nonexistent：
# 流程会把 EXTRA_PATH（服务器上是 /bioapps/bin）**前置**到 PATH，还会去扫
# conda 环境目录，真 fastqc 因此会盖住桩、拿两个字节的假 FASTQ 去跑然后失败
# （实测服务器上就是这么挂的，本机没装 fastqc 反而看不出问题）。
# EXTRA_PATH 不能设成空串 —— 配置里用的是 ${EXTRA_PATH:=...}，空串会被重新赋默认值。
STUB="$T/stubbin"; mkdir -p "$STUB"
cat > "$STUB/fastqc" <<'EOS'
#!/usr/bin/env bash
out="."
while [ $# -gt 0 ]; do case "$1" in -o|--outdir) out="$2"; shift 2;; *) shift;; esac; done
mkdir -p "$out"
exit 0
EOS
chmod +x "$STUB/fastqc"

REALOUT="$T/realout"
expect "qc 阶段真跑退出码 0" 0 env PATH="$STUB:$PATH" TOOL_SEARCH_DISABLE=1 EXTRA_PATH=/nonexistent "$PIPE" \
       -i "$SHEET" -o "$REALOUT" --blacklist "$BL" --stages qc
expect_has "真跑时打印了样本表摘要" "4 个样本"
expect "落了 samples.used.tsv"  0 test -s "$REALOUT/00_logs/samples.used.tsv"
expect "写了 qc.done 标记"      0 test -f "$REALOUT/.status/qc.done"
expect "建了 01_fastqc 目录"    0 test -d "$REALOUT/01_fastqc"
# 已经跑完的阶段再跑一次应当跳过（断点续跑的核心行为）
# 注意：stdout 不是 TTY 时（脚本里就是这样），20_context.sh 会把整段输出
# 重定向进 00_logs/*.log，屏幕上是空的 —— 所以要断言日志文件的内容。
expect "重复跑会跳过" 0 env PATH="$STUB:$PATH" TOOL_SEARCH_DISABLE=1 EXTRA_PATH=/nonexistent "$PIPE" \
       -i "$SHEET" -o "$REALOUT" --blacklist "$BL" --stages qc
expect "日志里记了跳过" 0 bash -c "grep -q '已完成，跳过' \"$REALOUT\"/00_logs/*.log"

echo
echo "== 真跑 IDR 阶段（桩 idr，验证配对 / 汇总 / 指标）=="
# 服务器上很可能没装 idr（它是 pip 包，且常常没有外网），所以真跑一次成本高。
# 这里放一个桩：把第二个 peak 文件转成 IDR 的 12 列格式，第 11/12 列交替
# 0.01 / 0.60，正好一半通过阈值 —— 专门验证 stage_idr 的配对、汇总和指标写入。
cat > "$STUB/idr" <<'EOS'
#!/usr/bin/env bash
a=""; b=""; out=""
while [ $# -gt 0 ]; do
  case "$1" in
    --samples) a="$2"; b="$3"; shift 3 ;;
    --output-file) out="$2"; shift 2 ;;
    --input-file-type|--rank|--soft-idr-threshold|--log-output-file) shift 2 ;;
    *) shift ;;
  esac
done
awk 'BEGIN{OFS="\t"} {print $1,$2,$3,$4,$5,$6,$7,$8,$9,$10,(NR%2?0.01:0.60),(NR%2?0.01:0.60)}' "$b" > "$out"
EOS
chmod +x "$STUB/idr"

IDROUT="$T/idrout"
for s in "${SAMPLES[@]}"; do
  mkdir -p "$IDROUT/06_peaks/$s"
  awk -v s="$s" 'BEGIN{OFS="\t"; for (i = 1; i <= 200; i++)
        print "chr1", i * 1000, i * 1000 + 300, s "_p" i, i * 5, ".", i * 0.3, i * 0.01, -1, 150, -1}' \
    > "$IDROUT/06_peaks/$s/$s.all.filtered.narrowPeak"
done

expect "IDR 阶段真跑退出码 0" 0 env PATH="$STUB:$PATH" TOOL_SEARCH_DISABLE=1 EXTRA_PATH=/nonexistent "$PIPE" \
       -i "$SHEET" -o "$IDROUT" --blacklist "$BL" --stages idr
expect "写了一个配对的明细"  0 test -s "$IDROUT/11_idr/HCV/HCV_rep1_vs_HCV_rep2.idr_summary.tsv"
if [[ -e "$IDROUT/11_idr/HCV/HCV_rep1_vs_Mock_rep1.idr_summary.tsv" ]]; then
  bad "IDR 不跨组配对（文件确实生成了）"
else
  ok "IDR 不跨组配对"
fi
npair=$(awk 'NR>1' "$IDROUT/11_idr/idr_summary.tsv" 2>/dev/null | wc -l | tr -d ' ')
if [[ "$npair" == "2" ]]; then ok "汇总表正好 2 个配对（每组 1 对）"
else bad "汇总表应有 2 个配对" "实际 ${npair}"; fi
# 指标按"配对"和"分组"分别落文件：21_idr.<pair>.tsv / 21_idr.<group>.tsv
# 用 awk 精确匹配字段名：grep 会把 group_mean_reproducible_fraction 也算进来
nfrac=$(awk -F'\t' '$2=="reproducible_fraction"{n++} END{print n+0}' "$IDROUT"/metrics/21_idr.*.tsv 2>/dev/null)
if [[ "$nfrac" == "2" ]]; then ok "每个配对都写了 reproducible_fraction"
else bad "应写 2 条 reproducible_fraction" "实际 ${nfrac}"; fi
# 桩里一半通过阈值 → 0.5，顺手验证分母用的是 min(peaks_a, peaks_b) 而不是总数
frac=$(awk -F'\t' '$2=="reproducible_fraction"{print $3}' "$IDROUT"/metrics/21_idr.HCV_rep1_vs_HCV_rep2.tsv 2>/dev/null)
if [[ "$frac" == "0.5000" ]]; then ok "可复现比例算对（200 里 100 通过 → 0.5）"
else bad "可复现比例应为 0.5000" "实际 ${frac:-空}"; fi
ngrp=$(awk -F'\t' '$2=="group_mean_reproducible_fraction"{n++} END{print n+0}' "$IDROUT"/metrics/21_idr.*.tsv 2>/dev/null)
if [[ "$ngrp" == "2" ]]; then ok "每个分组都写了平均可复现比例"
else bad "应写 2 条分组均值" "实际 ${ngrp}"; fi

echo
echo "== deploy =="
expect "deploy --help"          0 bash "$DEPLOY" --help
expect_has "列出了 genome 目标" "genome"
expect "deploy doctor"          0 bash "$DEPLOY" doctor
expect_has "doctor 有汇总行"    "必需工具"
expect "deploy 未知目标报错"    1 bash "$DEPLOY" bogus

echo
printf '== 结果：%d 通过 / %d 失败 ==\n' "$PASS" "$FAIL"
if (( FAIL > 0 )); then
  printf '失败项：%s\n' "${FAILED_NAMES[*]}"
  exit 1
fi
