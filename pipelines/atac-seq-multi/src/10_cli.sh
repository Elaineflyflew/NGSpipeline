#!/usr/bin/env bash
# =============================================================================
#  src/10_cli.sh —— 命令行接口
#
#  与单样本流程的最大差别：输入不再是 -1/-2，而是一张 sample sheet（-i）。
#  其余参数一一对应，方便在两条流程之间迁移。
# =============================================================================

# 全局状态（由 parse_cli 填充）
STAGES=""
FORCE=0; DRY_RUN=0; CHECK_ONLY=0; KEEP_TMP=0; LIST_STAGES=0
CONFIG_FILE=""
IDR_ENABLE_FLAG=""
DIFF_ENABLE_FLAG=""

usage() {
cat <<EOF
${PROG} ${VERSION} —— ATAC-seq 多样本 / 多组别差异分析流水线

用法
  ${PROG} -i samples.tsv [选项]

输入
  -i, --sheet FILE       样本表（TSV/CSV，带表头），必需
  -o, --outdir DIR       输出目录（默认: ${OUTDIR}）
  -t, --threads N        线程数（默认: ${THREADS}）

  样本表格式（制表符或逗号分隔，必须有表头）：
    sample          r1                      r2                      group   replicate
    HCV_rep1        /data/HCV_rep1_R1.fq.gz /data/HCV_rep1_R2.fq.gz HCV     1
    HCV_rep2        /data/HCV_rep2_R1.fq.gz /data/HCV_rep2_R2.fq.gz HCV     2
    Mock_rep1       /data/Mock_rep1_R1.fq.gz /data/Mock_rep1_R2.fq.gz Mock   1
    Mock_rep2       /data/Mock_rep2_R1.fq.gz /data/Mock_rep2_R2.fq.gz Mock   2

  可选列 control：MACS2 的 -c 对照 BAM（ATAC 一般不用，留空即可）

参考数据（默认都指向项目内 reference/，deploy 之后不用改）
  -g, --genome FILE      基因组 fasta（默认: reference/genome/ 下自动探测）
      --bt2 PREFIX       bowtie2 索引前缀（默认: reference/genome/bt2/ 下自动探测）
      --gtf FILE         基因注释 GTF
      --blacklist FILE   ENCODE 黑名单 BED
      --homer-genome STR HOMER 基因组名（默认 ${HOMER_GENOME}）
      --homer-motifs FILE HOMER known.motifs

阈值
      --mapq N           比对质量下限（默认 ${MIN_MAPQ}）
      --nfr-max N        NFR 上界 bp（默认 ${TLEN_NFR_MAX}）
      --mono-max N       单核小体上界 bp（默认 ${TLEN_MONO_MAX}）
      --qvalue X         MACS2 q 值（默认 ${MACS2_QVALUE}）
      --fracs LIST       peak 路线，逗号分隔（默认 ${FRACS// /,}；可选 all,nfr,mono）
      --topn N           motif 用的 top peak 数（默认 ${MOTIF_TOPN}）

多样本分析
      --min-samples N    consensus peak 要求至少几个样本共享（默认 ${MIN_SAMPLES}）
      --idr-threshold X  IDR 阈值（默认 ${IDR_THRESHOLD}）
      --no-idr           跳过 IDR
      --diff-fdr X       DiffBind FDR 阈值（默认 ${DIFF_FDR}）
      --diff-lfc X       DiffBind |log2FC| 阈值（默认 ${DIFF_LFC}）
      --diff-method M    DESeq2 或 edgeR（默认 ${DIFF_METHOD}）
      --no-diffbind      跳过 DiffBind（只做上游 + consensus + motif）
      --diff-motif-topn N UP/DOWN 各取多少 peak 跑 motif（默认 ${DIFF_MOTIF_TOPN}，0=全用）

流程控制
      --stages LIST      见 --list-stages
      --list-stages      打印所有阶段及产物后退出
      --force            忽略完成标记，强制重跑
      --check            只检查工具和参考数据，不跑数据
      --dry-run          只打印命令，不执行
      --keep-tmp         保留 results/.tmp
  -C, --config FILE      额外加载一个配置文件
  -h, --help             显示本帮助
      --version          显示版本

示例
  # 先看样本表有没有问题
  ${PROG} -i samples.tsv --check

  # 一条命令跑完全流程
  ${PROG} -i samples.tsv -t 20

  # 只重跑差异分析
  ${PROG} -i samples.tsv --stages diffbind,diffmotif,report --force
EOF
}

list_stages() {
cat <<'EOF'
阶段      步骤   内容 → 产物
qc        ①      FastQC 原始质检（每样本）→ 01_fastqc/<sample>/*.html
trim      ②      fastp 修剪 + 复检 → 02_fastp/<sample>/*
align     ③      bowtie2 比对 → 03_map/<sample>/*.bam
bam       ④⑤⑥   过滤 + Tn5 偏移 + 重排 → 04_bam/<sample>/*.srt2.bam
frag      ⑦      TLEN 分档 + 片段分布图 → 05_fragbin/<sample>/*
peaks     ⑧⑨    MACS2（默认只 all 路线）+ 去黑名单 → 06_peaks/<sample>/*
frip      ⑩      FRiP 双算法 + plotFingerprint → 07_frip/<sample>/*
coverage  ⑪      bigWig + TSS 富集 → 08_bigwig/, 09_tss/
consensus ★      合并所有样本 peak → 10_consensus/consensus.bed + membership.tsv
idr       ★      组内重复两两 IDR → 11_idr/<group>/*.idr.txt + idr_summary.tsv
diffbind  ★      DiffBind（DESeq2/edgeR）→ 12_diffbind/*.report.tsv + volcano.png
annot     ⑫      consensus peak 注释 → 13_annot/*
motif     ⑬      consensus peak motif → 14_motif/*
diffmotif ★      UP / DOWN peak 分别跑 motif → 15_diffmotif/<contrast>/{UP,DOWN}/*
pca       ★      PCA + 样本相关性 → 16_pca/*.png
report    ★      QC 汇总 + 差异结论 + HTML → 99_report/*
EOF
}

parse_cli() {
  # --opt=val → --opt val（bash 3.2 兼容）
  if [[ $# -gt 0 ]]; then
    local -a _new=()
    local _a
    for _a in "$@"; do
      if [[ "$_a" == --*=* ]]; then _new+=("${_a%%=*}" "${_a#*=}"); else _new+=("$_a"); fi
    done
    set -- "${_new[@]}"
  fi

  while [[ $# -gt 0 ]]; do
    case "$1" in
      -i|--sheet|--samples) SAMPLE_SHEET="$2"; shift 2 ;;
      -o|--outdir)      OUTDIR="$2"; shift 2 ;;
      -t|--threads)     THREADS="$2"; shift 2 ;;
      -g|--genome)      GENOME="$2"; shift 2 ;;
      --bt2)            BT2="$2"; shift 2 ;;
      --gtf)            GTF="$2"; shift 2 ;;
      --blacklist)      BLACKLIST="$2"; shift 2 ;;
      --homer-genome)   HOMER_GENOME="$2"; shift 2 ;;
      --homer-motifs)   HOMER_MOTIFS="$2"; shift 2 ;;
      --mapq)           MIN_MAPQ="$2"; shift 2 ;;
      --nfr-max)        TLEN_NFR_MAX="$2"; shift 2 ;;
      --mono-max)       TLEN_MONO_MAX="$2"; shift 2 ;;
      --qvalue)         MACS2_QVALUE="$2"; shift 2 ;;
      --topn)           MOTIF_TOPN="$2"; shift 2 ;;
      --fracs)
        FRACS="${2//,/ }"
        shift 2 ;;
      --min-samples)    MIN_SAMPLES="$2"; shift 2 ;;
      --idr-threshold)  IDR_THRESHOLD="$2"; shift 2 ;;
      --no-idr)         IDR_ENABLE_FLAG=0; shift ;;
      --diff-fdr)       DIFF_FDR="$2"; shift 2 ;;
      --diff-lfc)       DIFF_LFC="$2"; shift 2 ;;
      --diff-method)    DIFF_METHOD="$2"; shift 2 ;;
      --no-diffbind)    DIFF_ENABLE_FLAG=0; shift ;;
      --diff-motif-topn) DIFF_MOTIF_TOPN="$2"; shift 2 ;;
      --stages)         STAGES="$2"; shift 2 ;;
      -C|--config)      CONFIG_FILE="$2"; shift 2 ;;
      --force)          FORCE=1; shift ;;
      --check)          CHECK_ONLY=1; shift ;;
      --dry-run)        DRY_RUN=1; shift ;;
      --keep-tmp)       KEEP_TMP=1; shift ;;
      --list-stages)    LIST_STAGES=1; shift ;;
      -h|--help)        usage; exit 0 ;;
      --version)        printf '%s %s\n' "$PROG" "$VERSION"; exit 0 ;;
      *) printf '未知参数: %s\n\n' "$1" >&2; usage >&2; exit 2 ;;
    esac
  done
}
