################################################################################
# 00_common.smk —— 全局变量、样本表解析、目录约定、最终目标
#
# 约定：所有下游规则只引用这里定义的名字，不各自拼路径。
#       这样换 outdir、加一个 peak 路线、加一个对比，都只改这一处。
################################################################################

import os

OUT = config["outdir"]

D_QC      = f"{OUT}/qc"
D_TRIM    = f"{OUT}/trimmed"
D_BAM     = f"{OUT}/bam"
D_SHIFT   = f"{D_BAM}/shift"
D_FRAG    = f"{D_BAM}/frag"
D_BW      = f"{OUT}/bigwig"
D_PEAK    = f"{OUT}/peaks"
D_CONS    = f"{OUT}/consensus"
D_DIFF    = f"{OUT}/diffbind"
D_DESEQ   = f"{OUT}/deseq2"
D_MOTIF   = f"{OUT}/motif"
D_FP      = f"{OUT}/tobias"
D_METRIC  = f"{OUT}/metrics"
D_REPORT  = f"{OUT}/report"
D_MQC     = f"{OUT}/multiqc"
D_LOG     = "logs"

THREADS   = int(config.get("threads", 8))

# ---------------------------------------------------------------------------
# 非主染色体过滤（filter_bam 与 clean_narrow 共用同一份口径）
#   drop_contigs          : 精确名，如 chrM
#   drop_contig_patterns  : 正则，如 "_alt$" / "_random$" / "^chrUn_"
# hg19 的非主染色体少且名字固定（chrUn_gl0002xx），写死名字够用；
# hg38 有 455 个 contig（261 个 _alt、42 个 _random、127 个 chrUn_），
# 只能靠正则，否则 peak 会落在 alt/random 片段上，FRiP 和差异结果都难解释。
# ---------------------------------------------------------------------------
DROP_CONTIGS = [str(c) for c in config["filter"].get("drop_contigs", [])]
DROP_PATTERNS = [str(p) for p in config["filter"].get("drop_contig_patterns", [])]

# samtools view -e 的表达式：字符串比较用 !=，正则用 !~，逻辑与必须写 &&
# （写成 "and" 会在 htslib 解析阶段直接报错，见 02_align.smk 的注释）
def drop_expr():
    terms = ['rname != "%s"' % c for c in DROP_CONTIGS]
    terms += ['rname !~ "%s"' % p for p in DROP_PATTERNS]
    return " && ".join(terms) if terms else "1"


DROP_EXPR = drop_expr()

# 单一 conda 环境（4 样本规模没必要拆多环境；--use-conda 可选）
CONDA_ENV = os.path.join(PROJECT_ROOT, "envs", "atac.yaml")

# ---------------------------------------------------------------------------
# pyBigWig 解释器探测
#   整个流程只有两个脚本需要 pyBigWig：
#     tss_enrichment.py（读 bigWig 算 TSS 富集）
#     bedgraph_to_bw.py（把 genomecov 的 bedGraph 写成 bigWig）
#   其余脚本只用标准库 + subprocess 调外部工具，对解释器没有要求。
#
#   服务器上 /usr/bin/python3 没有 pyBigWig，装了它的是 deeptools / tobias 的
#   conda 环境。让用户去 pip install 会撞 PEP668（externally-managed-environment），
#   而且把包装进系统 python 也不是好习惯。所以这里在解析阶段探测一次，
#   找到有 pyBigWig 的解释器就用它跑这两个脚本，找不到才回退 python3
#   （此时规则会明确失败在 import，而不是静默算出 0）。
#
#   候选刻意只列少数几个（每个候选要起一次解释器 import，太宽会拖慢每次解析）。
#   要指定就用 config 的 pybigwig_python。
# ---------------------------------------------------------------------------
def _find_pybigwig_python():
    import glob
    import shutil as _sh
    import subprocess as _sp
    import sys as _sys

    cands = []
    if config.get("pybigwig_python"):
        cands.append(str(config["pybigwig_python"]))
    if _sys.executable:
        cands.append(_sys.executable)
    cands.append("python3")
    cands += [
        "/home/biotools/miniforge3/envs/deeptools/bin/python3",
        "/home/biotools/miniforge3/envs/tobias/bin/python3",
    ]
    # 再兜一层：其他 conda 环境（按名字排序取前几个，避免遍历几十个环境）
    cands += sorted(glob.glob("/home/biotools/miniforge3/envs/*/bin/python3"))[:6]

    seen = set()
    for p in cands:
        if not p:
            continue
        exe = p if os.path.isfile(p) else _sh.which(p)
        if not exe or exe in seen:
            continue
        seen.add(exe)
        try:
            r = _sp.run([exe, "-c", "import pyBigWig"],
                        stdout=_sp.DEVNULL, stderr=_sp.DEVNULL, timeout=20)
            if r.returncode == 0:
                return exe
        except Exception:
            continue
    return "python3"


PY_BIGWIG = _find_pybigwig_python()

# ---------------------------------------------------------------------------
# 样本表
#   config.yaml 的 samples 列表，或 sample_sheet 指向的 TSV（列名同）
#   校验是必须的：sample 名重复会让上游文件互相覆盖，组名写错会让
#   DiffBind 的 contrast 直接失败在 R 里、报错还很难读
# ---------------------------------------------------------------------------
def _read_sheet(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


SAMPLES_CFG = (
    _read_sheet(_resolve(config["sample_sheet"]))
    if config.get("sample_sheet")
    else config["samples"]
)

SAMPLES = [s["sample"] for s in SAMPLES_CFG]
SAMPLE_META = {s["sample"]: s for s in SAMPLES_CFG}
GROUPS = sorted({s["group"] for s in SAMPLES_CFG})

# 每个样本的原始 fastq
# =-= 相对路径按样本表所在目录解析 =-=
# 下载脚本生成的 samples.tsv 里 fq1/fq2 是 data/fastq/<sample>_R1.fastq.gz，
# 那是相对**样本表所在目录**（download_atac.sh 的 HERE）写的，不是相对项目根。
# 而 Snakemake 的 input 相对路径默认按项目根解析，直接用会找不到文件。
# 所以这里先按"样本表目录"把相对路径转成绝对路径，再交给规则。
def _fq_path(p, sheet_dir):
    p = str(p)
    if not p or os.path.isabs(p):
        return p
    return os.path.normpath(os.path.join(sheet_dir, p))

_SHEET_DIR = os.path.dirname(_resolve(config["sample_sheet"])) if config.get("sample_sheet") else PROJECT_ROOT
SAMPLE_FQ = {
    s["sample"]: (_fq_path(s["fq1"], _SHEET_DIR), _fq_path(s["fq2"], _SHEET_DIR))
    for s in SAMPLES_CFG
}

_dups = {s for s in SAMPLES if SAMPLES.count(s) > 1}
if _dups:
    raise ValueError("样本名重复：%s" % ",".join(sorted(_dups)))
if all(str(s.get("replicate", "")).isdigit() for s in SAMPLES_CFG) is False:
    raise ValueError("replicate 必须是正整数")

# ---------------------------------------------------------------------------
# 分组与对比（方向写死：<group1>_vs_<group2>，正值 = group1 更高）
# ---------------------------------------------------------------------------
G1 = config["diff"]["group1"]
G2 = config["diff"]["group2"]
for _g in (G1, G2):
    if _g not in GROUPS:
        raise ValueError(
            "diff.group1/group2 里的 %r 不在样本表的分组里（现有：%s）" % (_g, ",".join(GROUPS))
        )

CONTRAST = f"{G1}_vs_{G2}"
GROUP_SAMPLES = {g: [s for s in SAMPLES if SAMPLE_META[s]["group"] == g] for g in GROUPS}

# ---------------------------------------------------------------------------
# peak 路线：all = 全片段；nfr = <=147 bp；mono = 单核小体
# 每条路线的 BAM 是唯一的差别，其余参数完全一致 —— 这样三套 peak 才可比
# ---------------------------------------------------------------------------
PEAK_ROUTES = list(config["peak"].get("routes", ["all"]))
ROUTE_BAM = {
    "all":  f"{D_BAM}/{{sample}}.filt.bam",
    "nfr":  f"{D_FRAG}/{{sample}}.nfr.bam",
    "mono": f"{D_FRAG}/{{sample}}.mono.bam",
}
for _r in PEAK_ROUTES:
    if _r not in ROUTE_BAM:
        raise ValueError("peak.routes 只支持 all / nfr / mono，收到 %r" % _r)

# 裸峰（MACS3 原始输出）与清洗后（去黑名单/非主染色体）的峰
def raw_peak(route, sample):
    return f"{D_PEAK}/{route}/{sample}/{sample}_peaks.narrowPeak"


def clean_peak(route, sample):
    return f"{D_PEAK}/{route}/{sample}/{sample}.clean.narrowPeak"


def clean_bed(route, sample):
    return f"{D_PEAK}/{route}/{sample}/{sample}.clean.bed"


# 差异分析固定用 all 路线的峰：差异要回答"区域开不开放"，
# 用 NFR 峰会混进"核小体排布变化"造成的假差异
PEAK_ROUTE_DIFF = "all"

# ---------------------------------------------------------------------------
# 最终目标
# ---------------------------------------------------------------------------
def _targets():
    t = []
    for s in SAMPLES:
        t += [
            f"{D_QC}/fastqc_raw/{s}",
            f"{D_QC}/fastqc_clean/{s}",
            f"{D_BAM}/{s}.filt.bam",
            f"{D_SHIFT}/{s}.shift.bam",
            f"{D_FRAG}/{s}.nf.bam",
            f"{D_BW}/{s}.shift.bw",
            f"{D_QC}/bam/{s}.tsv",
            f"{D_QC}/pair/{s}.tsv",
            f"{D_QC}/tss/{s}.tsv",
            f"{D_QC}/fragment_class/{s}.tsv",
        ]
        for r in PEAK_ROUTES:
            t.append(clean_peak(r, s))
    t += [
        f"{D_QC}/tss_profile.png",
        f"{D_QC}/fingerprint.png",
        f"{D_QC}/pca.png",
        f"{D_QC}/correlation.png",
        f"{D_CONS}/consensus.bed",
        f"{D_CONS}/membership.tsv",
        f"{D_CONS}/consensus_summits.bed",
        f"{D_DIFF}/samples.csv",
        f"{D_DIFF}/{CONTRAST}.report.tsv",
        f"{D_DIFF}/{CONTRAST}.diff.tsv",
        f"{D_DESEQ}/{G1}_vs_{G2}.deseq2.tsv",
        f"{D_MOTIF}/consensus/knownResults.txt",
        f"{D_MOTIF}/{CONTRAST}/UP/knownResults.txt",
        f"{D_MOTIF}/{CONTRAST}/DOWN/knownResults.txt",
        f"{D_METRIC}/metrics.tsv",
        f"{D_REPORT}/report.html",
        f"{D_MQC}/multiqc_report.html",
    ]
    if config["motif"].get("ame"):
        t.append(f"{D_MOTIF}/consensus/ame.tsv")
    if config["idr"].get("enabled"):
        for g in GROUPS:
            t.append(f"{D_DIFF}/idr/{g}.idr.txt")
    if config["tobias"].get("enabled", False):
        # 单样本 footprint 必须进默认目标：
        #   1) 只有 condition 合并版时，BINDetect 看不到患者间变异，
        #      位点层面的 p 值容易被当成"患者重复层面的显著性"；
        #   2) 组内两个样本方向是否一致，是判断 footprint 结论可不可信的第一道检查，
        #      没有单样本结果就做不了。
        for s in SAMPLES:
            t.append(f"{D_FP}/sample/{s}_corrected.bw")
            t.append(f"{D_FP}/sample/{s}_footprints.bw")
        t.append(f"{D_FP}/bindetect/bindetect_results.txt")
        for tf in config["tobias"].get("tf_of_interest", []):
            t.append(f"{D_FP}/plots/{tf}_aggregate.pdf")
    return t
