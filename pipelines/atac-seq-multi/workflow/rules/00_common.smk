################################################################################
# 00_common.smk —— 全局常量、样本表、路径派生、小工具
#
# 和单样本流程的最大区别：样本不是 config 里手写的 dict，而是一张 **sample
# sheet**（TSV/CSV，列 sample/r1/r2/group/replicate）。原因：
#   · 多样本流程的样本数会变，写死在 yaml 里每次都要改结构
#   · group 是 DiffBind 的 Condition、IDR 的配对依据，必须和 r1/r2 放在一起
#   · bash 流程和 Snakemake 流程共用同一张表、同一套校验（src/py/sample_sheet.py）
#
# 这里直接 import 那个解析器，不重写一遍解析逻辑 —— 两套流程对同一张表的
# 理解必须完全一致，否则"bash 能跑、snakemake 报错"这种问题查起来很费时间。
################################################################################

import os
import sys
from shutil import which

sys.path.insert(0, os.path.join(PROJECT_ROOT, "src", "py"))

import sample_sheet as _sheet

# ---------------------------------------------------------------------------
# 样本表
# ---------------------------------------------------------------------------
SHEET = config["sample_sheet"]
if not os.path.isabs(SHEET):
    SHEET = os.path.join(PROJECT_ROOT, SHEET)

if not os.path.exists(SHEET):
    raise FileNotFoundError(
        "找不到样本表：%s\n"
        "照 config/samples.example.tsv 的格式写一份，然后把 config/config.yaml\n"
        "里的 sample_sheet 指过去（或用 --config sample_sheet=/abs/path.tsv）。" % SHEET
    )

_rows, _cols = _sheet.load(SHEET)
_errors, _warnings = _sheet.validate(
    _rows, _cols, check_files=bool(config.get("check_input_files", True))
)

if _errors:
    raise ValueError(
        "\n".join(["样本表校验未通过（%s）：" % SHEET]
                  + ["  · %s" % e for e in _errors])
        + "\n\n改好再跑。只是想先看 DAG 的话：--config check_input_files=false"
    )

for _w in _warnings:
    print("[sample sheet] 警告: %s" % _w, file=sys.stderr)

SAMPLES = [r["sample"] for r in _rows]
R1_OF = {r["sample"]: r["r1"] for r in _rows}
R2_OF = {r["sample"]: r["r2"] for r in _rows}
GROUP_OF = {r["sample"]: r["group"] for r in _rows}
REP_OF = {r["sample"]: r["replicate"] for r in _rows}

# 分组按表里首次出现的顺序，不排序 —— 报告里的对比顺序要和人工阅读顺序一致
GROUPS = []
for _r in _rows:
    if _r["group"] not in GROUPS:
        GROUPS.append(_r["group"])
GROUP_MEMBERS = {g: [s for s in SAMPLES if GROUP_OF[s] == g] for g in GROUPS}

if not SAMPLES:
    raise ValueError("样本表里没有任何数据行：%s" % SHEET)

# ---------------------------------------------------------------------------
# 参考路径的兜底
#
# organism yaml 少写一个键时，直接引用会抛 NameError，报错信息只有
# "name 'blacklist_bed' is not defined"，看不出是配置文件的问题。
# 先补成空串，让 Snakefile 里的 _check_refs() 统一报"参考文件缺失"。
# ---------------------------------------------------------------------------
for _key in ("bowtie2_index", "genome_fasta", "genes_gtf", "blacklist_bed",
             "homer_known_motifs", "ignoreForNormalization"):
    if _key not in globals():
        globals()[_key] = ""
if "homer_genome" not in globals():
    globals()["homer_genome"] = "hg38"

# ---------------------------------------------------------------------------
# 分析参数
# ---------------------------------------------------------------------------
FRACTIONS = list(config.get("fracs", ["all"]))
THREADS = int(config.get("threads", 8))
MAPQ = int(config.get("mapq", 20))

# ---------------------------------------------------------------------------
# 目录骨架：编号和 bash 流程（src/20_context.sh）逐一对齐，
# 这样两套实现的 results/ 可以用同一份报告脚本、同一套排查习惯。
# ---------------------------------------------------------------------------
RES = "results"
LOGS = "logs"
BENCH = os.path.join(RES, ".benchmark")

D_INPUT     = "00_input"
D_QC        = "01_fastqc"
D_TRIM      = "02_fastp"
D_ALN       = "03_map"
D_BAM       = "04_bam"
D_FRAG      = "05_fragbin"
D_PEAK      = "06_peaks"
D_FRIP      = "07_frip"
D_COV       = "08_bigwig"
D_TSS       = "09_tss"
D_CONS      = "10_consensus"
D_IDR       = "11_idr"
D_DIFFBIND  = "12_diffbind"
D_ANN       = "13_annot"
D_MOTIF     = "14_motif"
D_DIFFMOTIF = "15_diffmotif"
D_PCA       = "16_pca"
D_METRIC    = "metrics"
D_REPORT    = "99_report"

SCRIPTS = os.path.join(PROJECT_ROOT, "src", "py")


def res(*parts):
    return os.path.join(RES, *parts)


def bench(rule, tag="all"):
    return os.path.join(BENCH, "%s.%s.txt" % (rule, tag))


def logf(name, tag="{sample}"):
    """log 必须和 output 带同一组通配符，否则两个 job 会写同一个日志。"""
    return os.path.join(LOGS, tag + "." + name + ".log")


def tcap(n):
    """单 rule 线程封顶：全局 threads 是上限，各 rule 按自身特性再压。"""
    return max(1, min(int(n), THREADS))


def contig_filter():
    """把 drop_contigs 翻成 samtools -e 表达式，支持 * 通配。"""
    parts = []
    for c in config.get("drop_contigs", []):
        c = str(c).strip()
        if not c:
            continue
        if "*" in c:
            parts.append('rname !~ "%s"' % c.replace(".", r"\.").replace("*", ".*"))
        else:
            parts.append('rname != "%s"' % c)
    return " && ".join(parts) if parts else "true"


def frac_bam(sample, frac):
    """⑦ 的三份 BAM 分别喂给 ⑧ 的三条 peak calling 路线。"""
    return {
        "all":  res(D_BAM, sample, "%s.srt2.bam" % sample),
        "nfr":  res(D_BAM, sample, "%s_nucleosome_free.bam" % sample),
        "mono": res(D_BAM, sample, "%s_mono_nucleosome.bam" % sample),
    }[frac]


def frac_inputs(wildcards):
    bam = frac_bam(wildcards.sample, wildcards.frac)
    return {"bam": bam, "bai": bam + ".bai"}


def homer_available():
    return which("annotatePeaks.pl") is not None and which("findMotifsGenome.pl") is not None


################################################################################
# 阶段开关：哪些产物进 DAG
#
# 不是所有机器都装得上 R + DiffBind / HOMER / IDR。让缺工具的步骤在 DAG 构建
# 阶段就被摘掉，而不是跑到第 12 步才报 "command not found" —— 前面几小时白跑。
# 开关写在 config/config.yaml，和 bash 流程的 --no-idr / --no-diffbind 对应。
################################################################################
def consensus_targets():
    if not config.get("run_consensus", True):
        return []
    return [res(D_CONS, "consensus.bed"),
            res(D_CONS, "membership.tsv"),
            res(D_CONS, "consensus_stats.tsv")]


def idr_pairs():
    """组内重复两两配对，每组最多取前 max_reps 个。

    2 个重复 → 1 对；3 个 → 3 对；5 个 → 10 对，所以默认封顶 3。
    组内只有 1 个样本的组直接跳过（IDR 需要两个独立重复）。
    """
    if not config.get("run_idr", True):
        return []
    max_reps = int(config.get("idr", {}).get("max_reps", 3))
    pairs = []
    for g in GROUPS:
        members = GROUP_MEMBERS[g][:max_reps]
        for i in range(len(members)):
            for j in range(i + 1, len(members)):
                pairs.append((g, members[i], members[j]))
    return pairs


def idr_targets():
    return [res(D_IDR, g, "%s_vs_%s.idr_summary.tsv" % (a, b))
            for g, a, b in idr_pairs()]


def diffbind_targets():
    """DiffBind 的产物文件名由 R 侧决定（对比名来自 dba.show），构建 DAG 时
    无法预知具体是 <contrast>.report.tsv 还是别的 slug。所以这里以**目录**
    为产物粒度，一条 rule 跑完 R + 切 UP/DOWN + 火山图，和 bash 的
    stage_diffbind 一一对应。"""
    if not config.get("run_diffbind", True) or len(GROUPS) < 2:
        return []
    return [directory(res(D_DIFFBIND))]


def diffmotif_targets():
    if not config.get("run_diffbind", True) or len(GROUPS) < 2:
        return []
    return [directory(res(D_DIFFMOTIF))]


def annot_targets():
    if not homer_available():
        return []
    return [res(D_ANN, "all", "annotation_distribution.tsv"),
            res(D_MOTIF, "consensus", "knownResults.txt")]


def multiqc_targets():
    if not config.get("multiqc", True):
        return []
    return [res(D_REPORT, "multiqc_report.html")]


################################################################################
# 原始 FASTQ 统一命名
#
# FastQC 的输出名是从输入文件名推出来的。原始名带 "sub20M.SRR13849313_1" 这种
# 前缀，下游没法按确定的名字取产物。先软链成 <sample>_R1.fastq.gz，
# 后面所有 rule 就都能用确定的名字了。
#
# 多样本下这一步更重要：N 个样本的原始文件名各不相同，不统一命名，
# 每个 rule 都得从样本表里反查路径。
################################################################################
rule stage_input:
    output:
        r1 = res(D_INPUT, "{sample}_R1.fastq.gz"),
        r2 = res(D_INPUT, "{sample}_R2.fastq.gz"),
    params:
        src1 = lambda w: R1_OF[w.sample],
        src2 = lambda w: R2_OF[w.sample],
    log:
        logf("stage_input")
    run:
        for src, dst in ((params.src1, output.r1), (params.src2, output.r2)):
            if not os.path.exists(src):
                raise FileNotFoundError("输入不存在: %s" % src)
            if os.path.exists(dst):
                os.remove(dst)
            os.symlink(os.path.abspath(src), dst)
