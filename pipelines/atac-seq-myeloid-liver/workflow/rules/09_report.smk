################################################################################
# 09_report.smk —— 统一 metrics 表 + 单文件 HTML 报告 + MultiQC
#
# 报告的意义：4 个样本、n=2 vs 2 的课题，最容易出的问题不是"跑不出结果"，
# 而是"跑出了不该信的结果"。所以报告只做一件事：把每个关键指标的
# 值、阈值、判定放在一起，让人一眼看出哪一层还不能往下走。
################################################################################

rule metrics:
    """统一 metrics 表。

    =-= 必须依赖 BINDetect 的结果 =-=
    以前这里没有把 bindetect_results.txt 列进 input，于是 metrics 可以在 footprint
    还没跑完时先生成，报告里 footprint 一栏写成"未运行/0"。加依赖之后顺序由 DAG
    保证：要么拿到真实结果，要么整条链停在 BINDetect。
    """
    input:
        qc = lambda w: expand(f"{D_QC}/bam/{{s}}.tsv", s=SAMPLES),
        pair = lambda w: expand(f"{D_QC}/pair/{{s}}.tsv", s=SAMPLES),
        tss = lambda w: expand(f"{D_QC}/tss/{{s}}.tsv", s=SAMPLES),
        frag = lambda w: expand(f"{D_QC}/fragment_class/{{s}}.tsv", s=SAMPLES),
        consensus = f"{D_CONS}/consensus_stats.tsv",
        diff = f"{D_DIFF}/{CONTRAST}.stats.tsv",
        fp = (
            [f"{D_FP}/bindetect/bindetect_results.txt"]
            if config["tobias"].get("enabled", False)
            else []
        ),
    output:
        tsv = f"{D_METRIC}/metrics.tsv",
    params:
        outdir = OUT,
        # =-= 把样本清单传给 collector =-=
        # 之前 collector 只能扫目录，于是"应该有几个样本"这件事没人校验：
        # 少一个 tsv 就安静地少一行，报告仍然是 PASS。
        samples = ",".join(SAMPLES),
        min_frip = config["report"]["min_frip"],
        min_tss = config["report"]["min_tss"],
        max_chrm = config["report"]["max_chrM"],
        max_dup = config["report"]["max_dup"],
        min_peaks = config["report"]["min_peaks"],
        min_nfr = config["report"]["min_nfr_fraction"],
        min_pp = config["report"]["min_proper_pair"],
        min_pair_complete = config["report"]["min_pair_complete"],
    log:
        f"{D_LOG}/metrics.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_METRIC}
        python3 workflow/scripts/collect_metrics.py \
            --outdir {params.outdir} --out {output.tsv} \
            --samples "{params.samples}" \
            --min-frip {params.min_frip} --min-tss {params.min_tss} \
            --max-chrm {params.max_chrm} --max-dup {params.max_dup} \
            --min-peaks {params.min_peaks} \
            --min-nfr-fraction {params.min_nfr} \
            --min-proper-pair {params.min_pp} \
            --min-pair-complete {params.min_pair_complete} > {log} 2>&1
        """


rule report:
    input:
        metrics = f"{D_METRIC}/metrics.tsv",
        # 报告要显示归一化方案，就必须等它生成 —— 靠"文件存在就显示"会在
        # 首次运行时静默缺这一段（DAG 并不知道报告依赖它）。
        method = f"{D_DIFF}/diffbind_method.txt",
        fig = lambda w: [
            f"{D_QC}/fragment_size.png",
            f"{D_QC}/tss_profile.png",
            f"{D_QC}/fingerprint.png",
            f"{D_QC}/pca.png",
            f"{D_QC}/correlation.png",
            f"{D_DIFF}/{CONTRAST}.volcano.png",
        ],
    output:
        html = f"{D_REPORT}/report.html",
    params:
        project = config["project"],
        genome = config["genome"],
        samples = ",".join(SAMPLES),
        contrast = CONTRAST,
    log:
        f"{D_LOG}/report.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_REPORT}
        python3 workflow/scripts/report.py \
            --metrics {input.metrics} --out {output.html} \
            --project "{params.project}" --genome {params.genome} \
            --samples "{params.samples}" --contrast {params.contrast} > {log} 2>&1
        """


rule multiqc:
    """把 fastp / FastQC / deepTools 的结果并到一页，方便和组里其他人对数据。"""
    input:
        qc = lambda w: expand(f"{D_QC}/{{d}}/{{s}}", d=["fastqc_raw", "fastqc_clean"], s=SAMPLES),
    output:
        html = f"{D_MQC}/multiqc_report.html",
    params:
        outdir = D_MQC,
        src = f"{D_QC} {D_TRIM}",
    log:
        f"{D_LOG}/multiqc.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        multiqc -o {params.outdir} --force --filename multiqc_report.html \
            {D_QC} {D_TRIM} > {log} 2>&1
        """
