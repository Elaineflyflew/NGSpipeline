################################################################################
# 10_report.smk —— ★ 指标汇总 + 自包含 HTML 报告 + MultiQC
#
# 报告的重心不是"跑完了吗"，而是"这批数据能不能做差异分析、结论可不可信"。
# 所以 summary.tsv 里每条指标都带阈值和 PASS/WARN 判定，报告只引用判定结果，
# 不再重复写判断逻辑。
################################################################################

def report_deps():
    """汇总/报告依赖的全部上游产物。

    为什么不用 glob 去扫 metrics/*.tsv：DAG 是在**开跑前**构建的，第一次运行时
    metrics 目录还是空的，glob 会返回空列表 —— 于是 collect_metrics 没有任何
    上游依赖，被排到最前面跑，出来的 summary.tsv 是空的。
    所以这里显式列出真正产出指标的规则产物，保证顺序正确。
    """
    deps = []
    # ⑦ ⑤ ④ ③ ② ① 的指标由这条链保证（fragsize 图需要 srt2 → 一路向上）
    deps += [res(D_FRAG, s, "%s.fragsize_dist.png" % s) for s in SAMPLES]
    # ⑧⑨⑩：peak 数与 FRiP
    deps += [res(D_PEAK, s, "%s.%s.filtered.narrowPeak" % (s, f))
             for s in SAMPLES for f in FRACTIONS]
    deps += [res(D_FRIP, s, "%s.frip.tsv" % f) for s in SAMPLES for f in FRACTIONS]
    deps += [res(D_FRIP, "all_samples.plotFingerprint.png")]
    # ⑪ bigWig + TSS
    deps += [res(D_TSS, s, "%s.tss_score.tsv" % s) for s in SAMPLES]
    deps += [res(D_TSS, "all_samples.tss_profile.pdf")]
    # ⑫⑬ 注释与 motif（HOMER 没装时这两段不进 DAG）
    if annot_targets():
        deps += [res(D_ANN, "all", "annotation_distribution.tsv"),
                 res(D_MOTIF, "consensus", "top_motifs.tsv")]
    # ★ 多样本专属
    if consensus_targets():
        deps.append(res(D_CONS, "consensus.bed"))
    if idr_targets():
        deps.append(res(D_IDR, "idr_summary.tsv"))
    if diffbind_targets():
        deps.append(res(D_DIFFBIND))
    if diffmotif_targets():
        deps.append(res(D_DIFFMOTIF))
    # ★ PCA
    deps += [res(D_PCA, "pca.png"), res(D_PCA, "correlation_pearson.png"),
             res(D_PCA, "correlation_summary.tsv")]
    return deps


rule collect_metrics:
    """★ metrics/*.tsv（长表，每行一个指标）→ summary.tsv（带 PASS/WARN）。"""
    input:
        deps = report_deps(),
    output:
        tsv = res(D_REPORT, "summary.tsv"),
    params:
        metrics_dir = res(D_METRIC),
        scripts = SCRIPTS,
    log:
        logf("collect_metrics", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 2000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/collect_metrics.py \
            --metrics {params.metrics_dir} --out {output.tsv} 2> {log}
        """


rule multi_qc:
    """★ metrics/*.tsv → multi_qc.tsv（宽表，行=样本，列=关键指标）。

    这张表是多样本流程的核心价值之一：所有样本的 10 个关键指标并排放，
    哪一个是离群的，一眼就能看出来。
    """
    input:
        deps = report_deps(),
    output:
        tsv = res(D_REPORT, "multi_qc.tsv"),
    params:
        metrics_dir = res(D_METRIC),
        samples = ",".join(SAMPLES),
        scripts = SCRIPTS,
    log:
        logf("multi_qc", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 2000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/multi_qc.py \
            --metrics {params.metrics_dir} --samples {params.samples} \
            --out {output.tsv} 2> {log}
        """


rule report:
    """★ 自包含 HTML 报告（图 base64 内嵌，单个文件可以发给别人）。

    八节：自动结论 / 样本概览 / 上游 QC 图 / consensus / IDR / DiffBind+火山图 /
    差异 motif / 产物清单。
    """
    input:
        summary = res(D_REPORT, "summary.tsv"),
        qc = res(D_REPORT, "multi_qc.tsv"),
        figures = report_deps(),
    output:
        html = res(D_REPORT, "report.html"),
    params:
        results = RES,
        outdir = res(D_REPORT),
        samples = ",".join(SAMPLES),
        groups = ",".join(GROUP_OF[s] for s in SAMPLES),
        scripts = SCRIPTS,
    log:
        logf("report", tag="all_samples")
    benchmark:
        bench("report", "all_samples")
    threads: 1
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/make_report_multi.py \
            --results {params.results} --outdir {params.outdir} \
            --samples {params.samples} --groups {params.groups} 2> {log}
        """


rule multiqc:
    """MultiQC 聚合 fastqc / fastp / samtools 的原始日志。

    和 report.html 是互补关系：report.html 回答"结论可不可信"，
    MultiQC 回答"每一步的原始日志长什么样"。
    """
    input:
        figures = report_deps(),
        summary = res(D_REPORT, "summary.tsv"),
    output:
        html = res(D_REPORT, "multiqc_report.html"),
    params:
        outdir = res(D_REPORT),
        src = RES,
    log:
        logf("multiqc", tag="all_samples")
    threads: tcap(4)
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        multiqc -f -o {params.outdir} -n multiqc_report.html {params.src} 2> {log}
        """
