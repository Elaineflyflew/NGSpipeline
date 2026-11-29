################################################################################
# 09_pca.smk —— ★ 样本 PCA 与相关性
#
# 这是多样本分析里最便宜、最有价值的一张图：
#   · 样本按分组聚在一起 → 分组效应 > 批次效应，DiffBind 的结论可信
#   · 样本按建库日期/批次聚 → 批次效应主导，差异 peak 里有一大半是假的
#   · 某个样本离所有点都很远 → 离群样本，考虑剔除后重跑 DiffBind
#
# 用 multiBamSummary 在 50 kb bin 上数 reads，再做 PCA 和 Pearson 相关。
# 不直接用 peak 区域：PCA 要看全局结构，用 peak 会人为放大差异。
################################################################################

rule bam_summary:
    """★ 全基因组 bin 计数矩阵（npz）。"""
    input:
        bams = lambda w: [res(D_BAM, s, "%s.srt2.bam" % s) for s in SAMPLES],
        bais = lambda w: [res(D_BAM, s, "%s.srt2.bam.bai" % s) for s in SAMPLES],
    output:
        npz = res(D_PCA, "bam_summary.npz"),
    params:
        labels = SAMPLES,
        bins = int(config.get("pca", {}).get("bin_size", 50000)),
    log:
        logf("bam_summary", tag="all_samples")
    benchmark:
        bench("bam_summary", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 16000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        multiBamSummary bins --bamfiles {input.bams} --labels {params.labels} \
            --binSize {params.bins} -p {threads} -out {output.npz} 2> {log}
        """


rule pca_plot:
    """★ PCA 散点图。样本少于 3 个时 PCA 退化成一条线，只出图不解读。"""
    input:
        npz = res(D_PCA, "bam_summary.npz"),
    output:
        png = res(D_PCA, "pca.png"),
    log:
        logf("pca_plot", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        plotPCA -in {input.npz} -o {output.png} \
            --plotTitle "PCA of bin counts" --transpose 2> {log}
        """


rule corr_plot:
    """★ Pearson 相关热图。"""
    input:
        npz = res(D_PCA, "bam_summary.npz"),
    output:
        png = res(D_PCA, "correlation_pearson.png"),
    log:
        logf("corr_plot", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        plotCorrelation -in {input.npz} --corMethod pearson --whatToPlot heatmap \
            --plotNumbers --plotTitle "Pearson correlation (bin counts)" \
            -o {output.png} 2> {log}
        """


rule corr_summary:
    """★ 组内 / 组间平均相关。

    报告里显示两个数：组内平均 r 和组间平均 r。组内 > 0.9 且明显高于组间，
    说明重复好、分组效应清晰；组内只有 0.7 而组间也是 0.7，那这批数据做
    差异分析基本只能拿到噪声。
    """
    input:
        npz = res(D_PCA, "bam_summary.npz"),
    output:
        tsv = res(D_PCA, "correlation_summary.tsv"),
        metrics = res(D_METRIC, "26_pca.tsv"),
    params:
        groups = ",".join(GROUP_OF[s] for s in SAMPLES),
        samples = ",".join(SAMPLES),
        scripts = SCRIPTS,
    log:
        logf("corr_summary", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/corr_summary.py \
            --npz {input.npz} --out {output.tsv} \
            --groups {params.groups} --samples {params.samples} 2> {log}

        within=$(awk -F'\\t' '$1=="mean_within_group_corr"{{print $2}}' {output.tsv})
        between=$(awk -F'\\t' '$1=="mean_between_group_corr"{{print $2}}' {output.tsv})
        minin=$(awk -F'\\t' '$1=="min_within_group_corr"{{print $2}}' {output.tsv})

        {{
          printf '26_pca\\tmean_within_group_corr\\t%s\\tr\\t>0.9\\n'  "${{within:-NA}}"
          printf '26_pca\\tmean_between_group_corr\\t%s\\tr\\t\\n'     "${{between:-NA}}"
          printf '26_pca\\tmin_within_group_corr\\t%s\\tr\\t>0.85\\n'  "${{minin:-NA}}"
        }} > {output.metrics}
        """
