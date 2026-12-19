################################################################################
# 06_diffbind.smk —— 差异可及性（主分析 DiffBind，正交验证 featureCounts+DESeq2）
#
# 为什么主分析用 DiffBind 而不是 featureCounts+DESeq2：
#   DiffBind 把"在固定区间上按 fragment 计数、按文库大小归一化、按负二项检验"
#   三件事绑在一起，且对 ATAC 的稀疏计数有专门的归一化选项（DBA_NORM_LIB 等）。
#   它不是"另一种统计"，真正的差异只来自四件事：区间定义、计数单位、归一化、
#   design。所以两者本质同源，跑两遍的价值在于互相验证，而不是互相替代。
#
# 为什么还要 featureCounts+DESeq2：
#   万一 DiffBind 的 consensus 计数有坐标偏差（比如 bed 0-based/1-based 搞错），
#   两套结果的 log2FC 会明显对不上 —— 这是最省事的自检。
################################################################################

rule diffbind_sheet:
    input:
        peaks = f"{D_CONS}/consensus_region.bed",
    output:
        csv = f"{D_DIFF}/samples.csv",
    params:
        rows = " ".join(
            "--row " + ",".join([s["sample"], s["group"], str(s["replicate"]),
                                 f"{D_BAM}/{s['sample']}.filt.bam",
                                 f"{D_CONS}/consensus_region.bed"])
            for s in SAMPLES_CFG
        ),
    log:
        f"{D_LOG}/diffbind_sheet.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_DIFF}
        python3 workflow/scripts/make_diffbind_sheet.py \
            --out {output.csv} \
            {params.rows}
        """


rule diffbind:
    """差异可及性主分析。

    计数区间用 consensus_region.bed（合并版），不是 consensus.bed（membership 版）：
    后者为了 membership 准确会切出大量几十 bp 的碎区段，碎区段上的 fragment
    计数方差极大，直接放大 log2FC 的噪声。两套区间覆盖的是同一批区域。
    """
    input:
        sheet = f"{D_DIFF}/samples.csv",
        consensus = f"{D_CONS}/consensus_region.bed",
    output:
        report = f"{D_DIFF}/{CONTRAST}.report.tsv",
        counts = f"{D_DIFF}/{CONTRAST}.norm_counts.tsv",
        volcano = f"{D_DIFF}/{CONTRAST}.volcano.png",
        pca = f"{D_DIFF}/{CONTRAST}.pca.png",
        method = f"{D_DIFF}/diffbind_method.txt",
    params:
        outdir = D_DIFF,
        prefix = CONTRAST,
        method = config["diff"]["method"],
        min_members = config["diff"]["min_members"],
        g1 = G1,
        g2 = G2,
    log:
        f"{D_LOG}/diffbind.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 16000
    conda:
        CONDA_ENV
    shell:
        """
        Rscript workflow/scripts/diffbind.R \
            --sheet {input.sheet} --consensus {input.consensus} \
            --outdir {params.outdir} --prefix {params.prefix} \
            --method {params.method} --min-members {params.min_members} \
            --g1 {params.g1} --g2 {params.g2} \
            > {log} 2>&1
        """


rule diff_peaks:
    """按阈值切差异表，并映射到固定 300 bp 窗（UP/DOWN 分开，方向即结论）。"""
    input:
        report = f"{D_DIFF}/{CONTRAST}.report.tsv",
        windows = f"{D_CONS}/consensus_summits.bed",
    output:
        diff = f"{D_DIFF}/{CONTRAST}.diff.tsv",
        up = f"{D_DIFF}/{CONTRAST}.UP.bed",
        down = f"{D_DIFF}/{CONTRAST}.DOWN.bed",
        stats = f"{D_DIFF}/{CONTRAST}.stats.tsv",
    params:
        contrast = CONTRAST,
        fdr = config["diff"]["fdr"],
        lfc = config["diff"]["lfc"],
        outdir = D_DIFF,
    log:
        f"{D_LOG}/diff_peaks.log",
    conda:
        CONDA_ENV
    shell:
        """
        python3 workflow/scripts/diff_peaks.py \
            --report {input.report} --windows {input.windows} \
            --contrast {params.contrast} --fdr {params.fdr} --lfc {params.lfc} \
            --outdir {params.outdir} --log {log}
        """


rule featurecounts:
    """正交验证用计数：固定 consensus 区间 + SAF，按 fragment 计（-p）。

    SAF 用 consensus_region.saf（与 DiffBind 完全同一套区间），否则两套结果
    的差异里会混进"区间集不同"这个与统计无关的因素。
    """
    input:
        saf = f"{D_CONS}/consensus_region.saf",
        bams = lambda w: [f"{D_BAM}/{s}.filt.bam" for s in SAMPLES],
    output:
        counts = f"{D_DESEQ}/counts.txt",
        summary = f"{D_DESEQ}/counts.txt.summary",
    log:
        f"{D_LOG}/featurecounts.log",
    threads: THREADS
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_DESEQ}
        featureCounts -F SAF -a {input.saf} -o {output.counts} \
                      -T {threads} -p --countReadPairs -B -C \
                      {input.bams} > {log} 2>&1
        """


rule deseq2:
    input:
        counts = f"{D_DESEQ}/counts.txt",
        sheet = f"{D_DIFF}/samples.csv",
    output:
        tsv = f"{D_DESEQ}/{CONTRAST}.deseq2.tsv",
    params:
        g1 = G1,
        g2 = G2,
    log:
        f"{D_LOG}/deseq2.log",
    conda:
        CONDA_ENV
    shell:
        """
        Rscript workflow/scripts/deseq2_da.R \
            --counts {input.counts} --sheet {input.sheet} \
            --out {output.tsv} --g1 {params.g1} --g2 {params.g2} \
            > {log} 2>&1
        """


if config["idr"].get("enabled"):
    rule idr_group:
        """组内重复的 rank 一致性（IDR）。

        只做组内配对：IDR 回答"两个重复的信号排序像不像"，不是"两组之间的差异"。
        用 IDR 结果去筛差异峰是常见误用 —— 那会把"两组共有的稳定峰"筛掉。
        n=2 时 IDR 的功效很弱，默认关闭；开了也只当一致性检查看。
        """
        input:
            peaks = lambda w: [clean_peak(PEAK_ROUTE_DIFF, s) for s in GROUP_SAMPLES[w.group]],
        output:
            txt = f"{D_DIFF}/idr/{{group}}.idr.txt",
        params:
            outdir = f"{D_DIFF}/idr",
            rank = config["idr"]["rank"],
            thresh = config["idr"]["thresh"],
        log:
            f"{D_LOG}/idr/{{group}}.log",
        wildcard_constraints:
            group = "|".join(GROUPS),
        conda:
            CONDA_ENV
        shell:
            """
            mkdir -p {params.outdir}
            idr --samples {input.peaks} --input-file-type narrowPeak \
                --rank {params.rank} --soft-idr-threshold {params.thresh} \
                --output-file {output.txt} \
                --plot --outdir {params.outdir} > {log} 2>&1
            """
