################################################################################
# 08_footprint.smk —— TOBIAS 足迹分析（本课题的核心层）
#
# 为什么这一层必须用**未偏移**的 BAM：
#   TOBIAS ATACorrect 自带 --read_shift（默认 4/-5）和 --bg_shift，它自己会把
#   5' 端移到 Tn5 切口、再估计 k-mer 偏好做校正。喂 alignmentSieve --ATACshift
#   之后的 BAM，等于平移两次，footprint 中心会整体偏移 9 bp —— 而 NRF1 这类
#   因子本身的 footprint 只有 10-15 bp，偏 9 bp 基本等于把信号打平。
#
# 为什么 peak 用 consensus.bed（全片段峰）而不是 nfr 峰：
#   footprint 要在"开放区域"里比较切口深度。用 NFR 峰会把只有核小体排布的
#   区域提前排除，两组之间的差异就变成"峰集不同"而不是"切口深度不同"。
#   nfr 峰留作敏感性分析（换一套看看结论是否稳定），不做主分析。
#
# 四种产出：
#   {sample}_corrected.bw   去 Tn5 偏好后的信号
#   {sample}_footprints.bw  叠加了峰内归一化的 footprint 分数
#   {group}_corrected.bw    组内合并（samtools merge，不是信号平均）
#   bindetect_results.txt   每个 motif 在两组的 footprint 差异与 p 值
################################################################################

rule merge_condition:
    """组内合并 BAM。

    合并的是 reads 不是信号：samtools merge -c 保留 RG，深度差异由 ATACorrect
    的 --norm-off 之外的默认归一化吸收。4 个样本规模下这比"分别算再平均 bw"稳。
    """
    input:
        bams = lambda w: [f"{D_BAM}/{s}.filt.bam" for s in GROUP_SAMPLES[w.group]],
    output:
        bam = f"{D_FP}/condition/{{group}}.bam",
    params:
        outdir = f"{D_FP}/condition",
    log:
        f"{D_LOG}/merge_condition/{{group}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        samtools merge -c -f -@ {threads} {output.bam} {input.bams} 2> {log}
        samtools index {output.bam}
        """


rule tobias_sample:
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
        peaks = f"{D_CONS}/consensus.bed",
        blacklist = BLACKLIST,
    output:
        corrected = f"{D_FP}/sample/{{sample}}_corrected.bw",
        footprints = f"{D_FP}/sample/{{sample}}_footprints.bw",
    params:
        genome = GENOME_FA,
        outdir = f"{D_FP}/sample",
        drop = config["tobias"]["drop_chroms"],
    log:
        f"{D_LOG}/tobias_sample/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 16000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        TOBIAS ATACorrect --bam {input.bam} --genome {params.genome} \
            --peaks {input.peaks} --blacklist {input.blacklist} \
            --drop-chroms {params.drop} \
            --outdir {params.outdir} --cores {threads} --prefix {wildcards.sample} \
            > {log} 2>&1
        TOBIAS ScoreBigwig \
            --signal {params.outdir}/{wildcards.sample}_corrected.bw \
            --regions {input.peaks} --output {output.footprints} \
            --cores {threads} >> {log} 2>&1
        """


rule tobias_condition:
    input:
        bam = f"{D_FP}/condition/{{group}}.bam",
        peaks = f"{D_CONS}/consensus.bed",
        blacklist = BLACKLIST,
    output:
        corrected = f"{D_FP}/condition/{{group}}_corrected.bw",
        footprints = f"{D_FP}/condition/{{group}}_footprints.bw",
    params:
        genome = GENOME_FA,
        outdir = f"{D_FP}/condition",
        drop = config["tobias"]["drop_chroms"],
    log:
        f"{D_LOG}/tobias_condition/{{group}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 16000
    conda:
        CONDA_ENV
    shell:
        """
        TOBIAS ATACorrect --bam {input.bam} --genome {params.genome} \
            --peaks {input.peaks} --blacklist {input.blacklist} \
            --drop-chroms {params.drop} \
            --outdir {params.outdir} --cores {threads} --prefix {wildcards.group} \
            > {log} 2>&1
        TOBIAS ScoreBigwig \
            --signal {params.outdir}/{wildcards.group}_corrected.bw \
            --regions {input.peaks} --output {output.footprints} \
            --cores {threads} >> {log} 2>&1
        """


rule bindetect:
    """BINDetect：在每个 motif 位点上比较两组的 footprint 深度。

    =-= --cond-names 必须唯一，重复名会让 TOBIAS 直接退出 =-=
    曾经想用 4 个单样本信号 + `--cond-names MGUS MGUS MM MM` 让 TOBIAS 在组内
    先平均再比较。查 TOBIAS 0.17.x 源码，bindetect.py 里有这段：
        if len(args.cond_names) != len(set(args.cond_names)):
            logger.error("The condition names are not unique ...")
    重复名会触发 error 退出。而且它把每个 cond_name 当作**独立条件**，
    comparisons = itertools.combinations(cond_names, 2)，4 个名字会得到 6 个
    两两比较，根本不是 2 vs 2 的组间模型 —— 所谓"组内先平均"并不存在。

    所以这里回到"每组一个合并信号 + 两个唯一名字"：
        --signals {G1}_footprints.bw {G2}_footprints.bw --cond-names MGUS MM
    单样本的 footprint 仍然生成（在默认目标里），但**不喂给 BINDetect**，
    而是喂给 PlotAggregate（见 plot_aggregate 规则）—— 那张图里 4 条单样本曲线
    可以直接看出组内两个患者是否同向，这是判断 footprint 结论可信度的第一道检查。

    注意参数写法是 --cond-names（连字符）。TOBIAS 0.17 不接受 --cond_names。
    """
    input:
        c1 = f"{D_FP}/condition/{G1}_footprints.bw",
        c2 = f"{D_FP}/condition/{G2}_footprints.bw",
    output:
        results = f"{D_FP}/bindetect/bindetect_results.txt",
    params:
        motifs = JASPAR,
        genome = GENOME_FA,
        peaks = f"{D_CONS}/consensus.bed",
        outdir = f"{D_FP}/bindetect",
        g1 = G1,
        g2 = G2,
    log:
        f"{D_LOG}/bindetect.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 20000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        TOBIAS BINDetect --motifs {params.motifs} \
            --signals {input.c1} {input.c2} --genome {params.genome} \
            --peaks {params.peaks} --outdir {params.outdir} \
            --cond-names {params.g1} {params.g2} --cores {threads} \
            > {log} 2>&1
        test -s {output.results} || {{ echo "[bindetect] 结果为空" >&2; exit 1; }}
        """


rule plot_aggregate:
    """单个 TF 的聚合 footprint 曲线：文章里那张"NRF1 在两组间距不同"的图。

    =-= 画 4 条**单样本**曲线，而不是 2 条组内合并曲线 =-=
    BINDetect 只能用唯一的条件名，所以组间比较用的是合并信号（见上一条说明）。
    但"合并"这个动作会掩盖一个关键问题：组内两个患者方向相反时，合并曲线
    看起来仍然"有差异"，而那个差异其实来自患者异质性而非分组。
    把 4 条单样本曲线画在一起，MGUS 两条是否重合、MM 两条是否重合，一眼可判。
    这比任何 p 值都更早地告诉你"这个 footprint 结论能不能信"。
    """
    input:
        results = f"{D_FP}/bindetect/bindetect_results.txt",
        sigs = lambda w: [f"{D_FP}/sample/{s}_corrected.bw" for s in SAMPLES],
    output:
        pdf = f"{D_FP}/plots/{{tf}}_aggregate.pdf",
    params:
        bindetect = f"{D_FP}/bindetect",
        outdir = f"{D_FP}/plots",
    log:
        f"{D_LOG}/plot_aggregate/{{tf}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        bash workflow/scripts/plot_aggregate.sh {wildcards.tf} \
            {params.bindetect} {output.pdf} {input.sigs} > {log} 2>&1
        """
