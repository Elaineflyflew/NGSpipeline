################################################################################
# 07_motif.smk —— motif 富集（consensus / 差异 UP / 差异 DOWN 三套，分开跑）
#
# 三条硬规则：
#   1. 固定窗（都由 consensus_summits.bed 提供，summit ±150 bp）。可变宽度的峰
#      会让富集结果混进"谁的峰更宽"，见 summit_windows.py 的说明。
#   2. 背景必须显式给（-bg）。HOMER 默认背景是它自己抽的基因组序列，GC 组成与
#      你的可及性区域差很多，NRF1/SP1 这类 GC-box 因子会一律假阳性。
#      这里的背景 = 全部受检窗（consensus_summits.bed），等价于"可及区域内部比较"。
#   3. UP 与 DOWN 必须分开跑。混跑时两套 motif 互相稀释，最后胜出的往往只是
#      数量多那一侧的，方向信息全丢 —— 而方向本身就是生物学结论。
################################################################################

rule homer_annotate:
    """给 consensus 区间做基因组注释（promoter/intron/distal 比例是 ATAC 的基本盘）。"""
    input:
        bed = f"{D_CONS}/consensus.bed",
    output:
        tsv = f"{OUT}/annot/consensus_annotation.tsv",
    params:
        genome = HOMER_GENOME,
    log:
        f"{D_LOG}/homer_annotate.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {OUT}/annot
        annotatePeaks.pl {input.bed} {params.genome} > {output.tsv} 2> {log}
        """


rule motif_consensus:
    """consensus motif：按 membership（被几个样本共享）取 top N 个窗。

    为什么按 membership 排序而不是按信号强度：consensus.bed 是 3 列，没有 fold
    enrichment；membership 是唯一能说明"这个区域有多可信"的量。
    """
    input:
        windows = f"{D_CONS}/consensus_summits.bed",
    output:
        known = f"{D_MOTIF}/consensus/knownResults.txt",
        homer = f"{D_MOTIF}/consensus/homerResults.html",
        top_bed = f"{D_MOTIF}/consensus/consensus.top.bed",
    params:
        outdir = f"{D_MOTIF}/consensus",
        topn = config["motif"]["topn"],
        genome = HOMER_GENOME,
        extra = config["motif"]["homer_extra"],
        denovo = "" if config["motif"]["denovo"] else "-nomotif",
        scripts = "workflow/scripts",
        bg_clean = f"{D_MOTIF}/consensus/bg.excl_target.bed",
    log:
        f"{D_LOG}/motif_consensus.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        sort -k5,5nr -k1,1 -k2,2n {input.windows} \
          | awk -v n={params.topn} -F'\t' 'BEGIN{{OFS="\t"}} NR<=n {{print $1,$2,$3,$4,$5,"."}}' \
          > {output.top_bed}
        # 背景同样要排除 target（这里是 top N 子集），理由见 motif_diff
        bedtools intersect -v -a {input.windows} -b {output.top_bed} > {params.bg_clean}
        bash workflow/scripts/motif_homer.sh \
            {output.top_bed} {params.bg_clean} {params.genome} \
            {params.outdir} {threads} "" "{params.extra}" {params.denovo} \
            > {log} 2>&1
        """


rule motif_diff:
    """差异 motif：UP / DOWN 各跑一次。

    =-= 背景必须排除 target 本身 =-=
    原来直接拿全部 consensus 窗当背景，而 target（UP 或 DOWN 的窗）正是其中之一。
    HOMER 的超几何检验比较"target 里 motif 的比例"与"背景里的比例"，
    背景里混进 target 会让两侧比例被拉近，富集倍数和 p 值都被系统性稀释；
    当 UP/DOWN 的窗数占到背景的相当比例时，这个偏差足以把真信号压到不显著。
    现在用 `bedtools subtract` 先减掉 target，再做检验。

    少于 min_regions 个区域直接跳过：HOMER 在 3 个区域上给出 p=0.01 是纯粹的
    小样本假象，写进论文会被审稿人一句话问穿。
    """
    input:
        bed = f"{D_DIFF}/{CONTRAST}.{{direction}}.bed",
        bg = f"{D_CONS}/consensus_summits.bed",
    output:
        known = f"{D_MOTIF}/{CONTRAST}/{{direction}}/knownResults.txt",
        homer = f"{D_MOTIF}/{CONTRAST}/{{direction}}/homerResults.html",
    params:
        outdir = f"{D_MOTIF}/{CONTRAST}/{{direction}}",
        genome = HOMER_GENOME,
        extra = config["motif"]["homer_extra"],
        denovo = "" if config["motif"]["denovo"] else "-nomotif",
        min_regions = config["motif"]["min_regions"],
        bg_clean = f"{D_MOTIF}/{CONTRAST}/{{direction}}/bg.excl_target.bed",
    log:
        f"{D_LOG}/motif_diff/{{direction}}.log",
    wildcard_constraints:
        direction = "UP|DOWN",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        n=$(wc -l < {input.bed})
        if [ "$n" -lt {params.min_regions} ]; then
            printf 'Motif\tP-value\tFDR\t#Target\t%%Target\t#Background\t%%Background\n' \
                > {output.known}
            echo "[motif_diff] 只有 $n 个区域（阈值 {params.min_regions}），跳过 HOMER" > {log}
            : > {output.homer}
            exit 0
        fi
        # =-= 用 intersect -v，不要用 subtract =-=
        # subtract 会把每个背景窗"减掉"与 target 重叠的部分，产出的是碎片：
        # 一条 300 bp 的窗可能被切成 37 bp + 98 bp 两段。而 HOMER 用 -size given
        # 时按每条记录的实际长度取序列，背景序列的长度和 GC 组成就跟着碎片漂移，
        # "固定 300 bp 窗"这个前提被破坏，富集结果里混进长度效应。
        # intersect -v 保留的是与 target **完全不重叠**的整条窗，长度口径不变。
        # 代价是背景数量会少一些（与 target 沾边的窗整条丢弃），这是可接受的：
        # 宁可背景小一点但口径干净，也不要背景大而口径混乱。
        bedtools intersect -v -a {input.bg} -b {input.bed} > {params.bg_clean}
        echo "[motif_diff] 背景：$(wc -l < {input.bg}) 排除与 target 相交者后 $(wc -l < {params.bg_clean})" >> {log}
        bash workflow/scripts/motif_homer.sh \
            {input.bed} {params.bg_clean} {params.genome} \
            {params.outdir} {threads} "" "{params.extra}" {params.denovo} \
            >> {log} 2>&1
        """


if config["motif"].get("ame"):
    rule ame_consensus:
        """AME：用 Fisher 精确检验做 motif 富集，是 HOMER 之外的第二套统计。

        两套工具同时显著才算稳；只有 HOMER 显著时，先怀疑背景 GC 不匹配。
        """
        input:
            target = f"{D_MOTIF}/consensus/consensus.top.bed",
            bg = f"{D_CONS}/consensus_summits.bed",
            motifs = JASPAR,
            genome = GENOME_FA,
        output:
            tsv = f"{D_MOTIF}/consensus/ame.tsv",
        params:
            outdir = f"{D_MOTIF}/consensus/ame",
            # =-= 背景必须和 HOMER 一个口径：排除 target =-=
            # 原来直接拿全部 consensus 窗当背景，而 target（top N）就在其中。
            # AME 的 Fisher 检验同样是"target 里 motif 的比例 vs 背景里的比例"，
            # 目标集混进背景会稀释富集倍数，且稀释程度随 top N 占比变化 ——
            # 于是 HOMER 和 AME 会给出不同结论，而两者本来是互为验证的。
            # 用 intersect -v（而不是 subtract）保长度口径：窗被切碎会改变
            # 序列长度分布，AME 对长度敏感。
            bg_clean = f"{D_MOTIF}/consensus/ame.bg.excl_target.bed",
        log:
            f"{D_LOG}/ame_consensus.log",
        conda:
            CONDA_ENV
        shell:
            """
            mkdir -p {params.outdir}
            test -s {input.target} || {{ echo "[ame] target 为空：{input.target}" >&2; exit 1; }}
            bedtools intersect -v -a {input.bg} -b {input.target} > {params.bg_clean}
            test -s {params.bg_clean} || {{ echo "[ame] 排除 target 后背景为空" >&2; exit 1; }}
            bash workflow/scripts/motif_ame.sh \
                {input.target} {params.bg_clean} {input.genome} {input.motifs} {params.outdir} \
                > {log} 2>&1
            cp {params.outdir}/ame.tsv {output.tsv}
            """
