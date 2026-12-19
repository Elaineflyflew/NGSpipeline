################################################################################
# 05_consensus.smk —— consensus peak（统一口径）+ 固定宽度 summit 窗
#
# 为什么要 consensus：
#   每个样本各用自己的 narrowPeak，跨样本就没有可比区间。样本 A 有峰的地方
#   B 可能只是没过阈值，不代表不开放。固定一套区间再回头数每个样本的 reads，
#   才是可比的口径，也是 DiffBind 能跑的前提。
#
# 为什么 merge 有讲究：
#   只按"有重叠"合并，一个被 4 个样本覆盖的区域会把旁边只被 1 个样本覆盖的
#   区域并进来，consensus 立刻退化成并集，membership 也没意义了。
#   规则：先按 min_samples 过滤，再**只合并覆盖样本集合完全相同**的相邻区间。
#
# 两套坐标各有用途，别混：
#   consensus.bed          = 可变宽度真实区间 → DiffBind 计数、HOMER 注释、TOBIAS
#   consensus_summits.bed  = 300 bp 固定窗     → motif 富集（宽度不齐会带偏背景）
################################################################################

rule multiinter:
    input:
        beds = lambda w: [clean_bed(PEAK_ROUTE_DIFF, s) for s in SAMPLES],
    output:
        tsv = f"{D_CONS}/multiinter.tsv",
    log:
        f"{D_LOG}/multiinter.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_CONS}
        bedtools multiinter -i {input.beds} > {output.tsv} 2> {log}
        """


rule consensus:
    """两套区间同时输出：membership 版（描述用）+ 合并版（计数用）。

    consensus.bed 为了 membership 准确性会在覆盖集合变化处切断，会产生大量
    几十到一百多 bp 的短区段。短区段上 fragment 计数极不稳定（一两条 read 就能
    让 log2FC 翻倍），所以 DiffBind / featureCounts 改用 consensus_region.bed
    ——同一批区域、但把紧邻的碎段接回来，得到统一非重叠的统计区间。
    """
    input:
        tsv = f"{D_CONS}/multiinter.tsv",
    output:
        bed       = f"{D_CONS}/consensus.bed",
        membership= f"{D_CONS}/membership.tsv",
        stats     = f"{D_CONS}/consensus_stats.tsv",
        saf       = f"{D_CONS}/consensus.saf",
        region    = f"{D_CONS}/consensus_region.bed",
        region_saf= f"{D_CONS}/consensus_region.saf",
    params:
        samples = list(SAMPLES),
        min_samples = config["consensus"]["min_samples"],
        outdir = D_CONS,
    log:
        f"{D_LOG}/consensus.log",
    conda:
        CONDA_ENV
    shell:
        """
        python3 workflow/scripts/consensus.py \
            --multiinter {input.tsv} --samples {params.samples} \
            --min-samples {params.min_samples} --outdir {params.outdir} \
            --log {log}
        """


rule summit_windows:
    """跨样本聚类 summit，输出固定 300 bp 窗，score = 落在该窗的样本数。

    motif 为什么必须用固定窗：可变宽度的峰喂给 HOMER，长峰里塞进的旁侧序列
    更多，GC 和重复序列组成会随峰宽漂移，富集结果就变成"谁的峰更宽"而不是
    "谁的 motif 更富集"。
    """
    input:
        peaks = lambda w: [clean_peak(PEAK_ROUTE_DIFF, s) for s in SAMPLES],
    output:
        bed = f"{D_CONS}/consensus_summits.bed",
    params:
        samples = list(SAMPLES),
        window = config["peak"]["summit_window"],
        merge_dist = config["peak"]["summit_merge_dist"],
    log:
        f"{D_LOG}/summit_windows.log",
    conda:
        CONDA_ENV
    shell:
        """
        python3 workflow/scripts/summit_windows.py \
            --peaks {input.peaks} --samples {params.samples} \
            --window {params.window} --merge-dist {params.merge_dist} \
            --out {output.bed} --log {log}
        """
