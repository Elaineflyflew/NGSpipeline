################################################################################
# 04_qc.smk —— ATAC 专属 QC
#
# 这一层回答的不是"数据能不能跑通"，而是"这批数据值不值得写进论文"：
#   FRiP / TSS 富集 / chrM 比例 / 重复率 / 片段周期 / 峰数 / 样本间相关性
# 任意一项塌了，后面的差异 peak 和 footprint 都是噪声，报告里会直接标 WARN。
################################################################################

rule qc_bam:
    """单样本 QC 主表：FRiP（双算法互验）、chrM、dup、proper pair、峰数、插入片段中位数。

    FRiP 用两种算法各算一遍：samtools -L 与 bedtools intersect。
    两者差 > 0.02 就一定有一边读错了文件，直接停下比在论文里解释"FRiP 有点低"便宜。
    """
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
        raw = (
            f"{D_BAM}/{{sample}}.markdup.bam"
            if config["align"]["dedup"]
            else f"{D_BAM}/{{sample}}.sorted.bam"
        ),
        # =-= idxstats 需要 .bai，所以它必须出现在 input 里 =-=
        # qc_bam.py 用 `samtools idxstats` 统计 chrM 比例，这一步读的是索引。
        # 索引虽然是 markdup/sorted 规则的 output、实际一定存在，但**没声明**
        # 就意味着依赖关系没有被 DAG 表达出来：换成一个"别人给的 BAM"
        # （或手动塞进 results/bam 的 BAM）时，流程不会去建索引，
        # 而是等 idxstats 报 "[main_samview] random alignment retrieval only works for indexed BAM"。
        raw_bai = (
            f"{D_BAM}/{{sample}}.markdup.bam.bai"
            if config["align"]["dedup"]
            else f"{D_BAM}/{{sample}}.sorted.bam.bai"
        ),
        peaks = lambda w: clean_peak(PEAK_ROUTE_DIFF, w.sample),
    output:
        tsv = f"{D_QC}/bam/{{sample}}.tsv",
    params:
        sample = "{sample}",
        # =-= 必须把真实的去重开关传下去 =-=
        # qc_bam.py 的 --dedup 默认是 true，而这里没传。于是把
        # align.dedup 改成 false（例如做对照实验）时，流程不再产生
        # .markdup.bam，但 QC 里仍按"已去重"去统计 dup_rate，
        # 读的还是一个没有去重的文件 —— 数字看起来正常，口径已经错了。
        dedup = "true" if config["align"]["dedup"] else "false",
    log:
        f"{D_LOG}/qc_bam/{{sample}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_QC}/bam
        python3 workflow/scripts/qc_bam.py \
            --bam {input.bam} --raw {input.raw} --peaks {input.peaks} \
            --dedup {params.dedup} \
            --sample {wildcards.sample} --out {output.tsv} --log {log}
        """


rule tss_bed:
    """从 GTF 取 protein-coding 基因的 TSS（1 bp，带链方向）。"""
    input:
        gtf = GTF,
    output:
        bed = f"{OUT}/annot/tss.bed",
    log:
        f"{D_LOG}/tss_bed.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {OUT}/annot
        python3 workflow/scripts/make_tss.py --gtf {input.gtf} --out {output.bed} \
            --protein-coding-only > {log} 2>&1
        """


rule pair_check:
    """成对完整性：过滤后还有多少 QNAME 保留完整的两个 mate。

    =-= 为什么必须单独量这个 =-=
    filter_bam 是**按 read 逐条**过滤的（MAPQ、flag、黑名单），而一条 read
    被丢时它的 mate 通常不在同一位置、不会被一起丢。结果就是 .filt.bam 里
    同时存在两类记录：完整配对（同一 QNAME 两条）和孤儿（只有一条）。

    这件事不会报错，但会悄悄改变下游的口径：
      - deeptools 算 fragment 长度、MACS3 建插入模型、featureCounts -p
        都要求两条 mate 同时在文件里，孤儿会被**静默丢弃**；
      - 而 reads_filt 这个数把孤儿也算进去了。
    于是"过滤后还有 25M reads"和"实际可用的完整片段数"可以差出很多，
    报告上却看不出来。这里把两者都数出来，让有效深度是个可查的数。

    做法：按 QNAME 归并计数。坐标排序下同一 QNAME 的两条不相邻，
    所以必须 sort；把临时目录指到 OUT 下的 .tmp，避免撑爆 /tmp。
    """
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
    output:
        tsv = f"{D_QC}/pair/{{sample}}.tsv",
    params:
        # =-= 临时目录必须按样本隔离 =-=
        # 原来 4 个 pair_check 并行共用一个 results/.tmp，而每个任务结尾都
        # `rm -rf results/.tmp`：先跑完的那个把目录删掉，其余三个的 sort
        # 立刻报 "cannot create temporary file in 'results/.tmp': No such file
        # or directory"（2026-12-04 23:37 实跑就是这个错，两个样本同时挂）。
        # 用 {sample} 分目录后各删各的，互不影响。
        tmp = f"{OUT}/.tmp/pair_{{sample}}",
        view_t = min(THREADS, 4),
    log:
        f"{D_LOG}/pair_check/{{sample}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_QC}/pair {params.tmp}
        set -o pipefail
        printf "sample\\tkey\\tvalue\\n" > {output.tsv}
        samtools view -@ {params.view_t} -f 0x2 -F 0x904 -q 1 {input.bam} \
          | cut -f1 \
          | sort -S 1G -T {params.tmp} \
          | uniq -c \
          | awk -v s={wildcards.sample} 'BEGIN{{OFS="\\t"}}
              {{ if ($1 == 2) c++; else if ($1 == 1) o++ }}
              END {{
                printf "%s\\ttemplates_complete\\t%d\\n", s, c + 0;
                printf "%s\\ttemplates_orphan\\t%d\\n", s, o + 0;
                printf "%s\\ttemplates_total\\t%d\\n", s, c + o;
              }}' >> {output.tsv}
        rm -rf {params.tmp}
        cat {output.tsv} >> {log}
        """


rule tss_enrichment:
    """ENCODE 口径的 TSS enrichment score：聚合 profile 的中心 ±100 bp 均值 / 侧翼均值。

    >= 6 算合格，>= 10 是很好的数据。这个指标比 FRiP 更能反映"切口是否集中在调控区"。

    =-= 两个口径细节，决定这个分数能不能和 ENCODE 的 6 直接比 =-=
    1) 信号源必须是 **cut site** bigWig（1 bp，Tn5 切口），不是片段覆盖。
       用 --extendReads 的 bw 会把 TSS 富集抹平，分数系统性偏低。
    2) 算法必须是"先聚合再比值"（把全部 TSS 的 profile 平均成一条曲线，再算
       center/flank）。旧实现是"每个 TSS 各算一次比值再取中位数"，那不是
       ENCODE 的定义，两者在低深度时差别可达数倍。
    两条都不满足时，6 这个阈值没有任何意义。
    """
    input:
        bw = f"{D_BW}/{{sample}}.cutsite.bw",
        tss = f"{OUT}/annot/tss.bed",
    output:
        tsv = f"{D_QC}/tss/{{sample}}.tsv",
        profile = f"{D_QC}/tss/{{sample}}.profile.tsv",
    params:
        python = PY_BIGWIG,
    log:
        f"{D_LOG}/tss/{{sample}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_QC}/tss {D_LOG}/tss
        {params.python} workflow/scripts/tss_enrichment.py \
            --bigwig {input.bw} --tss {input.tss} \
            --sample {wildcards.sample} --out {output.tsv} > {log} 2>&1
        """


rule tss_profile:
    """全部样本叠在一张图上：TSS 处是否有一个干净的双峰/单峰。"""
    input:
        bws = lambda w: [f"{D_BW}/{s}.shift.bw" for s in SAMPLES],
        tss = f"{OUT}/annot/tss.bed",
    output:
        png = f"{D_QC}/tss_profile.png",
        matrix = f"{D_QC}/tss_matrix.gz",
    params:
        labels = list(SAMPLES),
    log:
        f"{D_LOG}/tss_profile.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 6000
    conda:
        CONDA_ENV
    shell:
        """
        computeMatrix reference-point --referencePoint TSS \
            -S {input.bws} -R {input.tss} \
            -b 2000 -a 2000 --binSize 50 \
            --samplesLabel {params.labels} \
            -o {output.matrix} -p {threads} > {log} 2>&1
        plotProfile -m {output.matrix} -o {output.png} \
            --plotTitle "TSS enrichment" --perGroup >> {log} 2>&1
        """


rule fingerprint:
    """plotFingerprint：曲线越像"阶跃"说明信号越集中在少数区域（ATAC 应该如此）。"""
    input:
        bams = lambda w: [f"{D_BAM}/{s}.filt.bam" for s in SAMPLES],
    output:
        png = f"{D_QC}/fingerprint.png",
        raw = f"{D_QC}/fingerprint.tsv",
    params:
        labels = list(SAMPLES),
    log:
        f"{D_LOG}/fingerprint.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        plotFingerprint -b {input.bams} --labels {params.labels} \
            --plotFile {output.png} --outRawCounts {output.raw} \
            --numberOfSamples 500000 --skipZeros \
            -p {threads} > {log} 2>&1
        """


rule multi_bigwig_summary:
    """把每个样本的 shift.bw 压成一个 bin 矩阵，供 PCA / 相关性复用（只算一次）。"""
    input:
        bws = lambda w: [f"{D_BW}/{s}.shift.bw" for s in SAMPLES],
    output:
        npz = f"{D_QC}/bigwig_summary.npz",
        tsv = f"{D_QC}/bigwig_summary.tsv",
    params:
        labels = list(SAMPLES),
    log:
        f"{D_LOG}/multi_bigwig_summary.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 12000
    conda:
        CONDA_ENV
    shell:
        """
        # 与 shift_bam 同理：deeptools 的多进程按染色体切块，
        # 在低 ulimit -n 的启动 shell 下同样会撞 "Too many open files"。
        ulimit -n 65535 2>/dev/null || true
        NW=$(( {threads} > 8 ? 8 : {threads} ))
        multiBigwigSummary bins -b {input.bws} --labels {params.labels} \
            --binSize 5000 --numberOfProcessors "$NW" \
            -o {output.npz} --outRawCounts {output.tsv} > {log} 2>&1
        """


rule pca:
    """PCA：如果样本按建库批次而不是按 MGUS/MM 分开，差异 peak 一大半是假的。"""
    input:
        npz = f"{D_QC}/bigwig_summary.npz",
    output:
        png = f"{D_QC}/pca.png",
    log:
        f"{D_LOG}/pca.log",
    conda:
        CONDA_ENV
    shell:
        """
        plotPCA -in {input.npz} -o {output.png} \
            --plotTitle "PCA (5 kb bins)" --transpose > {log} 2>&1
        """


rule correlation:
    """样本间相关性热图（Spearman）：同一组内应高于组间，否则先怀疑批次。"""
    input:
        npz = f"{D_QC}/bigwig_summary.npz",
    output:
        png = f"{D_QC}/correlation.png",
    log:
        f"{D_LOG}/correlation.log",
    conda:
        CONDA_ENV
    shell:
        """
        plotCorrelation -in {input.npz} -o {output.png} \
            --corMethod spearman --whatToPlot heatmap \
            --plotNumbers --skipZeros > {log} 2>&1
        """
