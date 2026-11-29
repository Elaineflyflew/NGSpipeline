################################################################################
# 04_consensus.smk —— ★ 合并所有样本的 peak，得到 consensus peak 集
#
# 为什么需要 consensus：
#   DiffBind 要比较"同一个区域在不同样本里的信号"。如果每个样本各用自己的
#   peak 集，跨样本就没有可比区间 —— 样本 A 有 peak 的地方样本 B 可能没 call
#   到，但那不代表 B 那里不开放，可能只是没到阈值。固定一个 consensus 集，
#   再回头数每个样本在该区域的 reads，才是可比的口径。
#
# min_samples 怎么选：
#   1 = 并集。peak 数最多。DiffBind 的 DESeq2 会用所有区域的计数做归一化，
#       所以并集不会引入太多噪声，反而避免了"真差异区域被漏掉"。
#   2 = 至少两个样本共享。适合重复实验，能去掉单样本的假阳性，
#       代价是"只在一个组里出现的差异 peak"会被削掉。
################################################################################

rule consensus_sorted_bed:
    """把各样本的 narrowPeak 重排成 3 列 BED。

    multiinter 要求输入按坐标排序；MACS2 的 narrowPeak 是字符串序
    （chr10 排在 chr2 前面），不显式重排会直接报 "Input file is not sorted"。
    """
    input:
        peaks = res(D_PEAK, "{sample}", "{sample}.all.filtered.narrowPeak"),
    output:
        bed = res(D_CONS, "sorted", "{sample}.bed"),
    log:
        logf("consensus_sort")
    threads: 1
    resources:
        mem_mb = 1000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        sort -k1,1 -k2,2n {input.peaks} | cut -f1-3 > {output.bed} 2> {log}
        """


rule multiinter:
    """把所有样本的 BED 求交叠。

    multiinter 输出 5 列：chrom start end num list
      num  = 落在该区间上的区间条数（一个文件可能有多条叠在这里）
      list = 覆盖该区间的文件编号（1-based，逗号分隔）
    所以"几个样本覆盖"要数 list 的长度，不是看 num —— 这个区别在
    consensus.py 里处理。
    """
    input:
        beds = lambda w: [res(D_CONS, "sorted", "%s.bed" % s) for s in SAMPLES],
    output:
        tsv = res(D_CONS, "multiinter.tsv"),
    log:
        logf("multiinter", tag="all_samples")
    benchmark:
        bench("multiinter", "all_samples")
    threads: 1
    resources:
        mem_mb = 2000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        bedtools multiinter -i {input.beds} > {output.tsv} 2> {log}
        """


rule consensus:
    """★ 按 min_samples 过滤后合并，得到 consensus.bed。

    consensus.py 只在"覆盖样本集合完全相同"的相邻区间之间 merge —— 这一点
    很容易被忽略：如果只按重叠 merge，一个被 4 个样本覆盖的区域会把旁边那个
    只被 1 个样本覆盖的区域并进来，consensus 就退化成并集了。
    """
    input:
        tsv = res(D_CONS, "multiinter.tsv"),
    output:
        bed = res(D_CONS, "consensus.bed"),
        membership = res(D_CONS, "membership.tsv"),
        stats = res(D_CONS, "consensus_stats.tsv"),
        metrics = res(D_METRIC, "20_consensus.tsv"),
    params:
        samples = ",".join(SAMPLES),
        min_samples = int(config.get("min_samples", 1)),
        # shell 里不能写 {len(SAMPLES)} —— Snakemake 的占位符只做名字查找，
        # 不做表达式求值，所以把值先算好放 params
        n_samples = len(SAMPLES),
        outdir = res(D_CONS),
        scripts = SCRIPTS,
    log:
        logf("consensus", tag="all_samples")
    benchmark:
        bench("consensus", "all_samples")
    threads: 1
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/consensus.py \
            --multiinter {input.tsv} \
            --samples {params.samples} \
            --min-samples {params.min_samples} \
            --bed {output.bed} \
            --matrix {output.membership} \
            --stats {output.stats} 2> {log}

        n=$(awk -F'\\t' '$1=="consensus_peaks"{{print $2}}' {output.stats})
        w=$(awk -F'\\t' '$1=="consensus_mean_width"{{print $2}}' {output.stats})

        {{
          printf '20_consensus\tconsensus_peaks\t%s\tpeaks\t\n' "${{n:-NA}}"
          printf '20_consensus\tconsensus_mean_width\t%s\tbp\t200-1000\n' "${{w:-NA}}"
          # 共享分布：多少个区域被 1/2/3… 个样本覆盖。判断样本间一致性的第一手数据
          for k in $(seq 1 {params.n_samples}); do
            v=$(awk -F'\\t' -v k="peaks_in_${{k}}_samples" '$1==k{{print $2}}' {output.stats})
            if [ -n "$v" ]; then
              printf '20_consensus\tpeaks_in_%s_samples\t%s\tpeaks\t\n' "$k" "$v"
            fi
          done
        }} > {output.metrics}
        """
