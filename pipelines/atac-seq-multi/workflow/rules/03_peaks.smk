################################################################################
# 03_peaks.smk —— ⑧ MACS2 ⑨ 去黑名单 ⑩ FRiP + signal-to-noise ⑪ bigWig + TSS
#
# 默认只跑 all 路线（config 里 fracs: [all]）。原因：
#   · IDR 和 DiffBind 用的都是全部片段的 peak
#   · NFR / mono 在多样本下只是 N 倍耗时，而且不参与差异分析
# 要对比片段子集就改 fracs: [all, nfr, mono]，产物按 <sample>.<frac> 分开。
################################################################################

rule macs2:
    """⑧ peak calling。

    -f BAMPE 用 reads 的真实跨度定义片段；此时 MACS2 会把 --shift/--extsize
    强制归零（OptValidator.py），传了不报错但静默无效，所以不传。

    多核小体档不参与：跨多个核小体的片段两端落在不同开放区，peak 边界会被
    拉糊。那一档的用途是看核小体周期性（⑦），不是定位开放区。
    """
    input:
        unpack(frac_inputs),
    output:
        peaks = res(D_PEAK, "{sample}", "{sample}.{frac}_peaks.narrowPeak"),
        xls = res(D_PEAK, "{sample}", "{sample}.{frac}_peaks.xls"),
        summits = res(D_PEAK, "{sample}", "{sample}.{frac}_summits.bed"),
        metrics = res(D_METRIC, "08_macs2.{sample}.{frac}.tsv"),
    params:
        genome = config.get("macs2", {}).get("genome_size", "hs"),
        qvalue = config.get("macs2", {}).get("qvalue", 0.05),
        extra = config.get("macs2", {}).get("extra", "--nomodel --keep-dup all"),
        name = "{sample}.{frac}",
        outdir = res(D_PEAK, "{sample}"),
    wildcard_constraints:
        frac = "|".join(FRACTIONS),
    log:
        os.path.join(LOGS, "{sample}.{frac}.macs2.log")
    benchmark:
        bench("macs2", "{sample}.{frac}")
    threads: tcap(4)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        macs2 callpeak -t {input.bam} -f BAMPE {params.extra} \
            -g {params.genome} -q {params.qvalue} \
            -n {params.name} --outdir {params.outdir} 2> {log}

        n=$(wc -l < {output.peaks})
        printf '08_macs2\tpeaks_%s\t%s\tpeaks\t20k-120k\n' {wildcards.frac} "$n" > {output.metrics}
        """


rule blacklist:
    """⑨ 去掉 ENCODE 黑名单区域。

    着丝粒、端粒、rDNA 这些高拷贝区会产生大量堆叠的假信号。不去掉，
    "peak 数很多"只是假象，FRiP 也会被这些区域抬高。
    """
    input:
        peaks = res(D_PEAK, "{sample}", "{sample}.{frac}_peaks.narrowPeak"),
        blacklist = blacklist_bed,
    output:
        peaks = res(D_PEAK, "{sample}", "{sample}.{frac}.filtered.narrowPeak"),
        stats = res(D_PEAK, "{sample}", "{sample}.{frac}.blacklist_stats.tsv"),
        metrics = res(D_METRIC, "09_blacklist.{sample}.{frac}.tsv"),
    wildcard_constraints:
        frac = "|".join(FRACTIONS),
    log:
        os.path.join(LOGS, "{sample}.{frac}.blacklist.log")
    benchmark:
        bench("blacklist", "{sample}.{frac}")
    threads: 1
    resources:
        mem_mb = 2000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        if [ -s "{input.blacklist}" ]; then
            bedtools intersect -v -a "{input.peaks}" -b "{input.blacklist}" > "{output.peaks}"
        else
            echo "[blacklist] 黑名单为空，原样拷贝" > {log}
            cp {input.peaks} {output.peaks}
        fi

        before=$(wc -l < {input.peaks})
        after=$(wc -l < {output.peaks})
        removed=$(awk -v a="$before" -v b="$after" 'BEGIN{{printf "%.2f", (a>0)? (a-b)*100/a : 0}}')

        printf 'before\tkept\tremoved_pct\n%s\t%s\t%s\n' "$before" "$after" "$removed" > {output.stats}

        {{
          printf '09_blacklist\tpeaks_%s_before_blacklist\t%s\tpeaks\t\n' {wildcards.frac} "$before"
          printf '09_blacklist\tpeaks_%s_after_blacklist\t%s\tpeaks\t20k-120k\n' {wildcards.frac} "$after"
          printf '09_blacklist\tblacklist_removed_%s\t%s\t%%\t<1\n' {wildcards.frac} "$removed"
        }} > {output.metrics}
        """


rule frip:
    """⑩ FRiP，两种算法各算一遍。

      A 路  samtools view -c -L        走 htslib 的区间索引
      B 路  bedtools bamtobed|intersect 走完全不同的区间求交实现

    两个数一致，说明 BED 与 BAM 的染色体命名、坐标体系、排序状态都对得上。
    """
    input:
        bam = lambda w: frac_bam(w.sample, w.frac),
        peaks = res(D_PEAK, "{sample}", "{sample}.{frac}.filtered.narrowPeak"),
    output:
        tsv = res(D_FRIP, "{sample}", "{frac}.frip.tsv"),
        metrics = res(D_METRIC, "10_frip.{sample}.{frac}.tsv"),
    params:
        outdir = res(D_FRIP, "{sample}"),
        scripts = SCRIPTS,
    wildcard_constraints:
        frac = "|".join(FRACTIONS),
    log:
        os.path.join(LOGS, "{sample}.{frac}.frip.log")
    benchmark:
        bench("frip", "{sample}.{frac}")
    threads: tcap(4)
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/frip.py \
            --bam {input.bam} --peaks {input.peaks} --label {wildcards.frac} \
            --outdir {params.outdir} --bedtools --threads {threads} 2> {log}

        # 5 列：label  key  value  unit  bench
        awk -F'\\t' -v f={wildcards.frac} '
            $2=="frip_samtools" {{ printf "10_frip\\tfrip_%s\\t%s\\t%s\\t%s\\n", f, $3, $4, $5 }}
            $2=="frip_delta"    {{ printf "10_frip\\tfrip_delta_%s\\t%s\\t%s\\t%s\\n", f, $3, $4, $5 }}
            $2!="frip_samtools" && $2!="frip_delta" {{ printf "10_frip\\t%s_%s\\t%s\\t%s\\t%s\\n", f, $2, $3, $4, $5 }}
        ' {output.tsv} > {output.metrics}
        """


rule fingerprint:
    """⑩ signal-to-noise：**所有样本画在同一张图**上。

    多样本场景下，曲线之间的相对位置比单条曲线的绝对形状更有用 ——
    某个样本明显贴对角线，它的 peak 可信度就要打问号，后面 DiffBind 里
    它贡献的差异也要打折看。
    """
    input:
        bams = lambda w: [res(D_BAM, s, "%s.srt2.bam" % s) for s in SAMPLES],
        bais = lambda w: [res(D_BAM, s, "%s.srt2.bam.bai" % s) for s in SAMPLES],
    output:
        png = res(D_FRIP, "all_samples.plotFingerprint.png"),
        qc = res(D_FRIP, "all_samples.plotFingerprint.qc.tsv"),
    params:
        labels = SAMPLES,
        depth = int(config.get("fingerprint", {}).get("samples", 100000)),
    log:
        logf("fingerprint", tag="all_samples")
    benchmark:
        bench("fingerprint", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        plotFingerprint -b {input.bams} --labels {params.labels} \
            --plotFile "{output.png}" --outQualityMetrics "{output.qc}" \
            --numberOfSamples {params.depth} -p {threads} 2> {log}
        """


rule bamcoverage:
    """⑪ bigWig 信号轨。三个开关都有理由：

      --ignoreDuplicates      PCR 重复会在信号图上造成"假高峰"
      --blackListFileName     着丝粒/端粒/rDNA 高拷贝区同理
      --extendReads           双端数据按真实片段延伸，这才是 ATAC 的信号单位
    """
    input:
        bam = res(D_BAM, "{sample}", "{sample}.srt2.bam"),
        bai = res(D_BAM, "{sample}", "{sample}.srt2.bam.bai"),
        blacklist = blacklist_bed,
    output:
        bw = res(D_COV, "{sample}", "{sample}.bamCoverage.bw"),
    params:
        binsize = config.get("bw", {}).get("bin_size", 10),
        norm = config.get("bw", {}).get("normalize", "CPM"),
        ignore = config.get("bw", {}).get("ignore_for_normalization", ""),
    log:
        logf("bamcoverage")
    benchmark:
        bench("bamcoverage", "{sample}")
    threads: tcap(8)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        bl=""
        if [ -s "{input.blacklist}" ]; then bl="--blackListFileName {input.blacklist}"; fi
        ig=""
        if [ -n "{params.ignore}" ]; then ig="--ignoreForNormalization {params.ignore}"; fi

        bamCoverage -p {threads} --ignoreDuplicates $bl $ig \
            -bs {params.binsize} --normalizeUsing {params.norm} --extendReads \
            -b "{input.bam}" -o "{output.bw}" 2> {log}
        """


rule tss_bed:
    """⑪ 全样本共用的 TSS BED，做一次就够。"""
    input:
        gtf = genes_gtf,
    output:
        bed = res(D_TSS, "genes.tss.bed"),
    params:
        scripts = SCRIPTS,
    log:
        logf("tss_bed", tag="all_samples")
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/tss_prep.py --gtf {input.gtf} --out {output.bed} 2> {log}
        """


rule tss_profile:
    """⑪ 每样本的 TSS 富集曲线 + 富集倍数。"""
    input:
        bw = res(D_COV, "{sample}", "{sample}.bamCoverage.bw"),
        bed = res(D_TSS, "genes.tss.bed"),
    output:
        matrix = res(D_TSS, "{sample}", "{sample}.tss_matrix.gz"),
        pdf = res(D_TSS, "{sample}", "{sample}.tss_profile.pdf"),
        data = res(D_TSS, "{sample}", "{sample}.tss_profile_data.tsv"),
        score = res(D_TSS, "{sample}", "{sample}.tss_score.tsv"),
        metrics = res(D_METRIC, "11_coverage.{sample}.tsv"),
    params:
        flank = config.get("tss", {}).get("flank", 2000),
        bin = config.get("tss", {}).get("bin_size", 25),
        window = config.get("tss", {}).get("score_window", 50),
        norm = config.get("bw", {}).get("normalize", "CPM"),
        scripts = SCRIPTS,
    log:
        logf("tss_profile")
    benchmark:
        bench("tss_profile", "{sample}")
    threads: tcap(8)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        computeMatrix reference-point -S "{input.bw}" -R "{input.bed}" \
            -b {params.flank} -a {params.flank} -bs {params.bin} \
            --referencePoint TSS --missingDataAsZero \
            -p {threads} -o {output.matrix} 2> {log}

        plotProfile -m "{output.matrix}" -o "{output.pdf}" \
            --outFileNameData "{output.data}" \
            --plotTitle "TSS enrichment ({wildcards.sample})" \
            --yAxisLabel "mean coverage ({params.norm})" >> {log} 2>&1

        python3 {params.scripts}/tss_score.py \
            --matrix "{output.matrix}" --flank {params.flank} --window {params.window} \
            --out {output.score} 2>> {log}

        awk -F'\\t' '
            $1=="tss_enrichment_score" {{ printf "11_coverage\\ttss_enrichment_score\\t%s\\tfold\\t>6\\n", $2 }}
            $1=="tss_signal_mean"      {{ printf "11_coverage\\ttss_signal_mean\\t%s\\t\\t\\n", $2 }}
            $1=="flank_signal_mean"    {{ printf "11_coverage\\tflank_signal_mean\\t%s\\t\\t\\n", $2 }}
            $1=="n_tss_regions"        {{ printf "11_coverage\\tn_tss_regions\\t%s\\tgenes\\t\\n", $2 }}
        ' {output.score} > {output.metrics}
        """


rule tss_profile_all:
    """⑪ 所有样本叠加的 TSS profile。

    单样本的 TSS 图只能看"有没有富集"，叠加图能直接看出"哪个样本的富集弱"，
    这比逐个翻 PDF 快得多。
    """
    input:
        bws = lambda w: [res(D_COV, s, "%s.bamCoverage.bw" % s) for s in SAMPLES],
        bed = res(D_TSS, "genes.tss.bed"),
    output:
        matrix = res(D_TSS, "all_samples.tss_matrix.gz"),
        pdf = res(D_TSS, "all_samples.tss_profile.pdf"),
    params:
        flank = config.get("tss", {}).get("flank", 2000),
        bin = config.get("tss", {}).get("bin_size", 25),
        norm = config.get("bw", {}).get("normalize", "CPM"),
        labels = SAMPLES,
    log:
        logf("tss_profile_all", tag="all_samples")
    benchmark:
        bench("tss_profile_all", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        computeMatrix reference-point -S {input.bws} -R "{input.bed}" \
            -b {params.flank} -a {params.flank} -bs {params.bin} \
            --referencePoint TSS --missingDataAsZero \
            -p {threads} -o {output.matrix} 2> {log}

        plotProfile -m "{output.matrix}" -o "{output.pdf}" \
            --plotTitle "TSS enrichment (all samples)" \
            --yAxisLabel "mean coverage ({params.norm})" \
            --samplesLabel {params.labels} --perGroup >> {log} 2>&1
        """
