################################################################################
# 07_annot.smk —— ⑫ consensus peak 注释  ⑬ consensus peak motif 富集
#
# 注释对象是 **consensus peak**，不是某个样本自己的 peak。原因：
#   "这组差异 peak 落在启动子还是增强子"是组水平的结论，用单样本的 peak 集
#   回答不了。consensus 集是所有样本共享的口径，注释结果才能和 ⑫ 的差异表对上。
#
# 判读要点：ATAC 的 peak 应该以 distal intergenic + intron 为主（合计 50–70%），
# promoter 20–35%。promoter 超过 60% 通常是 TSS 附近高信号把 peak 全吸过去了。
################################################################################

rule annotate_peaks:
    """⑫ HOMER 注释 consensus peak。"""
    input:
        bed = res(D_CONS, "consensus.bed"),
    output:
        txt = res(D_ANN, "all", "annotated_peaks.txt"),
        annstats = res(D_ANN, "all", "annostats.txt"),
        dist = res(D_ANN, "all", "annotation_distribution.tsv"),
        png = res(D_ANN, "all", "annotation_distribution.png"),
        metrics = res(D_METRIC, "23_annotate.tsv"),
    params:
        genome = homer_genome,
        outdir = res(D_ANN, "all"),
        scripts = SCRIPTS,
    log:
        logf("annotate_peaks", tag="all_samples")
    benchmark:
        bench("annotate_peaks", "all_samples")
    threads: tcap(4)
    resources:
        mem_mb = 8000
    conda:
        "../envs/homer.yaml"
    shell:
        """
        annotatePeaks.pl "{input.bed}" {params.genome} \
            -annStats "{output.annstats}" > "{output.txt}" 2> {log}

        python3 {params.scripts}/annot_dist.py \
            --annstats {output.annstats} --out {output.dist} --png {output.png} 2>> {log}

        # 注释分布 → 指标。Total 行单独报"注释了多少个 peak"。
        : > {output.metrics}
        while IFS=$'\\t' read -r name count pct; do
            case "$name" in
                annotation|"") continue ;;
                Total|total|TOTAL)
                    printf '23_annotate\\tpeaks_annotated\\t%s\\tpeaks\\t\\n' "$count" >> {output.metrics}
                    continue ;;
            esac
            slug=$(printf '%s' "$name" | tr 'A-Z' 'a-z' | sed 's/[^a-z0-9]\\+/_/g; s/^_//; s/_$//')
            printf '23_annotate\\t%s_pct\\t%s\\t%%\\t\\n' "$slug" "$pct" >> {output.metrics}
            printf '23_annotate\\t%s_count\\t%s\\tpeaks\\t\\n' "$slug" "$count" >> {output.metrics}
        done < {output.dist}
        """


rule motif_consensus:
    """⑬ consensus peak 的 motif 富集。

    为什么按"被多少样本覆盖"排序取 top：
      consensus.bed 只有 3 列，没有信号强度（fold enrichment）可用。但
      membership.tsv 里有"这个区域在几个样本里被 call 到"——被 4 个样本都
      call 到的 peak 比只被 1 个 call 到的更可信，用它排序比随机取合理，
      也比按宽度排序有意义。
    """
    input:
        bed = res(D_CONS, "consensus.bed"),
        membership = res(D_CONS, "membership.tsv"),
    output:
        top = res(D_CONS, "consensus.top.narrowPeak"),
        known = res(D_MOTIF, "consensus", "knownResults.txt"),
        motifs = res(D_MOTIF, "consensus", "top_motifs.tsv"),
        metrics = res(D_METRIC, "24_motif.tsv"),
    params:
        topn = int(config.get("motif", {}).get("topn", 10000)),
        size = int(config.get("motif", {}).get("size", 200)),
        genome = homer_genome,
        known_motifs = homer_known_motifs,
        denovo = bool(config.get("motif", {}).get("denovo", False)),
        outdir = res(D_MOTIF, "consensus"),
        scripts = SCRIPTS,
        mt = min(int(config.get("motif", {}).get("threads", 8)), THREADS),
    log:
        logf("motif_consensus", tag="all_samples")
    benchmark:
        bench("motif_consensus", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 16000
    conda:
        "../envs/homer.yaml"
    shell:
        """
        # membership.tsv：第 4 列 = n_samples，第 1-3 列 = 坐标
        # 按 n_samples 降序、同分按坐标排（保证同一份输入每次取到同一批区域）
        awk -F'\\t' 'NR>1 {{print $4"\\t"$1"\\t"$2"\\t"$3}}' {input.membership} \
            | sort -k1,1nr -k2,2 -k3,3n \
            | head -n {params.topn} \
            | awk -F'\\t' 'BEGIN{{OFS="\\t"}} {{print $2, $3, $4, "consensus_"NR, $1, "."}}' \
            > {output.top}

        dn="-nomotif"
        [ "{params.denovo}" = "True" ] && dn=""

        findMotifsGenome.pl "{output.top}" {params.genome} "{params.outdir}" \
            -size {params.size} -mask -mknown "{params.known_motifs}" $dn \
            -p {params.mt} > {log} 2>&1

        best=$(awk -F'\\t' 'NR==2{{print $1}}' {output.known})
        nmotif=$(awk 'END{{print NR-1}}' {output.known})

        python3 {params.scripts}/motif_top.py \
            --known {output.known} --out {output.motifs} --top 15 2>> {log}

        {{
          printf '24_motif\\ttop_motif_consensus\\t%s\\t\\t\\n' "${{best:-NA}}"
          printf '24_motif\\tconsensus_peaks_for_motif\\t%s\\tpeaks\\t\\n' $(wc -l < {output.top})
          printf '24_motif\\tconsensus_motifs_tested\\t%s\\tpeaks\\t\\n' "${{nmotif:-NA}}"
        }} > {output.metrics}
        """
