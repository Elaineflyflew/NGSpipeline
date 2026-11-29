################################################################################
# 08_diffmotif.smk —— ★ 差异 peak 的 motif 富集（UP / DOWN 分开跑）
#
# 为什么 UP 和 DOWN 要分开：
#   "差异开放"的方向本身就是生物学结论。上调区域富集到的 motif 是"这组条件下
#   被激活的调控因子"，下调区域富集到的是"被关闭的"。混在一起跑，两套 motif
#   互相稀释，最强的那个往往只是数量多的那一侧的。
#
# 和 06_diffbind 一样，这里以目录为产物粒度：对比名由 DiffBind 生成，
# 构建 DAG 时不知道会有几个 <contrast>.UP/DOWN.narrowPeak。
################################################################################

rule diffmotif:
    """★ UP / DOWN 各自 findMotifsGenome。

    HOMER 在 <10 个区域上给出的富集没有统计意义，直接跳过并在日志里说明原因 ——
    比硬跑出一个 p=1e-2、只有 3 个区域的"显著 motif"安全得多。
    """
    input:
        db = directory(res(D_DIFFBIND)),
    output:
        outdir = directory(res(D_DIFFMOTIF)),
        metrics = res(D_METRIC, "25_diffmotif.tsv"),
    params:
        outdir = res(D_DIFFMOTIF),
        db = res(D_DIFFBIND),
        size = int(config.get("motif", {}).get("size", 200)),
        genome = homer_genome,
        known_motifs = homer_known_motifs,
        denovo = bool(config.get("motif", {}).get("denovo", False)),
        topn = int(config.get("diffmotif", {}).get("topn", 2000)),
        min_regions = int(config.get("diffmotif", {}).get("min_regions", 10)),
        scripts = SCRIPTS,
        mt = min(int(config.get("motif", {}).get("threads", 8)), THREADS),
    log:
        logf("diffmotif", tag="all_samples")
    benchmark:
        bench("diffmotif", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 16000
    conda:
        "../envs/homer.yaml"
    shell:
        """
        mkdir -p {params.outdir}
        dn="-nomotif"
        [ "{params.denovo}" = "True" ] && dn=""

        shopt -s nullglob
        : > {output.metrics}
        npair=0
        for f in {params.db}/*.UP.narrowPeak {params.db}/*.DOWN.narrowPeak; do
            [ -s "$f" ] || continue
            slug=$(basename "$f" .narrowPeak)          # <contrast>.UP
            dir="{params.outdir}/$slug"

            n=$(wc -l < "$f")
            if [ "$n" -lt {params.min_regions} ]; then
                echo "[diffmotif] $slug 只有 $n 个区域，太少不做 motif" >> {log}
                continue
            fi

            # 只取信号最强的前 topn 个（diff_peaks.py 已按 |log2FC| 降序）
            mkdir -p "$dir"
            head -n {params.topn} "$f" > "$dir/regions.bed"

            echo "[diffmotif] $slug：$n 个区域 → $dir" >> {log}
            findMotifsGenome.pl "$dir/regions.bed" {params.genome} "$dir" \
                -size {params.size} -mask -mknown "{params.known_motifs}" $dn \
                -p {params.mt} >> {log} 2>&1 || echo "[diffmotif] $slug findMotifsGenome 返回非零" >> {log}

            known="$dir/knownResults.txt"
            [ -s "$known" ] || continue
            best=$(awk -F'\\t' 'NR==2{{print $1}}' "$known")
            nmotif=$(awk 'END{{print NR-1}}' "$known")

            python3 {params.scripts}/motif_top.py \
                --known "$known" --out "$dir/top_motifs.tsv" --top 15 >> {log} 2>&1 || true

            printf '25_diffmotif\\ttop_motif\\t%s\\t\\t\\n' "${{best:-NA}}" >> {output.metrics}
            printf '25_diffmotif\\tn_motifs\\t%s\\tmotifs\\t\\n' "${{nmotif:-NA}}" >> {output.metrics}
            npair=$(( npair + 1 ))
        done

        if [ "$npair" -eq 0 ]; then
            echo "[diffmotif] 没有可用的 UP/DOWN peak（差异 peak 太少），跳过" >> {log}
        fi
        printf '25_diffmotif\\tdiffmotif_groups\\t%s\\tgroups\\t\\n' "$npair" >> {output.metrics}
        """
