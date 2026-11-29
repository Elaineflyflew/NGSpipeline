################################################################################
# 06_diffbind.smk —— ★ DiffBind 差异可及性 + 差异 peak 拆分 + 火山图
#
# 这一步是多样本流程和单样本流程的分水岭：
#   单样本只能说"这个样本哪里开放"
#   多样本 + DiffBind 才能说"两组之间哪里差异开放，差多少，有多显著"
#
# 为什么固定 consensus peak 集：
#   各样本各用自己的 peak 时，每个样本只在自己有 peak 的区域有计数，其他区域
#   是 NA；DiffBind 会用 summits 模式补，但那会把区域边界重新定义一遍，不同
#   运行之间结果不可复现。固定 consensus 集，所有样本在同一批区域上数 reads。
#
# ── 为什么这一条 rule 干了三件事（R + 切 UP/DOWN + 火山图）──
# 差异对比的名字由 DiffBind 自己生成（dba.show 的 rownames，形如
# "HCV vs Mock"），构建 DAG 时无法预知最终 slug 是 hcv_vs_mock 还是别的。
# 与其用 checkpoint 让 DAG 在运行中才长出来（--dag / --dry-run 都看不全），
# 不如把这三步合成一条 rule、以目录为产物粒度 —— 和 bash 流程的
# stage_diffbind 完全对应，DAG 始终是完整、可预览的。
# 代价是这条 rule 内部不再细分 job；对一次跑几分钟的步骤，这个代价可以接受。
################################################################################

rule diffbind_sheet:
    """把 sample sheet 翻成 DiffBind 认识的列名。

    列名是 DiffBind 规定的，不能改：
        SampleID  Condition  Replicate  bamReads  Peaks  PeakCaller
    Condition 就是分组 —— 这正是多样本流程必须配 group 的原因。
    """
    output:
        csv = res(D_INPUT, "diffbind_sample_sheet.csv"),
    params:
        rows = [(s, GROUP_OF[s], REP_OF[s],
                 res(D_BAM, s, "%s.srt2.bam" % s),
                 res(D_PEAK, s, "%s.all.filtered.narrowPeak" % s))
                for s in SAMPLES],
    log:
        logf("diffbind_sheet", tag="all_samples")
    run:
        with open(output.csv, "w") as fh:
            fh.write("SampleID,Condition,Replicate,bamReads,Peaks,PeakCaller\n")
            for sid, cond, rep, bam, peaks in params.rows:
                fh.write("%s,%s,%s,%s,%s,narrow\n" % (sid, cond, rep, bam, peaks))
        print("[diffbind] 样本表 → %s（%d 个样本，%d 个分组）"
              % (output.csv, len(params.rows), len(GROUPS)))


rule diffbind:
    """★ 差异可及性分析。

    dba.count(summits=FALSE)：不要重新定义 peak 中心，否则区域边界会随样本变化
    dba.report(th=1)：不过滤，全量交给下游按 --fdr / --lfc 切 ——
        报告里要展示"换个 FDR 会剩多少"，所以阈值不能在这里定死
    """
    input:
        sheet = res(D_INPUT, "diffbind_sample_sheet.csv"),
        consensus = res(D_CONS, "consensus.bed"),
        bams = lambda w: [res(D_BAM, s, "%s.srt2.bam" % s) for s in SAMPLES],
        bais = lambda w: [res(D_BAM, s, "%s.srt2.bam.bai" % s) for s in SAMPLES],
    output:
        outdir = directory(res(D_DIFFBIND)),
        metrics = res(D_METRIC, "22_diffbind.tsv"),
    params:
        outdir = res(D_DIFFBIND),
        method = config.get("diffbind", {}).get("method", "DESeq2"),
        fdr = float(config.get("diffbind", {}).get("fdr", 0.05)),
        lfc = float(config.get("diffbind", {}).get("lfc", 1.0)),
        min_members = int(config.get("diffbind", {}).get("min_members", 2)),
        rscript = config.get("rscript", "Rscript"),
        scripts = SCRIPTS,
    log:
        logf("diffbind", tag="all_samples")
    benchmark:
        bench("diffbind", "all_samples")
    threads: tcap(8)
    resources:
        mem_mb = 16000
    conda:
        "../envs/diffbind.yaml"
    shell:
        """
        mkdir -p {params.outdir}

        {params.rscript} {params.scripts}/diffbind.R \
            --sheet {input.sheet} --outdir {params.outdir} \
            --method {params.method} --fdr {params.fdr} --lfc {params.lfc} \
            --consensus {input.consensus} \
            --min-members {params.min_members} 2> {log}

        # 每个对比切 UP / DOWN + 画火山图。
        # 文件名是 slug 化的，真实对比名从 diffbind_contrasts.tsv 里找回来。
        shopt -s nullglob
        for rep in {params.outdir}/*.report.tsv; do
            slug=$(basename "$rep" .report.tsv)
            contrast=$(awk -F'\\t' -v s="$slug" '
              function slugify(x,  y) {{
                y = tolower(x); gsub(/[^a-z0-9]+/, "_", y); gsub(/^_+|_+$/, "", y); return y
              }}
              NR > 1 && slugify($1) == s {{ print $1; exit }}' \
              {params.outdir}/diffbind_contrasts.tsv 2>/dev/null)
            [ -n "$contrast" ] || contrast="$slug"

            python3 {params.scripts}/diff_peaks.py \
                --report "$rep" --outdir {params.outdir} --contrast "$slug" \
                --fdr {params.fdr} --lfc {params.lfc} >> {log} 2>&1

            python3 {params.scripts}/volcano.py \
                --diff {params.outdir}/"$slug".diff.tsv \
                --out {params.outdir}/"$slug".volcano.png \
                --title "$contrast" --fdr {params.fdr} --lfc {params.lfc} >> {log} 2>&1 \
                || echo "[volcano] $slug 画不出来（多半是没装 matplotlib），不影响结果表" >> {log}
        done

        # 指标：每个对比的 UP / DOWN / 检验总数
        : > {params.outdir}/.metrics.tmp
        for f in {params.outdir}/*.stats.tsv; do
            slug=$(basename "$f" .stats.tsv)
            up=$(awk -F'\\t' '$1=="up_peaks"{{print $2}}' "$f")
            down=$(awk -F'\\t' '$1=="down_peaks"{{print $2}}' "$f")
            tested=$(awk -F'\\t' '$1=="tested_peaks"{{print $2}}' "$f")
            printf '22_diffbind\\tup_peaks\\t%s\\tpeaks\\t\\n' "${{up:-NA}}" >> {params.outdir}/.metrics.tmp
            printf '22_diffbind\\tdown_peaks\\t%s\\tpeaks\\t\\n' "${{down:-NA}}" >> {params.outdir}/.metrics.tmp
            printf '22_diffbind\\ttested_peaks\\t%s\\tpeaks\\t\\n' "${{tested:-NA}}" >> {params.outdir}/.metrics.tmp
        done
        mv {params.outdir}/.metrics.tmp {output.metrics}
        """
