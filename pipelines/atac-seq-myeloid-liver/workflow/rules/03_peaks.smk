################################################################################
# 03_peaks.smk —— MACS3 call peak（按 peak 路线分开）+ 去黑名单
#
# 参数口径（本项目已定）：
#   -f BAMPE          双末端用真实 fragment，**不要**再传 --shift/--extsize
#                     MACS3 在 BAMPE 下会把这两个参数强行归零，传了也是静默无效
#   --nomodel         同上，BAMPE 不需要模型外推
#   --call-summits    同一大峰里的多个 summit 拆开，后面 motif 的 300 bp 窗才有意义
#   --keep-dup all    上游已经做过 markdup 过滤，这里再按位置去重会把生物学重复
#                     当成 PCR 重复（同一位点独立切口在 ATAC 里是正常的）
#   -q 0.05           narrow；broad 用 --broad-cutoff 0.1
#
# 三条路线只差输入 BAM，其余完全一致 —— 这是它们可比的前提：
#   all  = 全片段，回答"区域开不开放"
#   nfr  = <=147 bp，回答"这里有没有 TF 占位"（核小体-free 片段才落在 TF 上）
#   mono = 148-294 bp，用来核对一个峰是不是被核小体排布撑出来的
################################################################################

wildcard_constraints:
    route = "all|nfr|mono"


rule macs3_narrow:
    input:
        bam = lambda w: ROUTE_BAM[w.route].format(sample=w.sample),
    output:
        peaks = f"{D_PEAK}/{{route}}/{{sample}}/{{sample}}_peaks.narrowPeak",
    params:
        outdir = f"{D_PEAK}/{{route}}/{{sample}}",
        gsize  = EFF_GSIZE,
        qvalue = config["peak"]["narrow_q"],
        name   = "{sample}",
    log:
        f"{D_LOG}/macs3_narrow/{{route}}/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        macs3 callpeak -t {input.bam} -f BAMPE -g {params.gsize} \
                       -n {wildcards.sample} --outdir {params.outdir} \
                       -q {params.qvalue} --nomodel --call-summits --keep-dup all \
                       > {log} 2>&1
        """


rule macs3_broad:
    """Broad peak 只跑 all 路线：broad 的意义是"整段开放域"，NFR/mono 分档对它没有解释力。

    =-= -n 必须与 output 声明的文件名一致 =-=
    MACS3 的命名规则是 `{前缀}_peaks.broadPeak`。output 声明的是
    `{sample}_peaks.broadPeak`，所以 -n 只能写 {sample}；
    写成 {sample}_broad 会产出 `{sample}_broad_peaks.broadPeak`，
    与声明不符 → Snakemake 报 missing output（而且是在跑完之后才报，白等）。
    """
    input:
        bam = lambda w: f"{D_BAM}/{w.sample}.filt.bam",
    output:
        peaks = f"{D_PEAK}/broad/{{sample}}/{{sample}}_peaks.broadPeak",
    params:
        outdir = f"{D_PEAK}/broad/{{sample}}",
        gsize  = EFF_GSIZE,
        qvalue = config["peak"]["broad_q"],
        cutoff = config["peak"]["broad_cutoff"],
    log:
        f"{D_LOG}/macs3_broad/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {params.outdir}
        macs3 callpeak -t {input.bam} -f BAMPE -g {params.gsize} \
                       -n {wildcards.sample} --outdir {params.outdir} \
                       -q {params.qvalue} --nomodel --keep-dup all \
                       --broad --broad-cutoff {params.cutoff} \
                       > {log} 2>&1
        """


rule clean_narrow:
    """去黑名单 + 去非主染色体 + 排序，同时吐一份 3 列 BED 给 consensus 用。

    黑名单必须在 call peak **之后**再剔一次：MACS3 不知道黑名单，着丝粒/端粒
    这些高信号区几乎必然出峰，占 peak 数 0.3%-1%，但会明显拉低 FRiP 的可解释性。

    染色体口径与 filter_bam 共用一份（00_common.smk 的 DROP_CONTIGS / DROP_PATTERNS）：
    精确名用哈希查，正则用逐个 match。hg38 的 _alt/_random/chrUn_ 共 430 个，
    这里如果用 `grep -v`，一个都没匹配上时 grep 会返回 1，配合 pipefail 会让 rule 假失败，
    所以一律在 awk 里用 next 跳过。
    """
    input:
        peaks = f"{D_PEAK}/{{route}}/{{sample}}/{{sample}}_peaks.narrowPeak",
    output:
        peaks = f"{D_PEAK}/{{route}}/{{sample}}/{{sample}}.clean.narrowPeak",
        bed   = f"{D_PEAK}/{{route}}/{{sample}}/{{sample}}.clean.bed",
    params:
        blacklist = BLACKLIST,
        drop = ",".join(DROP_CONTIGS),
        pat  = ",".join(DROP_PATTERNS),
    log:
        f"{D_LOG}/clean_narrow/{{route}}/{{sample}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        bedtools intersect -v -a {input.peaks} -b {params.blacklist} \
          | awk -F'\t' -v drop="{params.drop}" -v pat="{params.pat}" '
                BEGIN {{ n=split(drop,a,","); for (i=1;i<=n;i++) bad[a[i]]=1
                         m=split(pat,p,",") }}
                {{ if ($1 in bad) next
                   for (j=1;j<=m;j++) if ($1 ~ p[j]) next
                   print }}' \
          | sort -k1,1 -k2,2n > {output.peaks}
        cut -f1-3 {output.peaks} > {output.bed}
        wc -l < {output.peaks} > {log}
        """
