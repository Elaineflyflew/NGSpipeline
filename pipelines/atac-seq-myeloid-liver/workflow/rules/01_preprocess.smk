################################################################################
# 01_preprocess.smk —— FastQC + fastp
#
# 这里刻意不做"质控通过才继续"的硬门槛：4 个样本里挑不出更好的替代品，
# 把低质量样本直接掐掉只会让 n=2 vs 2 变成 n=1 vs 1。质量判断放到报告里，
# 由人决定要不要弃样本（09_report 的 PASS/WARN）。
################################################################################

rule fastqc_raw:
    """原始数据 FastQC。

    必须用 --outdir，不能用 -o：本机 FastQC 是 v0.13.0，0.13 起把短参数 -o 去掉了，
    写成 -o 会直接 `fastqc: error: unrecognized arguments: -o` 并以非零码退出
    （四个样本会一起挂，而且因为输出目录是 directory()，报错信息里看不出是参数问题）。

    输出用 directory()：fastp/trim 之后文件名会变（_R1.fastq.gz → _R1.trim.fastq.gz），
    写死 html 名在换数据时会立刻报 MissingOutput，用目录粒度最省事。
    """
    input:
        r1 = lambda w: SAMPLE_FQ[w.sample][0],
        r2 = lambda w: SAMPLE_FQ[w.sample][1],
    output:
        directory(f"{D_QC}/fastqc_raw/{{sample}}"),
    log:
        f"{D_LOG}/fastqc_raw/{{sample}}.log",
    threads: 2
    resources:
        mem_mb = 2000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {output} {D_QC}/fastqc_raw
        fastqc -t {threads} --outdir {output} {input.r1} {input.r2} > {log} 2>&1
        """


rule fastp_trim:
    """接头 + 低质量裁剪；保留短片段（ATAC 的 NFR 信号就在 100 bp 以下）。"""
    input:
        r1 = lambda w: SAMPLE_FQ[w.sample][0],
        r2 = lambda w: SAMPLE_FQ[w.sample][1],
    output:
        r1 = f"{D_TRIM}/{{sample}}_R1.trim.fastq.gz",
        r2 = f"{D_TRIM}/{{sample}}_R2.trim.fastq.gz",
        html = f"{D_QC}/fastp/{{sample}}.html",
        json = f"{D_QC}/fastp/{{sample}}.json",
    params:
        extra = config["trim"]["fastp_extra"],
    log:
        f"{D_LOG}/fastp/{{sample}}.log",
    threads: 4
    resources:
        mem_mb = 4000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_TRIM} {D_QC}/fastp
        fastp -w {threads} \
              -i {input.r1} -I {input.r2} \
              -o {output.r1} -O {output.r2} \
              -h {output.html} -j {output.json} \
              {params.extra} > {log} 2>&1
        """


rule fastqc_clean:
    input:
        r1 = f"{D_TRIM}/{{sample}}_R1.trim.fastq.gz",
        r2 = f"{D_TRIM}/{{sample}}_R2.trim.fastq.gz",
    output:
        directory(f"{D_QC}/fastqc_clean/{{sample}}"),
    log:
        f"{D_LOG}/fastqc_clean/{{sample}}.log",
    threads: 2
    resources:
        mem_mb = 2000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {output} {D_QC}/fastqc_clean
        fastqc -t {threads} --outdir {output} {input.r1} {input.r2} > {log} 2>&1
        """
