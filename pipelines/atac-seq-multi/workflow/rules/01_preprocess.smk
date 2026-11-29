################################################################################
# 01_preprocess.smk —— ① FastQC ② fastp + 清洗后复检
#
# 多样本的 QC 不是"每个样本都过一遍"就完了：真正的价值在横向比较。
# 某个样本 reads 只有别人一半、GC 明显偏、或者保留率 60% 而其他 95%，
# 后面的差异分析就要打问号 —— 那可能是建库质量差异，不是生物学差异。
# 横向对比在 ⑩ 的 multi_qc 表里做，这里只负责把每样本的指标落下来。
################################################################################

rule fastqc_raw:
    """① 原始数据质检。

    --noextract 只留 zip + html：多样本时每个样本两个 zip，解开就是
    N×2 个目录、几千个文件，ls 都卡。指标从 zip 里直接读，不需要解压。
    """
    input:
        r1 = res(D_INPUT, "{sample}_R1.fastq.gz"),
        r2 = res(D_INPUT, "{sample}_R2.fastq.gz"),
    output:
        html1 = res(D_QC, "{sample}", "{sample}_R1_fastqc.html"),
        html2 = res(D_QC, "{sample}", "{sample}_R2_fastqc.html"),
        zip1 = res(D_QC, "{sample}", "{sample}_R1_fastqc.zip"),
        zip2 = res(D_QC, "{sample}", "{sample}_R2_fastqc.zip"),
        metrics = res(D_METRIC, "01_fastqc.{sample}.tsv"),
    params:
        outdir = res(D_QC, "{sample}"),
    log:
        logf("fastqc_raw")
    benchmark:
        bench("fastqc_raw", "{sample}")
    threads: tcap(4)
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        fastqc -t {threads} --noextract --outdir {params.outdir} {input.r1} {input.r2} 2> {log}

        # fastqc_data.txt 在 zip 里，用 unzip -p 直接读，不解压
        z={output.zip1}
        n=$(unzip -p "$z" '*/fastqc_data.txt' | awk -F'\\t' '$1=="Total Sequences"{{print $2; exit}}')
        gc=$(unzip -p "$z" '*/fastqc_data.txt' | awk -F'\\t' '$1=="%GC"{{print $2; exit}}')

        {{
          printf '01_fastqc\ttotal_sequences\t%s\treads\t\n' "${{n:-NA}}"
          printf '01_fastqc\tgc_content\t%s\t%%\t40-55\n' "${{gc:-NA}}"
        }} > {output.metrics}
        """


rule fastp:
    """② 修剪 + 清洗后复检。

    ATAC 的两个注意点：
      · 不开 --trim_poly_g：非 NovaSeq 建库没有 polyG 偏好，开了会误削真实碱基
      · -q 不压到 20 以上：Tn5 插入位点附近的低质量碱基被削掉，切割位点会偏移
    """
    input:
        r1 = res(D_INPUT, "{sample}_R1.fastq.gz"),
        r2 = res(D_INPUT, "{sample}_R2.fastq.gz"),
    output:
        o1 = res(D_TRIM, "{sample}", "{sample}.clean_R1.fastq.gz"),
        o2 = res(D_TRIM, "{sample}", "{sample}.clean_R2.fastq.gz"),
        json = res(D_TRIM, "{sample}", "{sample}.fastp.json"),
        html = res(D_TRIM, "{sample}", "{sample}.fastp.html"),
        metrics = res(D_METRIC, "02_fastp.{sample}.tsv"),
    params:
        extra = config.get("fastp", {}).get(
            "extra", "--detect_adapter_for_pe -q 15 -u 40 -l 30"),
        scripts = SCRIPTS,
    log:
        logf("fastp")
    benchmark:
        bench("fastp", "{sample}")
    threads: tcap(8)
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        fastp -i {input.r1} -I {input.r2} -o {output.o1} -O {output.o2} \
              {params.extra} -w {threads} -j {output.json} -h {output.html} 2> {log}

        python3 {params.scripts}/fastp_stats.py \
            --json {output.json} --out {output.metrics} --step 02_fastp
        """


rule fastqc_clean:
    """② 清洗后复检。和原始数据放同一棵树下（01_fastqc/clean/<sample>/），
    报告里两列并排对比才方便。"""
    input:
        r1 = res(D_TRIM, "{sample}", "{sample}.clean_R1.fastq.gz"),
        r2 = res(D_TRIM, "{sample}", "{sample}.clean_R2.fastq.gz"),
    output:
        html1 = res(D_QC, "clean", "{sample}", "{sample}_clean_R1_fastqc.html"),
        html2 = res(D_QC, "clean", "{sample}", "{sample}_clean_R2_fastqc.html"),
    params:
        outdir = res(D_QC, "clean", "{sample}"),
    log:
        logf("fastqc_clean")
    benchmark:
        bench("fastqc_clean", "{sample}")
    threads: tcap(4)
    resources:
        mem_mb = 4000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        fastqc -t {threads} --noextract --outdir {params.outdir} {input.r1} {input.r2} 2> {log}
        """
