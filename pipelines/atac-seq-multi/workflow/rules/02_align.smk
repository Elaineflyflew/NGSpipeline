################################################################################
# 02_align.smk —— ③ 比对 ④ 过滤 ⑤ Tn5 校正 ⑥ 重排 ⑦ 片段分箱
#
# ③ 的产物是 raw.bam（全部比对上的 reads，**未过滤**），不是 srt.bam。
# 为什么多留这一层：
#   · chrM 占比只能在过滤前算 —— 过滤后 chrM 已经没了，回头再想算就没数据
#   · 过滤前后 reads 数的差值就是"被丢弃的比例"，这是判断 MAPQ 阈值是否
#     过严的唯一依据
#   · ④ 重跑时不用重新比对
# 代价是每样本多一份 BAM（20M reads 约 1.5 GB）。
################################################################################

rule bowtie2:
    """③ 比对。

    --local 允许局部比对（reads 常在低复杂度处截断），--very-fast-local 提速；
    -X 2000 容纳跨多个核小体的长片段。
    """
    input:
        r1 = res(D_TRIM, "{sample}", "{sample}.clean_R1.fastq.gz"),
        r2 = res(D_TRIM, "{sample}", "{sample}.clean_R2.fastq.gz"),
    output:
        bam = res(D_ALN, "{sample}", "{sample}.raw.bam"),
        bai = res(D_ALN, "{sample}", "{sample}.raw.bam.bai"),
        txt = res(D_ALN, "{sample}", "{sample}.bowtie2.txt"),
        metrics = res(D_METRIC, "03_bowtie2.{sample}.tsv"),
    params:
        opts = config.get("bowtie2", {}).get(
            "extra", "--local --very-fast-local --no-mixed --no-discordant --phred33"),
        insert_max = config.get("bowtie2", {}).get("insert_max", 2000),
        index = bowtie2_index,
        keep_sam = bool(config.get("keep_sam", False)),
        mem = config.get("sort_mem", "2G"),
        tmpdir = res(D_ALN, "{sample}"),
    log:
        logf("bowtie2")
    benchmark:
        bench("bowtie2", "{sample}")
    threads: tcap(16)
    resources:
        mem_mb = 12000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        if [ "{params.keep_sam}" = "True" ]; then
            bowtie2 {params.opts} -X {params.insert_max} -p {threads} \
                -x {params.index} -1 {input.r1} -2 {input.r2} \
                --rg-id {wildcards.sample} --rg SM:{wildcards.sample} \
                --rg PL:ILLUMINA -S {params.tmpdir}/{wildcards.sample}.sam 2> {output.txt}
            samtools sort -@ {threads} -m {params.mem} \
                -T {params.tmpdir}/.tmp_{wildcards.sample} \
                -o {output.bam} {params.tmpdir}/{wildcards.sample}.sam
        else
            # 直接管道进 sort：少落一份 SAM，多样本时省下的空间很可观
            bowtie2 {params.opts} -X {params.insert_max} -p {threads} \
                -x {params.index} -1 {input.r1} -2 {input.r2} \
                --rg-id {wildcards.sample} --rg SM:{wildcards.sample} \
                --rg PL:ILLUMINA 2> {output.txt} \
                | samtools sort -@ {threads} -m {params.mem} \
                    -T {params.tmpdir}/.tmp_{wildcards.sample} -o {output.bam} -
        fi
        samtools index -@ {threads} {output.bam}

        rate=$(awk '/overall alignment rate/ {{gsub(/%/,"",$1); print $1; exit}}' {output.txt})
        # idxstats 每行：contig  length  mapped  unmapped
        # 用 awk 一次扫完，比 grep chrM 稳（chrM_alt 不会被误算）
        counts=$(samtools idxstats {output.bam} \
                 | awk -F'\\t' '$1=="*"{{next}} {{t+=$3; if($1=="chrM") m+=$3}} END{{printf "%d %d", t, m+0}}')
        total=$(echo $counts | cut -d' ' -f1)
        chrm=$(echo $counts | cut -d' ' -f2)
        frac=$(awk -v m="$chrm" -v t="$total" 'BEGIN{{printf "%.4f", (t>0)? m/t : 0}}')

        {{
          printf '03_bowtie2\toverall_alignment_rate\t%s\t%%\t>95\n' "${{rate:-NA}}"
          printf '03_bowtie2\tchrm_reads\t%s\treads\t\n' "$chrm"
          printf '03_bowtie2\tchrm_fraction\t%s\tratio\t<0.05\n' "$frac"
        }} > {output.metrics}
        """


rule bam_filter:
    """④ MAPQ≥20 + 去 chrM/组装碎片 + 排序 + 索引。

    用 samtools 的过滤表达式而不是 grep：grep 会误伤 read name，
    也拦不住 chrUn*/random 这些同样该丢的 contig。
    """
    input:
        bam = res(D_ALN, "{sample}", "{sample}.raw.bam"),
        bai = res(D_ALN, "{sample}", "{sample}.raw.bam.bai"),
    output:
        bam = res(D_BAM, "{sample}", "{sample}.srt.bam"),
        bai = res(D_BAM, "{sample}", "{sample}.srt.bam.bai"),
        flagstat = res(D_BAM, "{sample}", "{sample}.srt.flagstat.txt"),
        stats = res(D_BAM, "{sample}", "{sample}.srt.stats.txt"),
        metrics = res(D_METRIC, "04_bam_filter.{sample}.tsv"),
    params:
        expr = contig_filter(),
        mapq = MAPQ,
        mem = config.get("sort_mem", "2G"),
        tmpdir = res(D_BAM, "{sample}"),
    log:
        logf("bam_filter")
    benchmark:
        bench("bam_filter", "{sample}")
    threads: tcap(16)
    resources:
        mem_mb = 16000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        samtools view -@ {threads} -b -q {params.mapq} -e '{params.expr}' {input.bam} \
            | samtools sort -@ {threads} -m {params.mem} -T {params.tmpdir}/.tmp4_{wildcards.sample} \
                -o {output.bam} -
        samtools index -@ {threads} {output.bam}
        samtools flagstat -@ {threads} {output.bam} > {output.flagstat}
        samtools stats  -@ {threads} {output.bam} > {output.stats}

        # "20000000 + 0 in total (QC-passed reads + QC-failed reads)"
        # properly paired 的百分号位置随版本变，所以扫第一个含 % 的字段
        total=$(awk '$2=="+" && $5=="total" {{print $1; exit}}' {output.flagstat})
        pp=$(awk '/properly paired/ {{
                    for (i = 1; i <= NF; i++)
                      if ($i ~ /%/) {{ gsub(/[()%]/, "", $i); print $i; exit }}
                  }}' {output.flagstat})
        dup=$(awk '$4=="duplicates" {{print $1; exit}}' {output.flagstat})
        ins=$(awk -F'\\t' '$1=="SN" && index($2,"insert size average:")==1 {{print $3; exit}}' {output.stats})
        duppct=$(awk -v d="${{dup:-0}}" -v t="${{total:-0}}" 'BEGIN{{printf "%.2f", (t>0? d*100/t : 0)}}')

        {{
          printf '04_bam_filter\treads_after_filter\t%s\treads\t\n' "${{total:-NA}}"
          printf '04_bam_filter\tproper_pair_rate\t%s\t%%\t>80\n' "${{pp:-NA}}"
          printf '04_bam_filter\tduplicates_flagged\t%s\t%%\t\n' "$duppct"
          # 本流程不做 markdup（MACS2 用 --keep-dup all），flagstat 的 duplicates 恒为 0。
          # 报成 0% 会被读成"没有重复"，所以显式 NA，真实水平看 ② 的 fastp 估计值。
          printf '04_bam_filter\tduplicate_rate\tNA\t%%\t\n'
          printf '04_bam_filter\tinsert_size_mean\t%s\tbp\t150-500\n' "${{ins:-NA}}"
        }} > {output.metrics}
        """


rule atac_shift:
    """⑤ Tn5 末端校正：5' 端 +4 / 3' 端 −5。

    这一步只改坐标，不改 TLEN —— 所以 ⑦ 的分箱仍然反映真实片段长度。
    """
    input:
        bam = res(D_BAM, "{sample}", "{sample}.srt.bam"),
        bai = res(D_BAM, "{sample}", "{sample}.srt.bam.bai"),
    output:
        bam = res(D_BAM, "{sample}", "{sample}.shift.bam"),
    params:
        flag = "--ATACshift" if config.get("atac_shift", True) else "",
        # deeptools 每线程开一个临时 BAM，线程数超过文件句柄上限会 Too many open files
        sieve_threads = min(int(config.get("sieve_threads", 16)), THREADS),
    log:
        logf("atac_shift")
    benchmark:
        bench("atac_shift", "{sample}")
    threads: tcap(16)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        alignmentSieve -p {params.sieve_threads} {params.flag} \
            -b {input.bam} -o {output.bam} 2> {log}
        """


rule resort:
    """⑥ 重排 + 建索引。

    alignmentSieve 只保留前 11 个字段，且坐标挪动后顺序不再有序 ——
    不重排直接建索引会得到错误的区间树，后面所有区间查询都会错。
    """
    input:
        bam = res(D_BAM, "{sample}", "{sample}.shift.bam"),
    output:
        bam = res(D_BAM, "{sample}", "{sample}.srt2.bam"),
        bai = res(D_BAM, "{sample}", "{sample}.srt2.bam.bai"),
        metrics = res(D_METRIC, "06_resort.{sample}.tsv"),
    params:
        mem = config.get("sort_mem", "2G"),
        tmpdir = res(D_BAM, "{sample}"),
    log:
        logf("resort")
    benchmark:
        bench("resort", "{sample}")
    threads: tcap(16)
    resources:
        mem_mb = 16000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        samtools sort -@ {threads} -m {params.mem} -T {params.tmpdir}/.tmp6_{wildcards.sample} \
            -o {output.bam} {input.bam}
        samtools index -@ {threads} {output.bam}

        # 字段数必须是 11：少一个说明 tag 被丢，bedtools / HOMER 读不出链方向。
        # head 提前关管道会让 samtools 收到 SIGPIPE，所以要兜住。
        nf=$(samtools view {output.bam} 2>/dev/null | head -n 1 | awk '{{print NF}}' || true)

        printf '06_resort\tbam_field_count\t%s\tfields\t11-11\n' "${{nf:-0}}" > {output.metrics}
        printf '06_resort\treads_after_shift\t%s\treads\t\n' \
            $(samtools view -c {output.bam}) >> {output.metrics}
        """


rule frag_bin:
    """⑦ 按 |TLEN| 分 NFR / 单核小体 / 多核小体。

    必须在已偏移的 srt2.bam 上分：147 bp 阈值对应"缠一个核小体"，
    偏移把两端各挪了 4–5 bp，用未偏移的 BAM 分档会让 NFR 档系统性偏少。

    多样本下这一步的用处是横向看 NFR 占比：某个样本 NFR 明显偏低，通常是
    消化不足或细胞状态差 —— 它 peak 数偏少的原因就找到了，而不是"生物学差异"。
    """
    input:
        bam = res(D_BAM, "{sample}", "{sample}.srt2.bam"),
        bai = res(D_BAM, "{sample}", "{sample}.srt2.bam.bai"),
    output:
        nfr = res(D_BAM, "{sample}", "{sample}_nucleosome_free.bam"),
        nfr_bai = res(D_BAM, "{sample}", "{sample}_nucleosome_free.bam.bai"),
        mono = res(D_BAM, "{sample}", "{sample}_mono_nucleosome.bam"),
        mono_bai = res(D_BAM, "{sample}", "{sample}_mono_nucleosome.bam.bai"),
        poly = res(D_BAM, "{sample}", "{sample}_multi_nucleosome.bam"),
        poly_bai = res(D_BAM, "{sample}", "{sample}_multi_nucleosome.bam.bai"),
        hist = res(D_FRAG, "{sample}", "{sample}.fragsize_hist.tsv"),
        stats = res(D_FRAG, "{sample}", "{sample}.fragbin_stats.tsv"),
        png = res(D_FRAG, "{sample}", "{sample}.fragsize_dist.png"),
        metrics = res(D_METRIC, "07_fragbin.{sample}.tsv"),
    params:
        nfr_max = config.get("tlen", {}).get("nfr_max", 147),
        mono_max = config.get("tlen", {}).get("mono_max", 294),
        outdir = res(D_FRAG, "{sample}"),
        bamdir = res(D_BAM, "{sample}"),
        scripts = SCRIPTS,
    log:
        logf("frag_bin")
    benchmark:
        bench("frag_bin", "{sample}")
    threads: tcap(8)
    resources:
        mem_mb = 8000
    conda:
        "../envs/atac.yaml"
    shell:
        """
        python3 {params.scripts}/frag_bin.py \
            --bam {input.bam} --outdir {params.outdir} --bamdir {params.bamdir} \
            --sample {wildcards.sample} \
            --nfr-max {params.nfr_max} --mono-max {params.mono_max} \
            --threads {threads} 2> {log}

        awk -F'\\t' 'NR>1 {{
            printf "07_fragbin\\t%s_fragments\\t%s\\tfragments\\t\\n", $1, $2
            printf "07_fragbin\\t%s_fraction\\t%s\\tratio\\t%s\\n", $1, $3, \
                   ($1=="nfr" ? ">0.30" : ($1=="mono" ? "0.20-0.40" : ""))
            printf "07_fragbin\\t%s_median_length\\t%s\\tbp\\t\\n", $1, $5
        }}' {output.stats} > {output.metrics}
        """
