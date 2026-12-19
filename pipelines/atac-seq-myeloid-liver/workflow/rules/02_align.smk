################################################################################
# 02_align.smk —— 比对 → 标记重复 → 过滤 → 派生 BAM（shift / 片段分档）
#
# 本流程里同一个样本会同时存在 4 种 BAM，用途严格区分，不要混用：
#
#   {s}.sorted.bam   比对原始（只排序）
#   {s}.markdup.bam  标记重复（不删），dup_rate 从这里统计
#   {s}.filt.bam     去重复 + MAPQ + 去 chrM/黑名单 —— **peak / DiffBind / TOBIAS 都用它**
#   {s}.shift.bam    filt.bam 做 alignmentSieve --ATACshift 后再排序 —— **只用于信号轨**
#   {s}.nf/nfr/mono/poly.bam  按片段长度分档 —— nf 给 footprint，nfr/mono 做对照峰
#
# 为什么 peak 和 TOBIAS 都不用 shift.bam：
#   1) MACS3 -f BAMPE 用的是两条 mate 的**外侧坐标**定义的 fragment，不是单端 5' 起点，
#      再平移 9 bp 只是把峰边界整体缩窄一点，没有信息增益；
#   2) TOBIAS ATACorrect 自带 --read_shift 4 -5（源码默认值），喂 shift 过的 BAM
#      等于平移两次，footprint 会整体偏 9 bp。
#   shift.bam 的唯一用途是把 5' 端挪到 Tn5 切口位置，用于看信号轨和 cut site。
################################################################################

rule bowtie2_align:
    """比对 + 排序。

    =-= 线程要拆，不能两边都写 {threads} =-=
    bowtie2 和 samtools sort 在管道里**同时运行**。两边都写 {threads} 时，
    一个声明 16 线程的 job 实际吃掉 32 核，Snakemake 按 16 调度就会超订：
    多个这样的 job 并行时整机负载翻倍，反而拖慢总时长。
    这里把 threads 切成 bt2（主体）+ sort（4）两部分，和声明值对得上。
    同理 `sort -m` 是**每线程**上限，16 线程写 1G 等于声明 16 GB 却只报 12 GB。
    """
    input:
        r1 = f"{D_TRIM}/{{sample}}_R1.trim.fastq.gz",
        r2 = f"{D_TRIM}/{{sample}}_R2.trim.fastq.gz",
    output:
        bam = f"{D_BAM}/{{sample}}.sorted.bam",
        bai = f"{D_BAM}/{{sample}}.sorted.bam.bai",
    params:
        index = BOWTIE2_INDEX,
        extra = config["align"]["bowtie2_extra"],
    log:
        f"{D_LOG}/bowtie2/{{sample}}.log",
    threads: THREADS
    resources:
        mem_mb = 12000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_BAM} {D_LOG}/bowtie2
        # 线程拆分在 shell 里按 {threads}（调度后的实际值）算：
        # 全局 THREADS 不随 --cores 缩小，用 --cores 8 时仍会按 16 分线程、超订一倍。
        BT2=$(( {threads} > 4 ? {threads} - 4 : 1 ))
        SORT_T=$(( {threads} > 4 ? 4 : 1 ))
        bowtie2 -p "$BT2" -x {params.index} \
                -1 {input.r1} -2 {input.r2} \
                {params.extra} 2> {log} \
          | samtools sort -@ "$SORT_T" -m 512M -o {output.bam} -
        samtools index {output.bam}
        """


rule markdup:
    """samtools markdup 需要 name-sorted + fixmate 的前置步骤，顺序错了会直接报错。

    `-m 512M` 是每个 sort 线程的缓冲上限：16 线程 × 512M ≈ 8 GB，落在声明的
    12 GB 预算内。原来写 `-m 1G` 会到 16 GB，实际超出声明值。
    """
    input:
        bam = f"{D_BAM}/{{sample}}.sorted.bam",
    output:
        bam = f"{D_BAM}/{{sample}}.markdup.bam",
        bai = f"{D_BAM}/{{sample}}.markdup.bam.bai",
    params:
        nsort = f"{D_BAM}/{{sample}}.nsort.bam",
        fix   = f"{D_BAM}/{{sample}}.fixmate.bam",
        csort = f"{D_BAM}/{{sample}}.csort.bam",
    log:
        f"{D_LOG}/markdup/{{sample}}.log",
    threads: THREADS
    resources:
        mem_mb = 12000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_LOG}/markdup
        samtools sort -n -@ {threads} -m 512M -o {params.nsort} {input.bam}
        samtools fixmate -m -@ {threads} {params.nsort} {params.fix}
        samtools sort -@ {threads} -m 512M -o {params.csort} {params.fix}
        samtools markdup -@ {threads} {params.csort} {output.bam} 2> {log}
        samtools index {output.bam}
        rm -f {params.nsort} {params.fix} {params.csort}
        """


rule filter_bam:
    """一次过滤掉：未比对/次级/补充比对、QC-fail、**重复**、非 proper pair、
    低 MAPQ、chrM 及各 scaffold、ENCODE 黑名单。

    =-= FLAG 掩码必须含 0x400（这是曾经的 bug）=-=
    旧写法 `-F 0x904` = 0x4(unmapped) + 0x100(secondary) + 0x800(supplementary)，
    **不含 0x400(duplicate)**。而 markdup 只标记不删，于是重复片段被原样放行，
    一路进入 MACS3（还配了 --keep-dup all）和 TOBIAS。实测 CB02_MGUS 过滤后
    仍残留 2,255,983 条 duplicate read（markdup 共标记 8,124,342 条）。
    ATAC 的 dup 直接反映 PCR 扩增，重复进入 peak calling 会虚增峰高、
    并让 FRiP 偏高 —— 而 FRiP 正是本流程用来判断"数据能不能用"的闸门。

    现在用 0xF04 = 0x4|0x100|0x200|0x400|0x800，即同时排除
    unmapped / secondary / QC-fail / duplicate / supplementary，
    与 ENCODE ATAC pipeline 的过滤口径一致。

    =-= 为什么还要 -f 0x2（proper pair）=-=
    markdup 之前做过 fixmate，只剩 flag 完整的成对记录。要求 proper pair 能挡掉
    "mate 落在另一个 contig"或"方向/距离不合理"的孤立 read，保证计数单位是
    **完整的 fragment** 而不是单条 read —— DiffBind/featureCounts 都按 fragment 计。

    已知残余（诚实记录，不要以为它不存在）：
      1) 两端 MAPQ：**必须显式加 [MQ] 条件**。
         合成测试（一对 read，read1 mapq=40、read2 mapq=5，MQ tag 互为对方）：
             仅 -f 0x2                → 2 条
             加 -q 30                 → **1 条**（只剩 mapq=40 的 read1，产生 orphan）
             加 -q 30 -e '[MQ]>=30'   → 0 条（整对被正确丢弃）
         结论：`-q` 只检查**当前记录**的 MAPQ，不检查 mate。之前在某一个真实样本上
         观察到"加 MQ 条件计数不变"，那只能说明该样本恰好没有这种不对称配对，
         不能反推接口会成对过滤 —— 这是把"没观察到"当成"不存在"，已纠正。
         现在按 fixmate 写入的 MQ tag 补上 mate 侧约束。
         注意：dedup=false 时输入是 sorted.bam（没跑过 fixmate，没有 MQ tag），
         那种情况下加 [MQ] 会把所有 read 滤光，所以按 dedup 开关决定是否加。
      2) blacklist 造成的孤立 mate：**仍有残余**。`bedtools intersect -v` 按单条
         read 判断，若一端落在黑名单、另一端不在，会留下单条 mate。
         ENCODE hg38 黑名单覆盖基因组 <1%，量级很小，但严格做法要按 QNAME 配对剔除。
         此处不做，改为在日志里输出完整 flagstat 摘要，需要时人工核对。

    三个坑（都踩过，别"优化"回去）：
      1) 逻辑与必须写 `&&`。htslib 的过滤表达式**不认识** `and` / `AND`，
         写了会在解析阶段直接 `Unable to parse expression at ...`。
      2) bedtools 2.31 起删掉了 `-abam`，BAM 输入一律用 `-a`（stdin 也一样）。
      3) 染色体过滤用「精确名 + 正则」两组（见 00_common.smk 的 DROP_EXPR）。
    """
    input:
        bam = (
            f"{D_BAM}/{{sample}}.markdup.bam"
            if config["align"]["dedup"]
            else f"{D_BAM}/{{sample}}.sorted.bam"
        ),
    output:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
        bai = f"{D_BAM}/{{sample}}.filt.bam.bai",
    params:
        mapq = config["align"]["mapq"],
        expr = DROP_EXPR,
        blacklist = BLACKLIST,
        # dedup 关闭时不能带 0x400（那些 BAM 根本没做过标记，掩码无副作用但语义误导）
        flag_mask = 0xF04 if config["align"]["dedup"] else 0xB04,
        # mate 侧 MAPQ 约束：MQ tag 由 fixmate -m 写入，只有 dedup 路径有。
        # 合成测试证明 -q 不会检查 mate，不加这条会留下 orphan。
        mq_expr = "[MQ] >= %d" % config["align"]["mapq"] if config["align"]["dedup"] else "1",
        enforce_dedup = "1" if config["align"]["dedup"] else "0",
    log:
        f"{D_LOG}/filter/{{sample}}.log",
    threads: THREADS
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_LOG}/filter
        VIEW_T=$(( {threads} > 4 ? {threads} - 4 : 1 ))
        SORT_T=$(( {threads} > 4 ? 4 : 1 ))
        samtools view -@ "$VIEW_T" -b -F {params.flag_mask} -f 0x2 \
                       -q {params.mapq} -e '({params.expr}) && ({params.mq_expr})' {input.bam} \
          | bedtools intersect -v -a stdin -b {params.blacklist} \
          | samtools sort -@ "$SORT_T" -m 512M -o {output.bam} -
        samtools index {output.bam}
        {{
          echo "== filt.bam 统计 =="
          echo -n "保留 reads: "; samtools view -c {output.bam}
          DUP=$(samtools view -c -f 0x400 {output.bam})
          echo "其中 duplicate: $DUP"
          echo -n "其中 unmapped（应为 0）: "; samtools view -c -f 0x4 {output.bam}
          echo -n "其中非 proper pair（应为 0）: "; samtools view -c -F 0x6 {output.bam}
          echo -n "chrM reads（应为 0）: "
          samtools idxstats {output.bam} | awk '($1=="chrM"||$1=="MT"){{s+=$3+$4}} END{{print s+0}}'
          echo "== flagstat 摘要（核对 pair 完整性）=="
          samtools flagstat {output.bam}
        }} >> {log} 2>&1
        # 去重路径下 dup 残留必须是 0：只打印不判定等于允许它悄悄漏过去
        if [ "{params.enforce_dedup}" = "1" ]; then
          DUP=$(samtools view -c -f 0x400 {output.bam})
          if [ "$DUP" -ne 0 ]; then
            echo "[filter] 仍有 $DUP 条 duplicate，去重未生效（检查 flag 掩码是否含 0x400）" >&2
            exit 1
          fi
        fi
        """


rule shift_bam:
    """Tn5 切口平移（+4/-5）并强制重排。

    alignmentSieve 改写坐标和 CIGAR 之后只保留 SAM 前 11 个字段，坐标顺序也被打乱，
    直接 samtools index 会建出一个区间索引和实际坐标不匹配的 BAM —— 必须重排。
    末尾校验字段数：11 个字段说明链方向和 mate 信息都在；少字段说明 tag 被丢，
    后续链特异分析会读不到方向。
    """
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
    output:
        bam = f"{D_SHIFT}/{{sample}}.shift.bam",
        bai = f"{D_SHIFT}/{{sample}}.shift.bam.bai",
    params:
        tmp = f"{D_SHIFT}/{{sample}}.unsorted.bam",
    log:
        f"{D_LOG}/shift/{{sample}}.log",
    threads: THREADS
    resources:
        mem_mb = 8000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_SHIFT} {D_LOG}/shift
        # =-= 先抬高文件描述符上限 =-=
        # deeptools 的 alignmentSieve 会按 --numberOfProcessors 把输出切块，
        # 再用 `samtools cat` 把这些块拼回去。块数越多、同时开着的句柄越多。
        # 启动 shell 的软限若只有 1024（非登录 shell 的默认值），实测直接炸：
        #   [E::hts_open_format] Failed to open file "/tmp/_deeptools_xxx.bam"
        #                                    : Too many open files
        #   SamtoolsError: samtools cat: fail to open file ... Too many open files
        # 报错落在 /tmp 的临时文件上，很容易被误判成磁盘或路径问题。
        # 这里先尝试抬到硬上限（不改硬限，只把软限顶满），失败就安静继续。
        ulimit -n 65535 2>/dev/null || true
        # 清理上次失败留下的分块残留（<sample>.shift.bam.tmp.0000.bam 这类），
        # 它们是 deeptools 的中间产物，Snakemake 不跟踪，会白占几百 MB。
        # 注意：shell 字符串里的注释同样会被 Snakemake 做变量替换，
        # 注释里不能出现花括号包住的字段名，否则解析期就报 NameError。
        rm -f {D_SHIFT}/{wildcards.sample}.shift.bam.tmp.*.bam
        SORT_T=$(( {threads} > 4 ? 4 : 1 ))
        # --numberOfProcessors 也跟着收到 SORT_T：这一步是 I/O 密集，
        # 16 个分块并不会更快，只会成倍消耗句柄。
        alignmentSieve --numberOfProcessors "$SORT_T" --ATACshift \
                       -b {input.bam} -o {params.tmp} 2> {log}
        samtools sort -@ "$SORT_T" -m 512M -o {output.bam} {params.tmp}
        samtools index {output.bam}
        rm -f {params.tmp}
        set +o pipefail
        nf=$(samtools view {output.bam} | head -n 1 | awk '{{print NF}}')
        if [ "$nf" != "11" ]; then
            echo "[shift] ${{nf}} 个字段（应为 11）：shift 后 tag 被丢，链方向不可用" >&2
            exit 1
        fi
        """


rule frag_classes:
    """按片段长度分四档并各写一个 BAM。

    分档在**未做 Tn5 偏移**的 filt.bam 上按 |TLEN| 分（proper pair 下 TLEN 就等于
    rightmost-leftmost+1，与坐标跨度同义）。147 bp 是 DNA 片段的物理长度，必须在
    未偏移坐标上量：sequence 经过 --ATACshift 会整体短 9 bp，拿 shift.bam 分档
    阈值就错位了。
    """
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
    output:
        nf   = f"{D_FRAG}/{{sample}}.nf.bam",
        nfr  = f"{D_FRAG}/{{sample}}.nfr.bam",
        mono = f"{D_FRAG}/{{sample}}.mono.bam",
        poly = f"{D_FRAG}/{{sample}}.poly.bam",
        tsv  = f"{D_QC}/fragment_class/{{sample}}.tsv",
    params:
        nf_max   = config["fragment"]["footprint_max"],
        nfr_max  = config["fragment"]["nfr_max"],
        mono_max = config["fragment"]["mono_max"],
        outdir   = D_FRAG,
        threads  = THREADS,
    log:
        f"{D_LOG}/frag_classes/{{sample}}.log",
    conda:
        CONDA_ENV
    shell:
        """
        python3 workflow/scripts/frag_classes.py \
            --bam {input.bam} --sample {wildcards.sample} \
            --nf-max {params.nf_max} --nfr-max {params.nfr_max} --mono-max {params.mono_max} \
            --outdir {params.outdir} --qc {output.tsv} --log {log}
        """


rule bw_shift:
    """Tn5 偏移后的信号轨（10 bp bin）：看 cut site、TSS、浏览器截图都用它。"""
    input:
        bam = f"{D_SHIFT}/{{sample}}.shift.bam",
    output:
        bw = f"{D_BW}/{{sample}}.shift.bw",
    log:
        f"{D_LOG}/bw_shift/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 4000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_BW}
        bamCoverage -b {input.bam} -o {output.bw} \
                    --binSize 10 --normalizeUsing CPM --extendReads \
                    -p {threads} > {log} 2>&1
        """


rule bw_cutsite:
    """Tn5 **cut site** 信号（1 bp）：每条 read 只保留 5' 端一个碱基。

    为什么不能拿 bw_shift 代替：
      `bamCoverage --extendReads` 给的是**片段覆盖**——一条 300 bp 的片段让它覆盖的
      300 个碱基各加 1。而 TSS enrichment、footprint 这些判断要的是"酶在哪里切"，
      也就是每条 read 的 5' 端一个碱基。片段覆盖会把 TSS 处的尖锐富集抹平，
      算出的分数系统性偏低，套 ENCODE 的阈值 6 会误判成"质量不合格"。

    为什么用 bedtools 而不是 bamCoverage --Offset：
      deeptools 的 --Offset 只改变"从哪里开始计信号"，仍然会覆盖整条 read 的长度，
      拿不到 1 bp。`bedtools genomecov -5 -bg` 正是"只取 5' 端一个碱基"，
      再用 pyBigWig 把 bedGraph 转 bigWig（服务器没有 bedGraphToBigWig）。

    输入必须用 shift.bam：它已做过 Tn5 的 +4/-5 偏移，5' 端就落在真实切口上。
    用 filt.bam 会整体偏 4-5 bp（对 10-15 bp 宽的 footprint 来说不可忽略）。
    """
    input:
        bam = f"{D_SHIFT}/{{sample}}.shift.bam",
        fai = f"{GENOME_FA}.fai",
    output:
        bw = f"{D_BW}/{{sample}}.cutsite.bw",
    params:
        bg = f"{D_BW}/{{sample}}.cutsite.bedgraph",
        python = PY_BIGWIG,
    log:
        f"{D_LOG}/bw_cutsite/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 6000
    conda:
        CONDA_ENV
    shell:
        """
        mkdir -p {D_BW} {D_LOG}/bw_cutsite
        bedtools genomecov -ibam {input.bam} -5 -bg \
            > {params.bg} 2> {log}
        {params.python} workflow/scripts/bedgraph_to_bw.py \
            --bedgraph {params.bg} --chrom-sizes {input.fai} \
            --out {output.bw} --log {log} >> {log} 2>&1
        rm -f {params.bg}
        """


rule bw_cov:
    """全片段覆盖（50 bp bin）：峰与差异区的覆盖背景，不要拿它做 cut site 判断。"""
    input:
        bam = f"{D_BAM}/{{sample}}.filt.bam",
    output:
        bw = f"{D_BW}/{{sample}}.cov.bw",
    log:
        f"{D_LOG}/bw_cov/{{sample}}.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 4000
    conda:
        CONDA_ENV
    shell:
        """
        bamCoverage -b {input.bam} -o {output.bw} \
                    --binSize 50 --normalizeUsing CPM --extendReads \
                    -p {threads} > {log} 2>&1
        """


rule frag_size:
    """片段长度分布：NFR 峰（<147）与单核小体峰（~200）是否分得开，看图最快。

    参数名是 deeptools 3.5.x 的写法：`--outRawFragmentLengths`（复数、无 File）。
    写成 `--outRawFragmentLengthFile` 会报 unrecognized arguments 直接失败；
    `--numberOfSamples` 在这个版本里也不存在（只有 `--maxFragmentLength`）。
    这两个都只在实跑时暴露，dry-run 看不出来。
    """
    input:
        bams = lambda w: [f"{D_BAM}/{s}.filt.bam" for s in SAMPLES],
    output:
        png = f"{D_QC}/fragment_size.png",
        raw = f"{D_QC}/fragment_size.tsv",
    params:
        labels = list(SAMPLES),
    log:
        f"{D_LOG}/frag_size.log",
    threads: min(THREADS, 8)
    resources:
        mem_mb = 6000
    conda:
        CONDA_ENV
    shell:
        """
        bamPEFragmentSize -b {input.bams} --samplesLabel {params.labels} \
                          --histogram {output.png} \
                          --outRawFragmentLengths {output.raw} \
                          -p {threads} > {log} 2>&1
        """
