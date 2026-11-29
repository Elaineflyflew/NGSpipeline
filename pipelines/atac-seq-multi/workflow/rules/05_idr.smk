################################################################################
# 05_idr.smk —— ★ 组内重复样本的 IDR 一致性
#
# IDR（Irreproducible Discovery Rate）回答的是"两个重复在多大程度上重复"：
# 把两个样本的 peak 按信号强度排序后合并，算每个 rank 上的可复现概率。
# 通过 IDR<0.05 的 peak 数，就是"这套重复能稳定检出的 peak 数"。
#
# 和 consensus 的区别（很容易混）：
#   consensus  是"哪些区域在所有样本里都被 call 到"—— 只看有/没有
#   IDR        是"在信号强度排序上，两个重复的一致性有多高"—— 看强弱顺序
# 所以 consensus 用并集/交集，IDR 用 rank 一致性，两者不能互相替代。
#
# 配对策略：组内取前 max_reps 个重复做两两组合。
#   2 个重复 → 1 对；3 个 → 3 对；5 个 → 10 对（所以默认封顶 3）。
# 没有重复的组直接跳过：IDR 需要两个独立的重复，单样本无从谈起。
################################################################################

import re

# 合法的重复对，直接写成正则约束 —— 这样 {pair} 通配符只可能匹配到真实配对，
# 不会因为文件名长得像就被 DAG 当成任务
_IDR_PAIRS = idr_pairs()
_IDR_PAIR_RE = "|".join(
    re.escape("%s_vs_%s" % (a, b)) for _, a, b in _IDR_PAIRS
) or "(?!)"


def _idr_ab(wildcards):
    """把 "A_vs_B" 拆回两个样本名。"""
    return wildcards.pair.split("_vs_", 1)


def _idr_peak(wildcards, which):
    a, b = _idr_ab(wildcards)
    s = a if which == "a" else b
    return res(D_PEAK, s, "%s.all.filtered.narrowPeak" % s)


rule idr_pair:
    """★ 一个重复对的 IDR。

    --soft-idr-threshold 只影响输出里的筛选列，不改变排序；阈值判读交给
    idr_summary.py（用 global IDR，ENCODE 的口径）。

    IDR 在 peak 数很少、或两个重复差异悬殊时会返回非零退出码但仍有输出，
    所以这里不让它中断整条链 —— 已经跑完的上游不该因为一个配对作废。
    """
    input:
        peaks_a = lambda w: _idr_peak(w, "a"),
        peaks_b = lambda w: _idr_peak(w, "b"),
    output:
        idr = res(D_IDR, "{group}", "{pair}.idr.txt"),
        plot = res(D_IDR, "{group}", "{pair}.idr.png"),
        summary = res(D_IDR, "{group}", "{pair}.idr_summary.tsv"),
        metrics = res(D_METRIC, "21_idr.{group}.{pair}.tsv"),
    params:
        sample_a = lambda w: _idr_ab(w)[0],
        sample_b = lambda w: _idr_ab(w)[1],
        threshold = float(config.get("idr", {}).get("threshold", 0.05)),
        rank = config.get("idr", {}).get("rank", "p.value"),
        scripts = SCRIPTS,
    wildcard_constraints:
        pair = _IDR_PAIR_RE,
        group = "[^/]+",
    log:
        os.path.join(LOGS, "{group}.{pair}.idr.log")
    benchmark:
        bench("idr_pair", "{group}.{pair}")
    threads: tcap(2)
    resources:
        mem_mb = 8000
    conda:
        "../envs/idr.yaml"
    shell:
        """
        idr --samples {input.peaks_a} {input.peaks_b} \
            --input-file-type narrowPeak \
            --rank {params.rank} \
            --soft-idr-threshold {params.threshold} \
            --output-file {output.idr} \
            --plot \
            --log-output-file {log} \
          || echo "[idr] {wildcards.pair} 返回非零（peak 太少或两者差异悬殊），继续汇总已有输出" >> {log}

        if [ -s {output.idr} ]; then
            python3 {params.scripts}/idr_summary.py \
                --idr {output.idr} \
                --peaks-a {input.peaks_a} --peaks-b {input.peaks_b} \
                --threshold {params.threshold} \
                --sample-a {params.sample_a} --sample-b {params.sample_b} \
                --group {wildcards.group} \
                --out {output.summary}
        else
            # 没有输出时落一份全 0 的汇总：报告里显示"该配对未能计算"，
            # 而不是让整条链在聚合步骤崩掉
            printf 'key\\tvalue\\ngroup\\t%s\\nsample_a\\t%s\\nsample_b\\t%s\\n' \
                {wildcards.group} {params.sample_a} {params.sample_b} > {output.summary}
            printf 'peaks_a\\t0\\npeaks_b\\t0\\nidr_total\\t0\\nidr_pass_global\\t0\\nidr_pass_local\\t0\\nreproducible_fraction\\t0.0000\\nthreshold\\t%s\\n' \
                {params.threshold} >> {output.summary}
        fi

        v=$(awk -F'\\t' '$1=="reproducible_fraction"{{print $2}}' {output.summary})
        printf '21_idr\\treproducible_fraction\\t%s\\tratio\\t>0.5\\n' "${{v:-NA}}" > {output.metrics}
        """


rule idr_summary:
    """★ 把所有配对汇总成一张表，并按分组求平均。

    报告里按组给一行比按对给十行好读：一眼能看出"哪组的重复更一致"。

    逻辑放在 src/py/idr_merge.py 里，不用 run: —— Snakemake 7.32 起禁止
    `run:` 与 `conda:` 同rule共存（conda 环境只配 shell/script/notebook/wrapper），
    而 IDR 需要独立环境。
    """
    input:
        summaries = lambda w: [res(D_IDR, g, "%s_vs_%s.idr_summary.tsv" % (a, b))
                               for g, a, b in _IDR_PAIRS],
    output:
        table = res(D_IDR, "idr_summary.tsv"),
        metrics = res(D_METRIC, "21_idr.tsv"),
    params:
        groups = ",".join(GROUPS),
        scripts = SCRIPTS,
    log:
        logf("idr_summary", tag="all_samples")
    threads: 1
    resources:
        mem_mb = 1000
    conda:
        "../envs/idr.yaml"
    shell:
        """
        python3 {params.scripts}/idr_merge.py \
            --inputs {input.summaries} \
            --groups "{params.groups}" \
            --table "{output.table}" --metrics "{output.metrics}" 2> {log}
        """
