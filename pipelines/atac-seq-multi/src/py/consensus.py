#!/usr/bin/env python3
"""把 bedtools multiinter 的分段结果整理成 consensus peak 集 + 成员矩阵。

为什么需要这个脚本而不是一条 awk：
    1. multiinter 会把"重叠关系发生变化"的地方切开，一个真实的 peak 可能被
       切成 3–4 段。必须先按 MIN_SAMPLES 过滤再 merge，顺序反了就会把
       "两段各覆盖 1 个样本"误判成"一段覆盖 2 个样本"。
    2. 成员矩阵（哪个样本在这个 region 里有 peak）是后面 DiffBind 诊断和
       报告里"peak 共享情况"那张表的输入，awk 拼不出来。

输入：
    --multiinter FILE   bedtools multiinter 的原始输出（含表头）
    --samples a,b,c     文件顺序，用于把 list 列的数字索引翻成样本名
    --min-samples N     至少几个样本覆盖才算 consensus
输出：
    --bed     consensus.bed（3 列，已 merge）
    --matrix  membership.tsv：chr/start/end/n_samples/sample1..sampleN（0/1）
    --stats   consensus_stats.tsv：key/value
"""

from __future__ import annotations

import argparse
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--multiinter", required=True)
    ap.add_argument("--samples", required=True, help="逗号分隔，顺序与 multiinter -i 一致")
    ap.add_argument("--min-samples", type=int, default=1)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--matrix", required=True)
    ap.add_argument("--stats", required=True)
    a = ap.parse_args()

    samples = [s for s in a.samples.split(",") if s]
    n_samples = len(samples)
    if n_samples == 0:
        print("[consensus] --samples 为空", file=sys.stderr)
        return 1

    # 1) 读 multiinter，按覆盖样本数过滤
    kept = []          # (chrom, start, end, set_of_sample_idx)
    total_segments = 0
    with open(a.multiinter, errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5 or f[0] == "chrom":
                continue
            total_segments += 1
            try:
                chrom, start, end = f[0], int(f[1]), int(f[2])
            except ValueError:
                continue
            idx = set()
            for tok in f[4].split(","):
                tok = tok.strip()
                if tok.isdigit():
                    idx.add(int(tok) - 1)   # multiinter 的文件编号从 1 开始
            if len(idx) >= a.min_samples:
                kept.append((chrom, start, end, idx))

    # 2) 按坐标排序后 merge 相邻/重叠区间
    #    注意：merge 只在**覆盖样本集合完全相同**时才合并，
    #    否则会把"样本 A 的一段"和"样本 B 的相邻一段"粘成一个区域，
    #    成员矩阵就没法填了。
    kept.sort(key=lambda r: (r[0], r[1], r[2]))
    merged = []        # [chrom, start, end, set]
    for chrom, start, end, idx in kept:
        if merged and merged[-1][0] == chrom and start <= merged[-1][2] \
                and idx == merged[-1][3]:
            if end > merged[-1][2]:
                merged[-1][2] = end
        else:
            merged.append([chrom, start, end, set(idx)])

    # 3) 写 BED 与成员矩阵
    with open(a.bed, "w") as fb, open(a.matrix, "w") as fm:
        fb.write("".join("%s\t%d\t%d\n" % (c, s, e) for c, s, e, _ in merged))
        fm.write("chr\tstart\tend\tn_samples\t" + "\t".join(samples) + "\n")
        for c, s, e, idx in merged:
            bits = ["1" if i in idx else "0" for i in range(n_samples)]
            fm.write("%s\t%d\t%d\t%d\t%s\n"
                     % (c, s, e, len(idx), "\t".join(bits)))

    # 4) 统计
    widths = [e - s for _, s, e, _ in merged]
    total_bp = sum(widths)
    hist = [0] * (n_samples + 1)
    for _, _, _, idx in merged:
        hist[len(idx)] += 1

    with open(a.stats, "w") as fh:
        fh.write("key\tvalue\n")
        fh.write("n_samples\t%d\n" % n_samples)
        fh.write("min_samples\t%d\n" % a.min_samples)
        fh.write("multiinter_segments\t%d\n" % total_segments)
        fh.write("consensus_peaks\t%d\n" % len(merged))
        fh.write("consensus_total_bp\t%d\n" % total_bp)
        fh.write("consensus_mean_width\t%.1f\n"
                 % (total_bp / len(merged) if merged else 0))
        for k in range(1, n_samples + 1):
            fh.write("peaks_in_%d_samples\t%d\n" % (k, hist[k]))

    print("[consensus] %d 个 consensus peak（%d 段 multiinter → 过滤 merge），"
          "平均宽 %.0f bp" % (len(merged), total_segments,
                            total_bp / len(merged) if merged else 0),
          file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
