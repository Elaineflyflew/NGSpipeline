#!/usr/bin/env python3
"""由 bedtools multiinter 的输出构建 consensus 区间与 membership 矩阵。

为什么不能简单地"有重叠就 merge"：
  假设样本 A 在 chr1:1000-2000 有峰，样本 B 只在 chr1:1200-1400 有峰。
  按重叠合并会得到 1000-2000，并把 B 也算成覆盖了这个区间 —— 但 B 只覆盖中间一小段。
  结果就是 consensus 退化成并集，membership 完全失真，后面"被 3 个以上样本共享"
  这种筛选全部失效。

本脚本的规则：
  1. 先按 min_samples 过滤（覆盖样本数不足的区段直接丢掉）；
  2. **只在覆盖样本集合完全相同**时才合并相邻区段；
  3. 输出 membership 矩阵，每行一个区间、每列一个样本的 0/1。

输出：
  consensus.bed          chr start end
  membership.tsv         chr start end n_samples <sample1..N>   （表头一行）
  consensus_stats.tsv    key value
  consensus.saf          featureCounts 用的 SAF（GeneID/Chr/Start/End/Strand）
"""
import argparse
import os


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--multiinter", required=True)
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--min-samples", type=int, default=1)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--log", default=os.devnull)
    return ap.parse_args()


def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    names = list(args.samples)
    n_total = len(names)

    merged = []          # [chrom, start, end, frozenset(sample_idx)]
    cur = None
    with open(args.multiinter) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            chrom, start, end = f[0], int(f[1]), int(f[2])
            files = [int(x) - 1 for x in f[4].split(",") if x.strip()]
            members = frozenset(files)
            if len(members) < args.min_samples:
                if cur is not None:
                    merged.append(cur); cur = None
                continue
            if (cur is not None and cur[0] == chrom and cur[3] == members
                    and start <= cur[2]):
                cur[2] = max(cur[2], end)
            else:
                if cur is not None:
                    merged.append(cur)
                cur = [chrom, start, end, members]
    if cur is not None:
        merged.append(cur)

    bed_path = os.path.join(args.outdir, "consensus.bed")
    mem_path = os.path.join(args.outdir, "membership.tsv")
    saf_path = os.path.join(args.outdir, "consensus.saf")
    # =-= 两套区间，用途不同，不要混用 =-=
    # consensus.bed 为了保住 membership 的准确性，会在"覆盖样本集合变化"处切断，
    #   于是相邻的峰被切成两三个很短的区段（几十到一百多 bp）。
    #   适合：描述性统计（被几个样本支持）、motif 取窗、画图。
    # consensus_region.bed 把这些因 membership 变化而切碎的相邻区段重新接起来，
    #   得到一套**统一、非重叠、长度合理**的区间。
    #   适合：DiffBind / featureCounts 这类要做计数的步骤——短区间上
    #   fragment 计数极不稳定（一两条 read 就能让 log2FC 翻倍），
    #   而且跨区间的 reads 归属会变得任意。
    # 两套都输出，下游按用途各取所需；报告里可以拿两套结果做敏感性对比。
    region_path = os.path.join(args.outdir, "consensus_region.bed")
    region_saf_path = os.path.join(args.outdir, "consensus_region.saf")

    hist = {}
    with open(bed_path, "w") as bed, open(mem_path, "w") as mem, open(saf_path, "w") as saf:
        mem.write("chr\tstart\tend\tn_samples\t" + "\t".join(names) + "\n")
        saf.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for chrom, start, end, members in merged:
            bed.write(f"{chrom}\t{start}\t{end}\n")
            vec = ["1" if i in members else "0" for i in range(n_total)]
            mem.write(f"{chrom}\t{start}\t{end}\t{len(members)}\t" + "\t".join(vec) + "\n")
            saf.write(f"{chrom}:{start}-{end}\t{chrom}\t{start + 1}\t{end}\t.\n")
            hist[len(members)] = hist.get(len(members), 0) + 1

    # 只合并真正紧邻/重叠的区段，不跨过被 min_samples 过滤掉的间隙
    region = []
    for chrom, start, end, _members in merged:
        if region and region[-1][0] == chrom and start <= region[-1][2]:
            region[-1][2] = max(region[-1][2], end)
        else:
            region.append([chrom, start, end])
    with open(region_path, "w") as bed, open(region_saf_path, "w") as saf:
        saf.write("GeneID\tChr\tStart\tEnd\tStrand\n")
        for chrom, start, end in region:
            bed.write(f"{chrom}\t{start}\t{end}\n")
            saf.write(f"{chrom}:{start}-{end}\t{chrom}\t{start + 1}\t{end}\t.\n")

    with open(os.path.join(args.outdir, "consensus_stats.tsv"), "w") as fh:
        fh.write("key\tvalue\n")
        fh.write(f"n_samples_total\t{n_total}\n")
        fh.write(f"min_samples\t{args.min_samples}\n")
        fh.write(f"n_intervals\t{len(merged)}\n")
        fh.write(f"total_bp\t{sum(m[2] - m[1] for m in merged)}\n")
        fh.write(f"n_region_intervals\t{len(region)}\n")
        fh.write(f"region_total_bp\t{sum(r[2] - r[1] for r in region)}\n")
        for k in sorted(hist):
            fh.write(f"peaks_in_{k}_samples\t{hist[k]}\n")

    with open(args.log, "a") as fh:
        fh.write(f"[consensus] {len(merged)} 个区间（min_samples={args.min_samples}, "
                 f"样本 {n_total}）\n")
        for k in sorted(hist):
            fh.write(f"  覆盖 {k} 个样本：{hist[k]}\n")


if __name__ == "__main__":
    main()
