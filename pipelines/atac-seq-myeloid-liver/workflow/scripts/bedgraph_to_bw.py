#!/usr/bin/env python3
"""bedGraph → bigWig（用 pyBigWig 实现）。

为什么需要这个脚本：
  服务器上没有 bedGraphToBigWig（UCSC），但有 bedtools 和 pyBigWig。
  而 TSS enrichment 必须要 **cut site 信号**，不能拿片段覆盖凑：
    - `bamCoverage --extendReads` 给出的是**片段覆盖**——一条 300 bp 的片段会让
      300 个碱基都加 1。TSS 处在片段覆盖里当然也是富集的（开放区有 NFR），
      但这个富集被片段长度抹平了，对比度显著低于真正的切口信号。
    - `bedtools genomecov -5 -bg` 只取每条 read 的 5' 端**一个碱基**，
      配合已做 Tn5 偏移的 shift.bam，得到的就是酶切位点密度。
  bigWig 只是 bedGraph 加索引，用 pyBigWig 直接写即可。

输入约定：
  --chrom-sizes 用参考基因组的 .fai 前两列（chr\tsize）。
  bedGraph 必须是 0-based half-open、每个 chrom 内按位置升序（genomecov 的输出满足）。
"""
import argparse
import os
import sys


def read_sizes(path):
    sizes = []
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                sizes.append((f[0], int(f[1])))
    return sizes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bedgraph", required=True)
    ap.add_argument("--chrom-sizes", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--log", default=os.devnull)
    args = ap.parse_args()

    try:
        import pyBigWig
    except ImportError:
        sys.exit("[bedgraph2bw] 缺 pyBigWig：pip install pyBigWig")

    sizes = read_sizes(args.chrom_sizes)
    size_map = dict(sizes)
    order = {c: i for i, (c, _) in enumerate(sizes)}

    # 按 chrom 分组，最后按 .fai 的顺序写 —— bigWig 要求条目按染色体顺序递增，
    # 而 genomecov 的顺序取决于 BAM 头，两者不一定一致。
    buckets = {}
    n = 0
    with open(args.bedgraph) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("track", "#", "browser")):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            chrom = f[0]
            if chrom not in size_map:
                continue
            start, end, val = int(f[1]), int(f[2]), float(f[3])
            if val == 0:
                continue
            b = buckets.get(chrom)
            if b is None:
                b = buckets[chrom] = ([], [], [])
            b[0].append(start)
            b[1].append(end)
            b[2].append(val)
            n += 1

    if n == 0:
        sys.exit("[bedgraph2bw] bedGraph 里没有任何非零区间，拒绝生成空 bigWig")

    os.makedirs(os.path.dirname(os.path.abspath(args.out)) or ".", exist_ok=True)
    bw = pyBigWig.open(args.out, "w")
    bw.addHeader(sizes)
    written = 0
    for chrom, _size in sizes:
        b = buckets.get(chrom)
        if not b:
            continue
        starts, ends, vals = b
        # 同一 chrom 内必须严格升序；genomecov 正常输出满足，这里兜底校验
        if any(starts[i] > starts[i + 1] for i in range(len(starts) - 1)):
            idx = sorted(range(len(starts)), key=lambda i: starts[i])
            starts = [starts[i] for i in idx]
            ends = [ends[i] for i in idx]
            vals = [vals[i] for i in idx]
        bw.addEntries([chrom] * len(starts), starts, ends=ends, values=vals)
        written += len(starts)
        b[0].clear(); b[1].clear(); b[2].clear()
    bw.close()

    with open(args.log, "a") as fh:
        fh.write(f"[bedgraph2bw] {n} 条记录 → {written} 条写入 {args.out}\n")
    print(f"[bedgraph2bw] wrote {written} intervals")


if __name__ == "__main__":
    main()
