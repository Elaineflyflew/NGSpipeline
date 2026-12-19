#!/usr/bin/env python3
"""把所有样本的 narrowPeak summit 聚成固定宽度的窗，score = 覆盖该窗的样本数。

为什么 motif 要用固定窗而不是直接喂 narrowPeak：
  峰宽从 200 bp 到 3 kb 不等。HOMER -size given 会原样取每段序列，宽峰里塞进的
  旁侧序列更多，GC 含量与重复序列组成随峰宽系统性漂移。最后富集出来的差异，
  一部分是"这批峰更宽"，而不是"这个 motif 更常见"。
  固定 300 bp（summit ±150）后，每个区域的序列长度、组成口径一致，结果才可比。

score 列的意义：
  被 4 个样本都 call 到的窗比只被 1 个样本 call 到的更可信。conensus motif 分析
  用它排序取 top N，比随机取或按宽度排序有意义。
"""
import argparse
import os
import re


def chrom_key(c):
    m = re.match(r"^(chr)?(\d+|X|Y|M|MT)$", c)
    if not m:
        return (2, 0, c)
    tag = m.group(2)
    if tag.isdigit():
        return (0, int(tag), "")
    return (1, {"X": 0, "Y": 1, "M": 2, "MT": 2}.get(tag, 9), "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--peaks", nargs="+", required=True)
    ap.add_argument("--samples", nargs="+", required=True)
    ap.add_argument("--window", type=int, default=150)
    ap.add_argument("--merge-dist", type=int, default=200)
    ap.add_argument("--out", required=True)
    ap.add_argument("--log", default=os.devnull)
    args = ap.parse_args()

    assert len(args.peaks) == len(args.samples), \
        "峰文件数与样本数不一致：%d vs %d" % (len(args.peaks), len(args.samples))

    points = []          # (chrom, pos, sample_idx)
    for idx, path in enumerate(args.peaks):
        n = 0
        with open(path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 10:
                    continue
                try:
                    pos = int(f[1]) + int(f[9])   # summit 相对峰起点的偏移
                except ValueError:
                    continue
                points.append((f[0], pos, idx))
                n += 1
        with open(args.log, "a") as fh:
            fh.write(f"[summit_windows] {args.samples[idx]}: {n} 个 summit\n")

    points.sort(key=lambda x: (chrom_key(x[0]), x[1]))

    # =-= 用"锚点 + 跨度上限"，不要用链式（pos - last）=-=
    # 链式聚类的毛病：只要相邻 summit 两两相距 <= merge_dist 就一路串下去，
    # 密集区里 50 个 summit 能被串成一个簇，簇的实际跨度远超窗宽。
    # 然后中心取所有 pos 的均值 —— 这个"均值点"根本不是任何一个真实 summit，
    # 而 score 却把链上全部样本都算成"覆盖此窗"。结果是窗位置漂移 + 支持数虚高。
    # 改成以第一个点为锚、簇总跨度不超过 merge_dist，中心取离均值最近的真实 summit。
    groups = []
    cur = None
    for chrom, pos, idx in points:
        if (cur is not None and cur["chrom"] == chrom
                and pos - cur["anchor"] <= args.merge_dist):
            cur["pts"].append((pos, idx))
            cur["samples"].add(idx)
        else:
            if cur is not None:
                groups.append(cur)
            cur = {"chrom": chrom, "pts": [(pos, idx)], "samples": {idx}, "anchor": pos}
    if cur is not None:
        groups.append(cur)

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as out:
        for i, g in enumerate(groups, 1):
            mean_pos = sum(p for p, _ in g["pts"]) / len(g["pts"])
            # 代表点必须是真实存在的 summit，不能是插值出来的位置
            center = min((p for p, _ in g["pts"]), key=lambda p: abs(p - mean_pos))
            start = max(0, center - args.window)
            end = center + args.window
            # =-= score 只统计**真正落在最终窗内**的 summit =-=
            # 原来直接用 len(g["samples"])（整簇覆盖的样本数）。锚点聚类限制了簇跨度，
            # 但簇内边缘的 summit 仍可能落在 [center-window, center+window) 之外
            # —— 代表点取的是"离均值最近的那个真实 summit"，不保证在簇的几何中心。
            # 那些落在窗外的 summit 不该给这个窗贡献支持数，否则 score 虚高，
            # 下游按 score 排序取 top N 时就会优先挑到"看起来支持很多、实际窗内没几个"的窗。
            in_win = {idx for p, idx in g["pts"] if start <= p < end}
            out.write("%s\t%d\t%d\tsw_%d\t%d\t.\n"
                      % (g["chrom"], start, end, i, len(in_win)))

    with open(args.log, "a") as fh:
        fh.write(f"[summit_windows] 合并为 {len(groups)} 个 {2 * args.window} bp 窗\n")


if __name__ == "__main__":
    main()
