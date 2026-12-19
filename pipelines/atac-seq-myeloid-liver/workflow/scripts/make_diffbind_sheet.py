#!/usr/bin/env python3
"""生成 DiffBind 的 sample sheet（CSV）。

DiffBind 只认 CSV，且列名固定：SampleID / Condition / Replicate / bamReads / Peaks / PeakCaller。
Peaks 全部指向**同一个 consensus.bed**，PeakCaller=bed —— 这就是"固定区间计数"的落实：
不是每个样本各指自己的 narrowPeak。
"""
import argparse
import csv
import os


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--row", action="append", required=True,
                    help="sample,group,replicate,bam,peaks")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["SampleID", "Condition", "Replicate", "bamReads", "Peaks", "PeakCaller"])
        for row in args.row:
            sample, group, rep, bam, peaks = row.split(",")
            w.writerow([sample, group, int(rep), bam, peaks, "bed"])


if __name__ == "__main__":
    main()
