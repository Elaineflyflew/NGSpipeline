#!/usr/bin/env python3
"""汇总 IDR 结果，输出每个重复对的通过率和整体一致性指标。

IDR 输出是 12 列 narrowPeak 扩展格式：
    chr start end name score strand signalValue p-value q-value summit localIDR globalIDR

判定用哪一列：
    ENCODE 的口径是 **global IDR < 0.05**（第 12 列）。
    local IDR（第 11 列）是单个 peak 的后验概率，波动大，不适合做全局阈值。
    两个都统计，报告里以 global 为准。

为什么还要算 "reproducible fraction"：
    光看"通过 IDR 的 peak 数"不够 —— 5 个和 5000 个都可能是 0.05 阈值下的结果。
    通过数 / 两个重复各自 peak 数的较小值，才是"重复之间有多少比例可复现"。
"""

from __future__ import annotations

import argparse
import os
import sys


def read_idr(path: str) -> tuple[int, int, int]:
    """返回 (总数, global<阈值, local<阈值)。"""
    total = glob_ok = loc_ok = 0
    with open(path, errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 12:
                continue
            total += 1
            try:
                loc = float(f[10])
                glb = float(f[11])
            except ValueError:
                continue
            if glb <= 0.05:
                glob_ok += 1
            if loc <= 0.05:
                loc_ok += 1
    return total, glob_ok, loc_ok


def count_lines(path: str) -> int:
    try:
        with open(path, errors="replace") as fh:
            return sum(1 for _ in fh)
    except OSError:
        return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--idr", required=True, help="idr 输出文件")
    ap.add_argument("--peaks-a", required=True, help="重复 A 的 narrowPeak")
    ap.add_argument("--peaks-b", required=True, help="重复 B 的 narrowPeak")
    ap.add_argument("--threshold", type=float, default=0.05)
    ap.add_argument("--sample-a", default="A")
    ap.add_argument("--sample-b", default="B")
    ap.add_argument("--group", default="")
    ap.add_argument("--out", required=True, help="输出 TSV")
    a = ap.parse_args()

    if not os.path.exists(a.idr):
        print("[idr_summary] 没有 IDR 输出: %s" % a.idr, file=sys.stderr)
        return 1

    total, glob_ok, loc_ok = read_idr(a.idr)
    na, nb = count_lines(a.peaks_a), count_lines(a.peaks_b)
    denom = min(na, nb) if min(na, nb) > 0 else 0
    frac = (glob_ok / denom) if denom else 0.0

    rows = [
        ("group", a.group),
        ("sample_a", a.sample_a),
        ("sample_b", a.sample_b),
        ("peaks_a", na),
        ("peaks_b", nb),
        ("idr_total", total),
        ("idr_pass_global", glob_ok),
        ("idr_pass_local", loc_ok),
        ("reproducible_fraction", "%.4f" % frac),
        ("threshold", a.threshold),
    ]
    with open(a.out, "w") as fh:
        fh.write("key\tvalue\n")
        for k, v in rows:
            fh.write("%s\t%s\n" % (k, v))

    print("[idr_summary] %s vs %s: %d/%d 通过 IDR（可复现比例 %.1f%%）"
          % (a.sample_a, a.sample_b, glob_ok, denom, frac * 100), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
