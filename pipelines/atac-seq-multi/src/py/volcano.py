#!/usr/bin/env python3
"""画差异可及性的火山图。

一张火山图能同时回答三个问题：
  · 有多少显著（点落在两条阈值线之外）
  · 上调下调是否对称（不对称往往说明归一化有问题）
  · 显著点是"高效应低显著性"还是"低效应高显著性"（决定后续 motif 解读方向）

配色约定：上调红、下调蓝、不显著灰。
这是转录组/表观组领域的通用约定，和股票的红涨绿跌无关。
"""

from __future__ import annotations

import argparse
import math
import os
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--diff", required=True, help="diff_peaks.py 输出的 .diff.tsv")
    ap.add_argument("--out", required=True, help="输出 png")
    ap.add_argument("--title", default="")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--lfc", type=float, default=1.0)
    a = ap.parse_args()

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("[volcano] 没有 matplotlib，跳过火山图", file=sys.stderr)
        return 0

    if not os.path.exists(a.diff):
        print("[volcano] 没有输入: %s" % a.diff, file=sys.stderr)
        return 1

    with open(a.diff, errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh]

    idx = {c: i for i, c in enumerate(header)}

    def col(*names):
        low = {c.lower(): c for c in header}
        for n in names:
            if n.lower() in low:
                return low[n.lower()]
        for n in names:
            for c in header:
                if c.lower().startswith(n.lower()):
                    return c
        return None

    c_fold, c_fdr = col("Fold"), col("FDR")
    c_dir = col("direction")
    if c_fold is None or c_fdr is None:
        print("[volcano] 缺 Fold / FDR 列", file=sys.stderr)
        return 1

    xs, ys, cs = [], [], []
    for r in rows:
        if len(r) <= max(idx[c_fold], idx[c_fdr]):
            continue
        try:
            fold = float(r[idx[c_fold]])
            fdr = float(r[idx[c_fdr]])
        except ValueError:
            continue
        if not math.isfinite(fold) or not math.isfinite(fdr) or fdr <= 0:
            continue
        xs.append(fold)
        ys.append(-math.log10(fdr))
        d = r[idx[c_dir]] if c_dir and idx[c_dir] < len(r) else "NS"
        cs.append({"UP": "#D92B2B", "DOWN": "#2B6CB0"}.get(d, "#C9CDD4"))

    if not xs:
        print("[volcano] 没有可画的点", file=sys.stderr)
        return 1

    fig, ax = plt.subplots(figsize=(6.4, 5.2), dpi=160)
    ax.scatter(xs, ys, c=cs, s=9, linewidths=0, alpha=0.75, rasterized=True)

    ax.axhline(-math.log10(a.fdr), color="#6B7280", lw=0.9, ls="--")
    ax.axvline(a.lfc, color="#6B7280", lw=0.9, ls="--")
    ax.axvline(-a.lfc, color="#6B7280", lw=0.9, ls="--")

    n_up = sum(1 for c in cs if c == "#D92B2B")
    n_dn = sum(1 for c in cs if c == "#2B6CB0")
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 FDR")
    ax.set_title(a.title or "Differential accessibility", fontsize=11)
    ax.text(0.02, 0.98, "UP %d   DOWN %d" % (n_up, n_dn),
            transform=ax.transAxes, va="top", fontsize=9, color="#374151")
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    ax.grid(alpha=0.18, lw=0.6)
    fig.tight_layout()
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    fig.savefig(a.out)
    plt.close(fig)
    print("[volcano] → %s（UP %d / DOWN %d）" % (a.out, n_up, n_dn), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
