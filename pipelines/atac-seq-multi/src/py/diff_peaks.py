#!/usr/bin/env python3
"""把 DiffBind 的 report 切成 UP / DOWN / 不显著，并输出 HOMER 能直接吃的 BED。

为什么要单独一步而不是在 R 里切：
    阈值（FDR、|log2FC|）是要反复调的。R 里切死的话，每换一次阈值就要重跑
    dba.analyze（几分钟到几十分钟）。这里只读一张已经算好的全量表，
    换阈值是秒级的事。

DiffBind 的列名在不同版本里变过：
    老版本  Fold / p.value / FDR
    新版本  Fold.<g1>.<g2> / p.value.<g1>.<g2> / FDR.<g1>.<g2>
    所以按前缀模糊匹配，不写死列名。

输出：
    <contrast>.diff.tsv        全表 + direction 列
    <contrast>.UP.narrowPeak   上调（给 HOMER）
    <contrast>.DOWN.narrowPeak 下调
    <contrast>.stats.tsv       计数
"""

from __future__ import annotations

import argparse
import math
import os
import sys


def pick_col(cols: list[str], *prefixes: str) -> str | None:
    """按前缀找列，优先完全匹配。"""
    low = {c.lower(): c for c in cols}
    for p in prefixes:
        if p.lower() in low:
            return low[p.lower()]
    for p in prefixes:
        for c in cols:
            if c.lower().startswith(p.lower()):
                return c
    return None


def to_float(v: str) -> float:
    try:
        f = float(v)
        return f if math.isfinite(f) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--report", required=True, help="DiffBind report.tsv")
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--contrast", required=True, help="对比名（用于文件名）")
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--lfc", type=float, default=1.0)
    ap.add_argument("--topn", type=int, default=0, help="0 = 全用；>0 只取信号最强的 N 个")
    a = ap.parse_args()

    if not os.path.exists(a.report):
        print("[diff_peaks] 没有 report: %s" % a.report, file=sys.stderr)
        return 1
    os.makedirs(a.outdir, exist_ok=True)

    with open(a.report, errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh]

    if not rows:
        print("[diff_peaks] report 是空的", file=sys.stderr)
        return 1

    cols = header
    i_chr = pick_col(cols, "seqnames", "chr", "chrom")
    i_start = pick_col(cols, "start")
    i_end = pick_col(cols, "end")
    i_fold = pick_col(cols, "Fold")
    i_fdr = pick_col(cols, "FDR")
    i_p = pick_col(cols, "p.value", "p-value", "pval")

    missing = [n for n, v in (("seqnames", i_chr), ("start", i_start), ("end", i_end),
                              ("Fold", i_fold), ("FDR", i_fdr)) if v is None]
    if missing:
        print("[diff_peaks] report 缺列: %s（实际列: %s）"
              % (", ".join(missing), ", ".join(cols)), file=sys.stderr)
        return 1

    idx = {c: i for i, c in enumerate(cols)}

    def get(row: list[str], name: str | None) -> str:
        if name is None:
            return ""
        i = idx.get(name)
        return row[i] if i is not None and i < len(row) else ""

    up, down, ns = [], [], []
    for row in rows:
        if len(row) < 3:
            continue
        fold = to_float(get(row, i_fold))
        fdr = to_float(get(row, i_fdr))
        if not math.isfinite(fold) or not math.isfinite(fdr):
            ns.append((row, "NA", fold, fdr))
            continue
        if fdr < a.fdr and fold >= a.lfc:
            up.append((row, "UP", fold, fdr))
        elif fdr < a.fdr and fold <= -a.lfc:
            down.append((row, "DOWN", fold, fdr))
        else:
            ns.append((row, "NS", fold, fdr))

    def write_narrow(records, path: str) -> None:
        """写成 narrowPeak，HOMER 和 bedtools 都能直接读。

        10 列：chr start end name score strand signalValue pValue qValue summit
        score 用 -log10(FDR) 截到 0-1000（narrowPeak 的约定范围）。
        """
        # 按 |Fold| 排序，topn 截断时保留效应量最大的
        recs = sorted(records, key=lambda r: abs(r[2]) if math.isfinite(r[2]) else 0,
                      reverse=True)
        if a.topn > 0:
            recs = recs[:a.topn]
        with open(path, "w") as fh:
            for row, direction, fold, fdr in recs:
                chrom = get(row, i_chr)
                start = get(row, i_start)
                end = get(row, i_end)
                try:
                    s, e = int(float(start)), int(float(end))
                except ValueError:
                    continue
                p = to_float(get(row, i_p))
                neglog_fdr = -math.log10(fdr) if fdr > 0 else 300.0
                neglog_p = -math.log10(p) if math.isfinite(p) and p > 0 else neglog_fdr
                score = max(0, min(1000, int(neglog_fdr * 10)))
                name = "%s_%s_%d" % (a.contrast, direction, s)
                fh.write("\t".join([
                    chrom, str(s), str(e), name, str(score), ".",
                    "%.4f" % fold, "%.4f" % neglog_p, "%.4f" % neglog_fdr,
                    str((e - s) // 2),
                ]) + "\n")

    slug = a.contrast.replace("/", "_").replace(" ", "_")
    write_narrow(up, os.path.join(a.outdir, "%s.UP.narrowPeak" % slug))
    write_narrow(down, os.path.join(a.outdir, "%s.DOWN.narrowPeak" % slug))

    # 全表 + direction，报告里直接展示
    with open(os.path.join(a.outdir, "%s.diff.tsv" % slug), "w") as fh:
        fh.write("\t".join(cols) + "\tdirection\n")
        for row, direction, _, _ in up + down + ns:
            fh.write("\t".join(row) + "\t" + direction + "\n")

    with open(os.path.join(a.outdir, "%s.stats.tsv" % slug), "w") as fh:
        fh.write("key\tvalue\n")
        fh.write("contrast\t%s\n" % a.contrast)
        fh.write("tested_peaks\t%d\n" % len(rows))
        fh.write("up_peaks\t%d\n" % len(up))
        fh.write("down_peaks\t%d\n" % len(down))
        fh.write("not_significant\t%d\n" % len(ns))
        fh.write("fdr_threshold\t%s\n" % a.fdr)
        fh.write("lfc_threshold\t%s\n" % a.lfc)
        # 把方向写死进表里。对比名是 <A>_vs_<B> 时，DiffBind 的 Fold 正值
        # 表示 A 更高，所以 UP = 在 A 组更高。报告和下游 diffmotif 都靠这两行
        # 才知道"UP 到底是谁高"，不用读者去猜。
        g1, _, g2 = a.contrast.partition("_vs_")
        if g2:
            fh.write("up_in\t%s\n" % g1)
            fh.write("down_in\t%s\n" % g2)

    print("[diff_peaks] %s: UP %d / DOWN %d / NS %d（FDR<%s, |log2FC|>%s）"
          % (a.contrast, len(up), len(down), len(ns), a.fdr, a.lfc), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
