#!/usr/bin/env python3
"""把所有样本的指标聚成一张宽表（行=样本，列=指标）。

单样本流程的 collect_metrics.py 输出"长表"（step/metric/value），适合逐步阅读；
多样本场景下真正要看的是"横向对比"——同一列上下比较，一眼看出哪个样本异常。
所以这里额外产出宽表。

宽表也是报告里"样本概览"表格的直接数据源。
"""

from __future__ import annotations

import argparse
import glob
import os
import sys

# 报告里显示的列（顺序即显示顺序）。key 是 metrics 文件里的指标名。
COLUMNS = [
    ("total_sequences",        "原始 reads"),
    ("reads_retained",         "保留率"),
    ("q30_after_trim",         "Q30"),
    ("overall_alignment_rate", "比对率%"),
    ("chrm_fraction",          "chrM 占比"),
    ("reads_after_filter",     "过滤后 reads"),
    ("nfr_fraction",           "NFR 占比"),
    ("peaks_all",              "peak 数"),
    ("frip_all",               "FRiP"),
    ("tss_enrichment_score",   "TSS 富集"),
]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metrics", required=True, help="metrics 目录")
    ap.add_argument("--samples", required=True, help="逗号分隔的样本名（决定行顺序）")
    ap.add_argument("--out", required=True, help="输出宽表 TSV")
    a = ap.parse_args()

    samples = [s for s in a.samples.split(",") if s]
    if not samples:
        print("[multi_qc] 没有样本", file=sys.stderr)
        return 1

    # (sample, key) -> value
    data: dict[tuple[str, str], str] = {}
    for path in sorted(glob.glob(os.path.join(a.metrics, "*.tsv"))):
        base = os.path.basename(path)[:-4]          # 去掉 .tsv
        parts = base.split(".")
        if len(parts) < 2:
            continue                                 # 全局指标（consensus 等），不在宽表里
        sample = parts[1]
        if sample not in samples:
            continue
        with open(path, errors="replace") as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 3 or f[0] == "step":
                    continue
                data[(sample, f[1])] = f[2]

    with open(a.out, "w") as fh:
        fh.write("sample\t" + "\t".join(label for _, label in COLUMNS) + "\n")
        for s in samples:
            row = [s]
            for key, _ in COLUMNS:
                row.append(data.get((s, key), "NA"))
            fh.write("\t".join(row) + "\n")

    n_missing = sum(1 for s in samples for k, _ in COLUMNS if (s, k) not in data)
    print("[multi_qc] %d 个样本 × %d 列 → %s（%d 个空值）"
          % (len(samples), len(COLUMNS), a.out, n_missing), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
