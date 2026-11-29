#!/usr/bin/env python3
"""把各重复对的 idr_summary.tsv 汇总成一张表，并按分组求平均。

为什么单独成脚本，而不是写在 Snakefile 的 run: 块里：
    Snakemake 7.32 起明确禁止 `run:` 与 `conda:` 同时出现在一条 rule 上
    （conda 环境只能配合 shell / script / notebook / wrapper）。IDR 需要
    独立环境，所以逻辑必须落到脚本里。

输入：<group>/<pair>.idr_summary.tsv（idr_summary.py 写的 key/value 表）
输出：
    --table    idr_summary.tsv：group / sample_a / sample_b / peaks_a / peaks_b /
               idr_pass / idr_total / reproducible_fraction
    --metrics  metrics/21_idr.tsv：每组平均可复现比例 + 配对总数
"""

from __future__ import annotations

import argparse
import os
import sys

HEADER = ["group", "sample_a", "sample_b", "peaks_a", "peaks_b",
          "idr_pass", "idr_total", "reproducible_fraction"]


def read_kv(path: str) -> dict:
    kv = {}
    with open(path, errors="replace") as fh:
        next(fh, None)                      # key/value 表头
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2:
                kv[f[0]] = f[1]
    return kv


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--inputs", nargs="+", required=True, help="各配对的 idr_summary.tsv")
    ap.add_argument("--groups", required=True, help="逗号分隔的分组名（决定 metrics 行顺序）")
    ap.add_argument("--table", required=True, help="输出汇总表")
    ap.add_argument("--metrics", required=True, help="输出 metrics 长表")
    a = ap.parse_args()

    groups = [g for g in a.groups.split(",") if g]

    rows = []
    for path in a.inputs:
        if not os.path.exists(path):
            print("[idr_merge] 缺少 %s，跳过" % path, file=sys.stderr)
            continue
        kv = read_kv(path)
        rows.append([
            kv.get("group", ""), kv.get("sample_a", ""), kv.get("sample_b", ""),
            kv.get("peaks_a", "0"), kv.get("peaks_b", "0"),
            kv.get("idr_pass_global", "0"), kv.get("idr_total", "0"),
            kv.get("reproducible_fraction", "0"),
        ])

    # 按分组、再按样本名排序，保证同一份数据每次输出顺序一致
    order = {g: i for i, g in enumerate(groups)}
    rows.sort(key=lambda r: (order.get(r[0], len(order)), r[1], r[2]))

    os.makedirs(os.path.dirname(os.path.abspath(a.table)), exist_ok=True)
    with open(a.table, "w") as fh:
        fh.write("\t".join(HEADER) + "\n")
        for r in rows:
            fh.write("\t".join(r) + "\n")

    per_group = {}
    for r in rows:
        try:
            v = float(r[7] or 0)
        except ValueError:
            v = 0.0
        per_group.setdefault(r[0], []).append(v)

    with open(a.metrics, "w") as fh:
        for g in groups:
            vals = per_group.get(g, [])
            if not vals:
                continue
            fh.write("21_idr\tgroup_mean_reproducible_fraction\t%.4f\tratio\t>0.5\n"
                     % (sum(vals) / len(vals)))
        fh.write("21_idr\tidr_pairs\t%d\tpairs\t\n" % len(rows))

    print("[idr_merge] %d 个重复对 → %s" % (len(rows), a.table))
    return 0


if __name__ == "__main__":
    sys.exit(main())
