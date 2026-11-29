#!/usr/bin/env python3
"""从 multiBamSummary 的 npz 里算组内 / 组间平均相关系数。

为什么要这个数：
    PCA 图能看出"分得开不开"，但报告里需要一个数才能和阈值比、才能跨批次比。
    "组内相关 0.96、组间 0.91" 比"PCA 上两组分开了"更有说服力，
    也更容易看出问题：组内 0.85 说明重复之间就不一致，DiffBind 的差异要打折看。
"""

from __future__ import annotations

import argparse
import sys


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--npz", required=True, help="multiBamSummary 输出")
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", required=True, help="逗号分隔的样本名，顺序与 npz 一致")
    ap.add_argument("--groups", required=True, help="逗号分隔的分组名，与样本一一对应")
    a = ap.parse_args()

    try:
        import numpy as np
    except ImportError:
        print("[corr_summary] 没有 numpy，跳过", file=sys.stderr)
        return 0

    samples = [s for s in a.samples.split(",") if s]
    groups = [g for g in a.groups.split(",") if g]
    if len(samples) != len(groups):
        print("[corr_summary] samples 与 groups 数量不一致", file=sys.stderr)
        return 1

    try:
        data = np.load(a.npz, allow_pickle=True)
        mat = data["matrix"]
    except Exception as exc:            # noqa: BLE001 - npz 打不开的原因很多，统一降级
        print("[corr_summary] 读不了 %s: %s" % (a.npz, exc), file=sys.stderr)
        return 0

    if mat.ndim != 2 or mat.shape[1] < 2:
        print("[corr_summary] 矩阵形状异常: %s" % (mat.shape,), file=sys.stderr)
        return 0

    # 每列是一个样本；相关系数在样本之间算
    corr = np.corrcoef(mat.T)

    within, between = [], []
    n = len(samples)
    for i in range(n):
        for j in range(i + 1, n):
            r = float(corr[i, j])
            if groups[i] == groups[j]:
                within.append(r)
            else:
                between.append(r)

    def mean(v):
        return sum(v) / len(v) if v else float("nan")

    with open(a.out, "w") as fh:
        fh.write("key\tvalue\n")
        fh.write("n_samples\t%d\n" % n)
        fh.write("mean_within_group_corr\t%.4f\n" % mean(within))
        fh.write("mean_between_group_corr\t%.4f\n" % mean(between))
        fh.write("n_within_pairs\t%d\n" % len(within))
        fh.write("n_between_pairs\t%d\n" % len(between))
        # 最小的一对：报告里点名"最不一致的两个样本"比给个平均值更有用
        if within:
            fh.write("min_within_group_corr\t%.4f\n" % min(within))
        # 完整矩阵，方便报告里画表
        fh.write("\n# 样本间 Pearson 相关\n")
        fh.write("sample\t" + "\t".join(samples) + "\n")
        for i, s in enumerate(samples):
            fh.write(s + "\t" + "\t".join("%.4f" % corr[i, j] for j in range(n)) + "\n")

    print("[corr_summary] 组内 %.4f（%d 对）/ 组间 %.4f（%d 对）"
          % (mean(within), len(within), mean(between), len(between)), file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
