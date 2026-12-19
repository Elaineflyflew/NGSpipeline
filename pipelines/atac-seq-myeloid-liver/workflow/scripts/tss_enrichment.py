#!/usr/bin/env python3
"""TSS enrichment score —— ENCODE 口径（聚合信号比值，不是逐 TSS 比值的中位数）。

为什么重写：
  旧实现是"每个 TSS 各算一次 center/flank，再取中位数"。这在数学上不是 ENCODE 的
  TSS enrichment，两者在低深度或 TSS 覆盖不均时会明显分家：
    - 逐 TSS 比值的中位数对"少数极高比值"不敏感，但对"大量 TSS 落在无信号区"
      很敏感 —— 那些 TSS 的 flank 为 0 会被直接丢掉，等于偷偷只用了"表现好的 TSS"。
    - ENCODE 的做法是先把所有 TSS 的信号**聚合**成一条 profile，再算
      center/flank。聚合之后每个 bin 都是全基因组的平均，噪声被平均掉，
      数值才与"TSS enrichment ≥ 6"这个经验阈值可比。
  所以本脚本改成：逐 TSS 取 profile → 累加 → 除以 TSS 数得聚合 profile → 算比值。

信号源也换了：
  必须用 cut site bigWig（`bedtools genomecov -5` 的结果，1 bp、位于 Tn5 切口）。
  用 `bamCoverage --extendReads` 的片段覆盖会让 TSS 富集被片段长度抹平，
  算出来的分数系统性偏低，套阈值 6 就会误判成"质量不合格"。

输出列：
  sample  tss_enrichment  n_tss  center_signal  flank_signal  tss_enrichment_median_ratio
  最后一列保留旧口径，方便和历史结果对照，**但它不可直接套 ENCODE 的阈值**。
"""
import argparse
import statistics

import pyBigWig

BIN = 10          # bp per bin
HALF = 1000       # profile 半宽：TSS ±1000 bp
CENTER = 100      # center 取 TSS ±100 bp
FLANK = (900, 1000)   # flank 取 900-1000 bp（两侧各 100 bp）

# 侧翼要取的 bin 数 = 100 bp / 10 bp = 10 个。
# 写成 FLANK[0]//BIN = 90 是个真实存在过的错误：那会取到前 900 bp
# （即 -1000 到 -100），把大量中心附近的富集信号算进侧翼，flank 被抬高、
# 整个 score 被压低。正确是取最外圈 10 个 bin：vals[:10] + vals[-10:]。
N_FLANK = (FLANK[1] - FLANK[0]) // BIN


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bigwig", required=True)
    ap.add_argument("--tss", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    bw = pyBigWig.open(args.bigwig)
    if bw is None:
        raise SystemExit(f"[tss] 打不开 bigWig：{args.bigwig}")
    chroms = bw.chroms()
    nbins = (2 * HALF) // BIN

    acc = [0.0] * nbins
    n_tss = 0
    ratios = []          # 旧口径，仅作对照
    mid_c = nbins // 2   # center 区在 profile 里的中点
    half_c = CENTER // BIN   # center 区占的 bin 数（单侧）

    with open(args.tss) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            chrom = f[0]
            if chrom not in chroms:
                continue
            tss = (int(f[1]) + int(f[2])) // 2
            s, e = tss - HALF, tss + HALF
            # 越界的 TSS 直接跳过：截断后 bin 会错位，聚合 profile 的横轴就不对齐了
            if s < 0 or e > chroms[chrom]:
                continue
            try:
                # =-= 必须用 sum，不能用 mean =-=
                # cut-site bigWig 是 1 bp 分辨率且极其稀疏（大多数碱基**没有记录**）。
                # pyBigWig 的 stats(type="mean") 只在"有记录的碱基"上求平均，
                # 没记录的碱基不当作 0 —— 分母变成"有记录的碱基数"而不是 bin 长度，
                # 于是每个 bin 的值被系统性放大，放大倍数取决于该 bin 的覆盖密度。
                # 中心区覆盖密、侧翼覆盖疏，两边的放大倍数不同，比值因此失真
                # （实测：中心 7、背景 1 的合成输入会算成 5.320 而不是 7）。
                # sum 天然把无记录当成 0 贡献，再除以 bin 长度（BIN）就是真正的
                # "每碱基平均信号"，等价于逐碱基读值 + 缺失补 0 + 分 bin 求均值。
                vals = bw.stats(chrom, s, e, type="sum", nBins=nbins)
            except RuntimeError:
                continue
            if not vals:
                continue
            vals = [0.0 if v is None else float(v) / BIN for v in vals]
            # =-= 负链基因要把 profile 左右翻转 =-=
            # 不翻转的话，"-" 链基因的上游信号会落在横轴右侧，和 "+" 链基因
            # 的上游信号叠加在同一侧，聚合曲线两侧的差异（NFR 位置、
            # +1/-1 核小体不对称）就被互相抵消掉了。
            # 注意：这对 score 本身没有影响 —— center 取 ±100 bp、flank 取两侧
            # 900-1000 bp，都是对称区间，翻转前后完全相等。它影响的是
            # 导出的 .profile.tsv 这条曲线该怎么读：翻转后横轴 <0 才是
            # "基因上游"。
            strand = f[5] if len(f) >= 6 else "+"
            if strand == "-":
                vals.reverse()
            for i, v in enumerate(vals):
                acc[i] += v
            n_tss += 1

            # 旧口径（median of per-TSS ratio），保留只为对照
            c = sum(vals[mid_c - half_c:mid_c + half_c]) / (2 * half_c)
            fl = vals[:N_FLANK] + vals[-N_FLANK:]
            fl_mean = sum(fl) / len(fl) if fl else 0.0
            if fl_mean > 0:
                ratios.append(c / fl_mean)

    bw.close()

    if n_tss == 0:
        raise SystemExit(
            "[tss] 没有任何 TSS 落在 bigWig 的染色体范围内 —— "
            "检查 tss.bed 是否为空、或 GTF 与基因组是否同一版本（hg38 vs hg19）"
        )

    profile = [v / n_tss for v in acc]
    center = sum(profile[mid_c - half_c:mid_c + half_c]) / (2 * half_c)
    # 侧翼只取最外圈 N_FLANK 个 bin（= 900-1000 bp），不是前 900 bp
    flank_vals = profile[:N_FLANK] + profile[-N_FLANK:]
    flank = sum(flank_vals) / len(flank_vals) if flank_vals else 0.0

    score = (center / flank) if flank > 0 else 0.0
    median_score = statistics.median(ratios) if ratios else 0.0

    # =-= flank 为 0 时 score 不可评估，不能记成 0 =-=
    # 侧翼信号为 0 意味着整条曲线是平的（通常是 bw 为空、或 TSS 全落在
    # 无信号区），此时比值在数学上无定义。写 0 会被下游读成
    # "测了，得分为 0，远低于阈值 6" —— 那是在报告一个不存在的测量结果。
    # 用 note 列明确标注，collect_metrics 会据此把状态写成"不可评估"。
    note = "" if flank > 0 else "flank_signal_zero_not_evaluable"

    with open(args.out, "w") as out:
        out.write("sample\ttss_enrichment\tn_tss\tcenter_signal\tflank_signal\t"
                  "tss_enrichment_median_ratio\tnote\n")
        out.write(f"{args.sample}\t{score:.3f}\t{n_tss}\t{center:.4f}\t{flank:.4f}\t"
                  f"{median_score:.3f}\t{note}\n")

    # 顺手把聚合 profile 也存下来，报告里可以直接画（不用再跑 computeMatrix）
    prof_path = args.out.replace(".tsv", ".profile.tsv")
    with open(prof_path, "w") as out:
        out.write("rel_pos\tsignal\n")
        for i, v in enumerate(profile):
            out.write(f"{i * BIN - HALF}\t{v:.6f}\n")


if __name__ == "__main__":
    main()
