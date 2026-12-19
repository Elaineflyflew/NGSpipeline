#!/usr/bin/env python3
"""单样本 ATAC QC 主表。

指标与口径：
  reads_raw        过滤前 primary reads（分母统一用这个）
  proper_pair_rate proper pair 占 primary 的比例（<0.8 说明比对/建库有问题）
  dup_rate         标记为 duplicate 的比例（从 markdup.bam 统计；没做 markdup 时写 NA，
                   不能写 0 —— bowtie2 不打 0x400，flagstat 的 duplicates 恒为 0，
                   报 0% 会被读成"没有重复"，是假信息）
  chrM_rate        线粒体 reads 占比（从过滤前 BAM 的 idxstats 统计；过滤后已无 chrM）
  FRiP             落在峰内的 reads 占比，两种算法各算一遍
  FRiP_delta       两算法之差，>0.02 说明有一边读错了文件

FRiP 为什么要双算法：
  samtools view -L 依赖 BED 的区间语义与自身的区间合并实现，bedtools intersect 走的是
  另一套代码。两者一致才说明"峰文件、BAM、染色体命名"三者对齐。差得多的时候停下来
  查文件，比在论文里解释"FRiP 偏低"便宜得多。
"""
import argparse
import os
import subprocess


def sh(cmd):
    return subprocess.check_output(cmd, shell=True, text=True).strip()


def count(cmd):
    return int(sh(cmd))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True, help="过滤后的 BAM")
    ap.add_argument("--raw", required=True, help="过滤前 BAM（markdup 或 sorted）")
    ap.add_argument("--peaks", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--log", default=os.devnull)
    ap.add_argument("--dedup", default="true")
    args = ap.parse_args()

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)

    reads_raw = count(f"samtools view -c -F 0x904 {args.raw}")
    proper = count(f"samtools view -c -f 0x2 -F 0x904 {args.raw}")
    dedup = str(args.dedup).lower() in ("1", "true", "yes")
    dup = count(f"samtools view -c -f 0x400 -F 0x904 {args.raw}") if dedup else None

    # chrM 只能在过滤前统计（过滤后已无 chrM）
    idx = sh(f"samtools idxstats {args.raw}")
    mapped, chrm = 0, 0
    for line in idx.splitlines():
        f = line.split("\t")
        if len(f) < 3:
            continue
        mapped += int(f[2])
        if f[0] in ("chrM", "MT", "chrMT"):
            chrm += int(f[2])

    reads_filt = count(f"samtools view -c -F 0x904 {args.bam}")

    frip_a = count(f"samtools view -c -L {args.peaks} {args.bam}")
    frip_b = count(
        f"bedtools intersect -u -a {args.bam} -b {args.peaks} | samtools view -c -F 0x904"
    )

    peak_count = sum(1 for line in open(args.peaks) if line.strip() and not line.startswith("#"))

    fr_a = frip_a / reads_filt if reads_filt else 0.0
    fr_b = frip_b / reads_filt if reads_filt else 0.0

    with open(args.out, "w") as fh:
        fh.write("sample\treads_raw\tproper_pair_rate\tdup_rate\tchrM_rate\t"
                 "reads_filt\tFRiP\tFRiP_bedtools\tFRiP_delta\tpeak_count\n")
        fh.write("{}\t{}\t{:.4f}\t{}\t{:.4f}\t{}\t{:.4f}\t{:.4f}\t{:.4f}\t{}\n".format(
            args.sample, reads_raw,
            proper / reads_raw if reads_raw else 0.0,
            ("%.4f" % (dup / reads_raw)) if (dedup and reads_raw) else "NA",
            chrm / mapped if mapped else 0.0,
            reads_filt, fr_a, fr_b, abs(fr_a - fr_b), peak_count))

    with open(args.log, "a") as fh:
        fh.write(f"[qc_bam] {args.sample}: raw={reads_raw} filt={reads_filt} "
                 f"FRiP={fr_a:.4f}/{fr_b:.4f} delta={abs(fr_a - fr_b):.4f}\n")
        if abs(fr_a - fr_b) > 0.02:
            fh.write("[qc_bam] WARNING: 两种 FRiP 算法差 >0.02，"
                     "先确认峰文件与 BAM 的染色体命名一致（chr1 vs 1）\n")


if __name__ == "__main__":
    main()
