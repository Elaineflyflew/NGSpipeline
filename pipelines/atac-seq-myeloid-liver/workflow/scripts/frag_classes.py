#!/usr/bin/env python3
"""把过滤后的 ATAC BAM 按片段长度分成四档，各写一个 BAM。

为什么分档（而不是"过滤掉单核小体"就完事）：
  - nf   <=100bp  ：TF 结合位点几乎都在无核小体区，footprint 只该用这一档
  - nfr  <=147bp  ：无核小体片段全长（147 = 核小体核心 DNA），call 出来的峰更贴 TF 位点
  - mono 148-294  ：单核小体片段，call 出来的峰反映核小体排布，是用来做对照的
  - poly >294     ：多核小体，跨多个开放区，两端落在不同位点，任何路线都不该用它 call peak

分档口径：在**未做 Tn5 偏移**的 BAM 上按 |TLEN| 分。
  proper pair 下 TLEN 就等于片段跨度（rightmost - leftmost + 1），而 147/294 是
  DNA 片段的物理长度，本来就该在未偏移坐标上量。若拿 shift.bam 分档，片段会整体
  短 9bp，阈值就错位了 —— 这也是为什么本流程的 frag 分档只吃 filt.bam。

用法：
  frag_classes.py --bam s.filt.bam --sample S --outdir bam/frag --qc qc/x.tsv
"""
import argparse
import os
import subprocess


def sh(cmd):
    return subprocess.check_output(cmd, shell=True, text=True).strip()


def span_expr(lo, hi):
    """|TLEN| in [lo, hi] 且 TLEN 非 0（samtools 过滤表达式，需要 >= 1.16）。"""
    return (
        f"(tlen >= {lo} && tlen <= {hi}) || (tlen <= -{lo} && tlen >= -{hi})"
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bam", required=True)
    ap.add_argument("--sample", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--qc", required=True)
    ap.add_argument("--nf-max", type=int, default=100)
    ap.add_argument("--nfr-max", type=int, default=147)
    ap.add_argument("--mono-max", type=int, default=294)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--log", default=os.devnull)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)
    os.makedirs(os.path.dirname(args.qc) or ".", exist_ok=True)

    classes = [
        ("nf",   1,               args.nf_max,   "nucleosome_free_le%d" % args.nf_max),
        ("nfr",  1,               args.nfr_max,  "nucleosome_free_le%d" % args.nfr_max),
        ("mono", args.nfr_max + 1, args.mono_max, "mono_nucleosome"),
        ("poly", args.mono_max + 1, 10 ** 6,      "poly_nucleosome"),
    ]

    # 分母：proper pair 的 primary reads（每条 fragment 的两条 mate 都算，占比不受影响）
    total = int(sh(f"samtools view -c -f 0x2 -F 0x904 {args.bam}"))
    if total == 0:
        raise SystemExit("[frag_classes] 没有 proper pair 的 read，检查比对参数")

    rows = []
    for name, lo, hi, desc in classes:
        out = os.path.join(args.outdir, f"{args.sample}.{name}.bam")
        expr = span_expr(lo, hi)
        subprocess.run(
            f"samtools view -@ {args.threads} -b -f 0x2 -F 0x904 -e '{expr}' "
            f"{args.bam} -o {out}",
            shell=True, check=True,
        )
        subprocess.run(f"samtools index {out}", shell=True, check=True)
        n = int(sh(f"samtools view -c {out}"))
        rows.append((name, desc, n, n / total, lo, hi))

    with open(args.qc, "w") as fh:
        fh.write("sample\tclass\tdescription\treads\tfraction\tmin_bp\tmax_bp\n")
        for name, desc, n, frac, lo, hi in rows:
            fh.write(f"{args.sample}\t{name}\t{desc}\t{n}\t{frac:.4f}\t{lo}\t{hi}\n")

    with open(args.log, "a") as fh:
        fh.write(f"[frag_classes] {args.sample}: proper pairs reads={total}\n")
        for name, desc, n, frac, lo, hi in rows:
            fh.write(f"  {name:5s} {lo}-{hi}\t{n}\t{frac:.3f}\n")


if __name__ == "__main__":
    main()
