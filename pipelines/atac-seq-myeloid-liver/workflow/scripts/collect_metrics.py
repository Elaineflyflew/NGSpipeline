#!/usr/bin/env python3
"""把散落在各步骤的 tsv 汇总成一张统一口径的 metrics 表。

统一五列（step / sample / key / value / unit / benchmark / status），
好处是报告、论文补充表、下次换数据集时的对照，都用同一张表，不用重新翻日志。

status 只有三种：PASS / WARN / NA。
  NA 用在"没有跑"（比如没做 markdup、没开 IDR），而不是"没通过"——
  两者混淆会让人去修一个根本不存在的问题。
"""
import argparse
import glob
import os


def read_kv(path, sep="\t"):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split(sep)
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split(sep))))
    return rows


def read_table(path, required, sep="\t"):
    """读 tsv，并校验必需列存在；缺列返回 None（附原因）。

    =-= 为什么必须校验表头 =-=
    qc/tss/ 目录里同时躺着两种 tsv：
        {sample}.tsv          -> sample / tss_enrichment / ...   （评分，要的）
        {sample}.profile.tsv  -> rel_pos / signal                （聚合曲线，画图用的）
    原来用 glob("qc/tss/*.tsv") 一把捞，profile.tsv 也会进来，然后 d["sample"]
    直接 KeyError: 'sample'，整张 metrics 表生不出来。
    文件名过滤是脆的（以后再加别的 tsv 又会漏），所以这里改成按表头判断：
    拿不到必需列就当它不是评分文件，跳过并记一行日志，不静默、也不崩。
    """
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split(sep)
        missing = [c for c in required if c not in header]
        if missing:
            return None, f"缺列 {','.join(missing)}（表头：{','.join(header[:6])}）"
        rows = []
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split(sep))))
    if not rows:
        return None, "文件为空（只有表头）"
    return rows, ""


def num(x, default=None):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--out", required=True)
    # =-= 显式给样本名，而不是扫目录 =-=
    # 扫目录的问题不只是"多捞到 profile.tsv"，还有"少捞到"：
    # 某个样本的 tsv 因为没有跑到而缺失时，扫目录会安静地少一行，
    # metrics 表照样生成、报告照样 PASS（all_pass 只检查已收集到的记录）。
    # 传进样本清单后，缺哪个样本是可以被断言出来的。
    ap.add_argument("--samples", default="",
                    help="逗号分隔的样本名；给定时按此清单逐一读取并要求齐全")
    ap.add_argument("--min-frip", type=float, default=0.20)
    ap.add_argument("--min-tss", type=float, default=6.0)
    ap.add_argument("--max-chrm", type=float, default=0.05)
    ap.add_argument("--max-dup", type=float, default=0.50)
    ap.add_argument("--min-peaks", type=float, default=20000)
    ap.add_argument("--min-nfr-fraction", type=float, default=0.30)
    ap.add_argument("--min-proper-pair", type=float, default=0.80)
    ap.add_argument("--min-pair-complete", type=float, default=0.90)
    args = ap.parse_args()

    rows = []   # (step, sample, key, value, unit, benchmark, status)
    samples_given = [s for s in args.samples.split(",") if s]
    skipped = []   # 被跳过的文件及原因，最后统一打印，避免静默丢数据

    def add(step, sample, key, value, unit="", bench="", status="NA"):
        rows.append((step, sample, key, value, unit, bench, status))

    # ---------------- 单样本 QC
    # 有 --samples 就按清单读；没有才回退到扫目录（并逐个校验表头）。
    def tsv_paths(subdir, required, suffix=".tsv"):
        """返回 [(sample_or_None, path)]，只包含表头合格的文件。"""
        out = []
        if samples_given:
            for s in samples_given:
                p = os.path.join(args.outdir, subdir, f"{s}{suffix}")
                if not os.path.exists(p):
                    skipped.append(f"{subdir}: 缺文件 {os.path.basename(p)}")
                    continue
                rows_, why = read_table(p, required)
                if rows_ is None:
                    skipped.append(f"{subdir}/{os.path.basename(p)}: {why}")
                    continue
                out.append((s, p))
        else:
            for p in sorted(glob.glob(os.path.join(args.outdir, subdir, "*.tsv"))):
                rows_, why = read_table(p, required)
                if rows_ is None:
                    skipped.append(f"{subdir}/{os.path.basename(p)}: {why}")
                    continue
                out.append((None, p))
        return out

    for s_name, path in tsv_paths("qc/bam", ["sample", "reads_raw", "reads_filt"]):
        d = read_kv(path)[0]
        s = s_name or d["sample"]
        add("01_align", s, "reads_raw", d["reads_raw"], "reads", "", "NA")
        add("01_align", s, "reads_filt", d["reads_filt"], "reads", "", "NA")
        pp = num(d.get("proper_pair_rate"))
        add("01_align", s, "proper_pair_rate", f"{pp:.3f}", "ratio",
            f">={args.min_proper_pair}", "PASS" if pp is not None and pp >= args.min_proper_pair else "WARN")
        dup = num(d.get("dup_rate"))
        add("01_align", s, "dup_rate", d.get("dup_rate", "NA"), "ratio",
            f"<={args.max_dup}", "NA" if dup is None else ("PASS" if dup <= args.max_dup else "WARN"))
        cm = num(d.get("chrM_rate"))
        add("01_align", s, "chrM_rate", f"{cm:.3f}" if cm is not None else "NA", "ratio",
            f"<={args.max_chrm}", "PASS" if cm is not None and cm <= args.max_chrm else "WARN")
        fr = num(d.get("FRiP"))
        add("05_peak", s, "FRiP", f"{fr:.3f}" if fr is not None else "NA", "ratio",
            f">={args.min_frip}", "PASS" if fr is not None and fr >= args.min_frip else "WARN")
        delta = num(d.get("FRiP_delta"))
        add("05_peak", s, "FRiP_delta", f"{delta:.3f}" if delta is not None else "NA", "ratio",
            "<=0.02", "PASS" if delta is not None and delta <= 0.02 else "WARN")
        pc = num(d.get("peak_count"))
        add("05_peak", s, "peak_count", d.get("peak_count", "NA"), "peaks",
            f">={int(args.min_peaks)}", "PASS" if pc is not None and pc >= args.min_peaks else "WARN")

    # ---------------- 成对完整性
    # 这个指标存在的唯一目的：让"有效深度"不等于 reads_filt。
    # 缺文件时不报 WARN 也不崩，只在 integrity 段里留个记录。
    for s_name, path in tsv_paths("qc/pair", ["sample", "key", "value"]):
        d = {r["key"]: r["value"] for r in read_kv(path)}
        tot = num(d.get("templates_total"))
        comp = num(d.get("templates_complete"))
        orp = num(d.get("templates_orphan"))
        add("02_pair", s_name or "-", "templates_complete",
            d.get("templates_complete", "NA"), "templates", "", "NA")
        add("02_pair", s_name or "-", "templates_orphan",
            d.get("templates_orphan", "NA"), "templates", "", "NA")
        if tot and comp is not None and tot > 0:
            rate = comp / tot
            add("02_pair", s_name or "-", "pair_complete_rate", f"{rate:.3f}", "ratio",
                f">={args.min_pair_complete}",
                "PASS" if rate >= args.min_pair_complete else "WARN")

    # ---------------- TSS
    # 这里就是原来崩的地方：glob("qc/tss/*.tsv") 会把 {sample}.profile.tsv
    # （只有 rel_pos / signal 两列）也捞进来，d["sample"] 直接 KeyError。
    # 现在按表头必需列过滤，profile.tsv 会被识别为"不是评分文件"而不是报错。
    for s_name, path in tsv_paths("qc/tss", ["sample", "tss_enrichment"]):
        d = read_kv(path)[0]
        s = s_name or d["sample"]
        t = num(d.get("tss_enrichment"))
        # =-= 0 不代表"测了但不富集"，可能是"没有可用 TSS" =-=
        # tss_enrichment.py 在零背景时会写 0。直接判 WARN 会让人去查切口质量，
        # 而真实原因可能是注释里一个 protein_coding TSS 都没取到。
        note = (d.get("note") or "").strip()
        if t is not None and t == 0 and note:
            add("04_qc", s, "tss_enrichment", "NA", "score",
                f">={args.min_tss}", "WARN")
            add("04_qc", s, "tss_enrichment_note", note, "", "", "WARN")
            continue
        add("04_qc", s, "tss_enrichment", f"{t:.2f}" if t is not None else "NA", "score",
            f">={args.min_tss}", "PASS" if t is not None and t >= args.min_tss else "WARN")

    # ---------------- 片段分档
    for s_name, path in tsv_paths("qc/fragment_class", ["sample", "class", "fraction"]):
        sample = s_name
        for d in read_kv(path):
            sample = s_name or d["sample"]
            cls = d["class"]
            frac = num(d.get("fraction"))
            if cls in ("nfr", "nf", "mono", "poly"):
                bench = f">={args.min_nfr_fraction}" if cls == "nfr" else ""
                status = "NA"
                if cls == "nfr" and frac is not None:
                    status = "PASS" if frac >= args.min_nfr_fraction else "WARN"
                add("03_fragment", sample, f"{cls}_fraction",
                    f"{frac:.3f}" if frac is not None else "NA", "ratio", bench, status)

    # ---------------- consensus
    cpath = os.path.join(args.outdir, "consensus", "consensus_stats.tsv")
    if os.path.exists(cpath):
        for d in read_kv(cpath):
            add("06_consensus", "-", d["key"], d["value"], "", "", "NA")

    # ---------------- 差异
    for path in sorted(glob.glob(os.path.join(args.outdir, "diffbind", "*.stats.tsv"))):
        contrast = None
        for d in read_kv(path):
            if d["key"] == "contrast":
                contrast = d["value"]
            else:
                add("07_diffbind", contrast or "-", d["key"], d["value"], "", "", "NA")

    # ---------------- footprint
    bd = os.path.join(args.outdir, "tobias", "bindetect", "bindetect_results.txt")
    if os.path.exists(bd):
        with open(bd) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            body = [ln.rstrip("\n").split("\t") for ln in fh if ln.strip()]
        # =-= 列名必须按 TOBIAS 的真实输出识别 =-=
        # BINDetect 的差异 p 值列形如 `{cond1}_{cond2}_pvalue`（本项目即 MGUS_MM_pvalue），
        # 而不是 p.value.change。原来只认三个写死的名字，于是一个都匹配不上，
        # n_sig 恒为 0，报告里就写成"0 个 TF 有 footprint 变化"——这是**假阴性**，
        # 比不写还糟：它会让人以为"确实没有变化"，而事实是"根本没读进来"。
        pcol = None
        for name in header:
            low = name.lower()
            if low in ("p.value.change", "pvalue.change", "p-value.change"):
                pcol = name
                break
            if low.endswith(("_pvalue", "_p-value", "_p.value", "_padj")):
                pcol = name
                break
        n_motif = sum(1 for f in body if len(f) >= len(header))
        if pcol is None:
            # 读不到 p 值列时写 NA（"没算"），绝不写 0（"算了但没有"）
            add("08_footprint", "-", "tfs_with_footprint_change", "NA", "TFs", "p<0.05", "NA")
            add("08_footprint", "-", "bindetect_pvalue_column",
                "NOT_FOUND(" + ",".join(header[:4]) + ")", "", "", "WARN")
        else:
            pi = header.index(pcol)
            n_sig = 0
            n_valid = 0
            n_nan = 0
            for f in body:
                if len(f) < len(header):
                    continue
                p = num(f[pi])
                if p is None:
                    # TOBIAS 在某个 motif 上无法计算时会写 NaN / inf。
                    # 这些行既不是显著也不是不显著，必须单独计数——
                    # 混进分母会把"算不出来"算成"不显著"。
                    n_nan += 1
                    continue
                n_valid += 1
                if p < 0.05:
                    n_sig += 1
            add("08_footprint", "-", "tfs_tested_footprint", n_motif, "motifs", "", "NA")
            add("08_footprint", "-", "bindetect_pvalue_column", pcol, "", "", "NA")
            add("08_footprint", "-", "bindetect_pvalue_valid", n_valid, "motifs", "", "NA")
            if n_nan:
                add("08_footprint", "-", "bindetect_pvalue_nonfinite", n_nan, "motifs",
                    "", "WARN")
            if n_valid == 0:
                # 全 NaN 时写 0 会被读成"测了 0 个有变化"，实际是一个都没算出来
                add("08_footprint", "-", "tfs_with_footprint_change", "NA", "TFs",
                    "p<0.05", "NA")
                add("08_footprint", "-", "bindetect_status",
                    "pvalue_all_nonfinite", "", "", "WARN")
            else:
                add("08_footprint", "-", "tfs_with_footprint_change", n_sig,
                    "TFs", "p<0.05", "NA")
    else:
        add("08_footprint", "-", "tfs_with_footprint_change", "NA", "motifs",
            "p<0.05", "NA")
        add("08_footprint", "-", "bindetect_status", "not_run", "", "", "NA")

    # ---------------- 数据完整性自述
    # =-= 报告不能只知道自己读到什么，还得知道自己"少读了什么" =-=
    # 报告侧的 all_pass() 只检查已收集到的记录。若某个样本的 tsv 根本没生成，
    # metrics.tsv 少一行，报告界面上并不会显示异常，仍然是 PASS。
    # 这里把"应有几个样本 / 实际凑齐几个"写进表里，让完整性成为一条可检验的记录，
    # 而不是靠人回想"这次是不是 4 个样本"。
    if samples_given:
        for d_, key in (("qc/bam", "bam"), ("qc/pair", "pair"), ("qc/tss", "tss"),
                        ("qc/fragment_class", "fragment_class")):
            found = set()
            for p_ in sorted(glob.glob(os.path.join(args.outdir, d_, "*.tsv"))):
                tb, _ = read_table(p_, ["sample"])
                if tb and tb[0].get("sample") in samples_given:
                    found.add(tb[0]["sample"])
            add("00_integrity", "-", f"samples_with_{key}",
                f"{len(found)}/{len(samples_given)}", "samples", "", "NA")
            miss = [s for s in samples_given if s not in found]
            if miss:
                add("00_integrity", "-", f"missing_{key}_samples",
                    ",".join(miss), "", "", "WARN")
    for msg in skipped:
        add("00_integrity", "-", "skipped_input", msg, "", "", "WARN")

    # ---------------- 写表
    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write("step\tsample\tkey\tvalue\tunit\tbenchmark\tstatus\n")
        for r in rows:
            fh.write("\t".join(str(x) for x in r) + "\n")


if __name__ == "__main__":
    main()
