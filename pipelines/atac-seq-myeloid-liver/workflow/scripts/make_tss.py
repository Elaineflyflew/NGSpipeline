#!/usr/bin/env python3
"""Generate a TSS BED from a GTF (for deepTools TSS enrichment / profile)."""
import argparse
import gzip
import re


def open_any(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def get_attr(attrs, key):
    """从 GTF 第 9 列取属性值。

    三种写法都要认，少一种就会静默返回空串：
      1) key "value";     —— GENCODE / Ensembl 原生格式（本项目用的就是这个）
      2) key="value";     —— 部分工具改写的格式（如 StringTie）
      3) key=value;       —— GFF3 风格
    只认第 2、3 种时，GENCODE 的 gene_type "protein_coding"; 一条都匹配不上，
    --protein-coding-only 会把所有基因都过滤掉，最终 tss.bed 是 0 行——
    而下游 tss_enrichment 拿到空文件只会算出 0.0，不会报错。
    """
    m = re.search(rf'{key}\s+"([^"]+)"', attrs)
    if m:
        return m.group(1)
    m = re.search(rf'{key}="([^"]+)"', attrs)
    if m:
        return m.group(1)
    m = re.search(rf"{key}=([^;]+)", attrs)
    return m.group(1) if m else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--protein-coding-only", action="store_true")
    args = ap.parse_args()

    n = 0
    with open_any(args.gtf) as fh, open(args.out, "w") as out:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene":
                continue
            chrom, start, end, strand, attrs = f[0], int(f[3]), int(f[4]), f[6], f[8]
            if args.protein_coding_only:
                biotype = get_attr(attrs, "gene_type") or get_attr(attrs, "gene_biotype")
                if biotype != "protein_coding":
                    continue
            name = get_attr(attrs, "gene_name") or get_attr(attrs, "gene_id")
            # GTF is 1-based inclusive; BED is 0-based half-open
            tss0 = start - 1 if strand == "+" else end - 1
            out.write(f"{chrom}\t{tss0}\t{tss0 + 1}\t{name}\t0\t{strand}\n")
            n += 1
    print(f"[make_tss] wrote {n} TSS")

    # 非空断言：0 行 TSS 是个"不报错的灾难"——下游算出的 TSS enrichment 会是
    # 0.0 并被判成 WARN，容易被当成"数据质量差"而不是"这里解析失败了"。
    if n == 0:
        raise SystemExit(
            "[make_tss] 解析出 0 个 TSS，几乎一定是 GTF 属性格式没认出来。\n"
            "  用 head -1 看第 9 列长什么样，再对照本文件 get_attr() 支持的模式。\n"
            f"  GTF: {args.gtf}"
        )
    if args.protein_coding_only and n < 1000:
        raise SystemExit(
            f"[make_tss] 只解析出 {n} 个 protein_coding TSS（人类应约 2 万），\n"
            "  gene_type 属性的取值可能不是 'protein_coding'，检查上面第一条提示。"
        )


if __name__ == "__main__":
    main()
