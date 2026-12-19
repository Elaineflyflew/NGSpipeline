#!/usr/bin/env python3
"""把 DiffBind 的全量报告按阈值切成差异表，并映射到固定宽度的 motif 窗。

为什么不希望 DiffBind 直接出阈值结果：
  FDR 从 0.05 改到 0.1、LFC 从 1 改到 0.58，这些调整不需要重算计数与检验。
  报告里保留全量（th = 1），这里按参数秒级重切，换阈值不重跑。

方向约定（很容易读反，写死在这里）：
  文件名是 <group1>_vs_<group2>，DiffBind 的 Fold = Conc(group1) - Conc(group2)，
  **正值表示 group1 更高** → 记为 UP。
  若把文件名写成 group2_vs_group1，UP/DOWN 会整体反过来，motif 结论也一起反。

窗口映射：
  DA 区间宽度不一，直接喂 HOMER 会有宽度偏倚（见 summit_windows.py 的说明）。
  这里把每个 DA 区间映射到与之重叠的固定 300 bp summit 窗；一个都没命中时，
  在区间中点补一个窗并标记为 fallback。
"""
import argparse
import bisect
import math
import os


def _finite(x):
    """NaN / ±Inf 一律视为"没有可用数值"。

    不挡 NaN 会造成一个具体的不一致：NaN <= fdr 和 NaN >= lfc 都是 False，
    所以主表里该行被判成 NS；但收集 BED 时用的是 `if fdr > args.fdr: continue`
    和 `if fold < args.lfc: continue`，NaN 的比较同样全是 False，于是**不会被跳过**，
    反而被收进 UP/DOWN 的 BED。结果是同一行在 TSV 里是 NS、在 BED 里是显著。
    """
    return x is not None and math.isfinite(x)


def pick_col(cols, pats):
    for p in pats:
        for c in cols:
            if c == p or c.startswith(p):
                return c
    return None


def load_windows(path):
    idx = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            start, end = int(f[1]), int(f[2])
            name = f[3] if len(f) > 3 else f"{f[0]}:{start}-{end}"
            score = int(f[4]) if len(f) > 4 and f[4].isdigit() else 1
            d = idx.setdefault(f[0], {"starts": [], "items": [], "maxw": 0})
            d["starts"].append(start)
            d["items"].append((start, end, name, score))
            d["maxw"] = max(d["maxw"], end - start)
    for d in idx.values():
        order = sorted(range(len(d["starts"])), key=lambda i: d["starts"][i])
        d["starts"] = [d["starts"][i] for i in order]
        d["items"] = [d["items"][i] for i in order]
    return idx


def windows_for(idx, chrom, start, end, half=150):
    """返回与该区间重叠的窗；没有就按中点造一个。

    回退位置必须用 `start - maxw` 而不是 `start` 再退一格。
    窗表按 start 排序，若存在宽窗 A(100-2000) 与窄窗 B(1200-1300)，
    查询区间落在 B 上时，`bisect_left(starts, start) - 1` 只会回退到 B 的前一个，
    更早的宽窗 A 被漏掉 —— 于是明明重叠的窗没被计入，该方向的差异面积被低估。
    按该染色体的最大窗宽回退，能覆盖所有可能重叠的窗。
    """
    d = idx.get(chrom)
    hits = []
    if d:
        i = bisect.bisect_left(d["starts"], start - d["maxw"])
        i = max(i, 0)
        while i < len(d["starts"]) and d["starts"][i] < end:
            s, e, name, score = d["items"][i]
            if e > start:
                hits.append((chrom, s, e, name, score))
            i += 1
    if not hits:
        center = (start + end) // 2
        hits.append((chrom, max(0, center - half), center + half, "fallback", 0))
    return hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--report", required=True)
    ap.add_argument("--windows", required=True)
    ap.add_argument("--contrast", required=True)
    ap.add_argument("--fdr", type=float, default=0.05)
    ap.add_argument("--lfc", type=float, default=1.0)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--log", default=os.devnull)
    args = ap.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    with open(args.report) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [line.rstrip("\n").split("\t") for line in fh if line.strip()]

    fold_col = pick_col(header, ["Fold"])
    fdr_col = pick_col(header, ["FDR"])
    if fold_col is None or fdr_col is None:
        raise SystemExit("[diff_peaks] 报告里找不到 Fold / FDR 列：%s" % ",".join(header))
    fi, qi = header.index(fold_col), header.index(fdr_col)
    # 区间列：DiffBind 报告前 3 列是 seqnames/start/end（CSV 读回后可能带引号）
    ci = {name: i for i, name in enumerate(header)}

    win_idx = load_windows(args.windows)

    out_tsv = os.path.join(args.outdir, f"{args.contrast}.diff.tsv")
    with open(out_tsv, "w") as out:
        out.write("\t".join(header + ["direction"]) + "\n")
        n_up = n_down = n_ns = n_not_testable = 0
        for f in rows:
            try:
                fold = float(f[fi])
                fdr = float(f[qi])
            except (ValueError, IndexError):
                # =-= 解析不出数值 ≠ 不显著 =-=
                # 原来这里直接 continue，这些行在 TSV 里连 direction 列都没有值。
                # 后果是 n_intervals_tested 与"UP+DOWN+NS"对不上总数，
                # 而且读者会把它们默默算进分母，以为"检验了但不显著"。
                direction = "NOT_TESTABLE"
                n_not_testable += 1
                out.write("\t".join(f + [direction]) + "\n")
                continue
            if not (_finite(fold) and _finite(fdr)):
                # 有限性检查放在判定之前，且与 collect() 用**同一套**规则，
                # 保证 TSV 的 direction 与 BED 的收录范围严格一致。
                # NaN 和 inf 是"无法判定"，与"判了但不显著"必须分开报：
                # NaN <= 0.05 和 NaN >= 1 同时为 False，混进 NS 会掩盖
                # 上游归一化/计数阶段的异常（全 NaN 的报告看起来只是"没差异"）。
                direction = "NOT_TESTABLE"
                n_not_testable += 1
            elif fdr <= args.fdr and fold >= args.lfc:
                direction = "UP"
                n_up += 1
            elif fdr <= args.fdr and fold <= -args.lfc:
                direction = "DOWN"
                n_down += 1
            else:
                direction = "NS"
                n_ns += 1
            out.write("\t".join(f + [direction]) + "\n")

    def collect(direction):
        """返回 {window_key: [window, 支撑该方向的 |Fold| 累加]}。"""
        seen = {}
        for f in rows:
            try:
                fold = float(f[fi]); fdr = float(f[qi])
            except (ValueError, IndexError):
                continue
            if not (_finite(fold) and _finite(fdr)):
                continue
            if fdr > args.fdr:
                continue
            if direction == "UP" and fold < args.lfc:
                continue
            if direction == "DOWN" and fold > -args.lfc:
                continue
            chrom = f[ci.get("seqnames", 0)].strip('"')
            # =-= DiffBind 的 start 是 1-based（GRanges），BED 是 0-based =-=
            # dba.report 直接来自 GRanges，start 从 1 开始计数；而本脚本读的窗表
            # 是 BED（0-based half-open）。不减 1 会让每次重叠判定整体右移 1 bp，
            # 并且 fallback 窗的中点也偏 1 bp。300 bp 窗里 1 bp 看似无关紧要，
            # 但这类偏差会在"恰好落在窗边界"的区域上系统性地决定命中/不命中的结果。
            start = int(float(f[ci.get("start", 1)])) - 1
            end = int(float(f[ci.get("end", 2)]))
            for w in windows_for(win_idx, chrom, start, end):
                key = (w[0], w[1], w[2])
                if key not in seen:
                    seen[key] = [w, 0.0]
                seen[key][1] += abs(fold)
        return seen

    win_sets = {d: collect(d) for d in ("UP", "DOWN")}
    # 同一个 300 bp 窗不可能既上调又下调。两侧都命中时按"支撑该方向的 |Fold| 之和"
    # 判给更强的一侧；完全打平说明该窗内方向混乱，两侧都剔除。
    # 直接全删会丢掉真实的单向窗口（邻窗的小峰常常反向），所以不做无条件删除。
    ambiguous = 0
    for key in set(win_sets["UP"]) & set(win_sets["DOWN"]):
        w_up = win_sets["UP"][key][1]
        w_dn = win_sets["DOWN"][key][1]
        if w_up > w_dn:
            del win_sets["DOWN"][key]
        elif w_dn > w_up:
            del win_sets["UP"][key]
        else:
            del win_sets["DOWN"][key]; del win_sets["UP"][key]
            ambiguous += 1

    for direction in ("UP", "DOWN"):
        path = os.path.join(args.outdir, f"{args.contrast}.{direction}.bed")
        with open(path, "w") as out:
            for key in sorted(win_sets[direction]):
                chrom, s, e, name, score = win_sets[direction][key][0]
                out.write(f"{chrom}\t{s}\t{e}\t{name}\t{score}\t.\n")

    n_up_win = sum(1 for _ in open(os.path.join(args.outdir, f"{args.contrast}.UP.bed")))
    n_down_win = sum(1 for _ in open(os.path.join(args.outdir, f"{args.contrast}.DOWN.bed")))

    with open(os.path.join(args.outdir, f"{args.contrast}.stats.tsv"), "w") as fh:
        fh.write("key\tvalue\n")
        fh.write(f"contrast\t{args.contrast}\n")
        fh.write(f"n_intervals_total\t{len(rows)}\n")
        fh.write(f"n_intervals_tested\t{n_up + n_down + n_ns}\n")
        fh.write(f"fdr_threshold\t{args.fdr}\n")
        fh.write(f"lfc_threshold\t{args.lfc}\n")
        fh.write(f"n_up\t{n_up}\n")
        fh.write(f"n_down\t{n_down}\n")
        fh.write(f"n_not_significant\t{n_ns}\n")
        fh.write(f"n_not_testable\t{n_not_testable}\n")
        fh.write(f"n_up_windows\t{n_up_win}\n")
        fh.write(f"n_down_windows\t{n_down_win}\n")
        fh.write(f"n_ambiguous_windows\t{ambiguous}\n")

    with open(args.log, "a") as fh:
        fh.write(f"[diff_peaks] {args.contrast}: 总区间={len(rows)} "
                 f"可检验={n_up + n_down + n_ns}（其中 UP={n_up} DOWN={n_down} NS={n_ns}）"
                 f" 不可检验={n_not_testable} "
                 f"(FDR<={args.fdr}, |LFC|>={args.lfc}) → UP窗={n_up_win} DOWN窗={n_down_win}\n")
        if n_not_testable:
            fh.write(f"[diff_peaks] 警告：{n_not_testable} 个区间 Fold/FDR 为 NaN/inf 或无法解析，"
                     "已标 NOT_TESTABLE、既不算显著也不算不显著；"
                     "若占比很高，先查 DiffBind 归一化是否失败（见 diffbind_method.txt）\n")
        if ambiguous:
            fh.write(f"[diff_peaks] 双向冲突窗 {ambiguous} 个（|Fold| 打平，两侧剔除）\n")
        if n_up + n_down == 0:
            fh.write("[diff_peaks] 没有显著区间：n=2 vs 2 时这很常见，"
                     "先看 PCA/相关性图确认样本是否聚在组内，再考虑放宽 FDR 或改用探索性表述\n")


if __name__ == "__main__":
    main()
