#!/usr/bin/env python3
"""把 metrics.tsv + 关键图拼成一个可转发的单文件 HTML 报告。

设计目标：打开这一个文件就能回答三个问题
  1) 这批数据能不能用？（FRiP / TSS / chrM / NFR 比例 / 相关性）
  2) 差异分析的结果能不能当真？（样本量、FRiP 双算法一致性、显著区间数、PCA）
  3) footprint 层跑出来了吗？有多少个 TF 的 footprint 有变化？
所有判断都只引用 metrics.tsv 里的数字，不在报告里临时算指标 —— 报告与表必须一致。
"""
import argparse
import base64
import datetime
import math
import os

NPG = ["#E64B35", "#4DBBD5", "#00A087", "#3C5488", "#F39B7F", "#8491B4"]

CSS = """
body{font-family:-apple-system,"Helvetica Neue","PingFang SC","Microsoft YaHei",sans-serif;
     margin:0;padding:32px 40px;color:#222;background:#fafafa;line-height:1.6;}
h1{font-size:24px;margin:0 0 4px 0;color:#3C5488;}
h2{font-size:18px;margin:32px 0 12px 0;padding-left:10px;border-left:4px solid #E64B35;}
.sub{color:#666;font-size:13px;margin-bottom:24px;}
table{border-collapse:collapse;background:#fff;font-size:13px;margin:8px 0 16px 0;
      box-shadow:0 1px 3px rgba(0,0,0,.08);}
th,td{border:1px solid #e6e6e6;padding:6px 10px;text-align:left;}
th{background:#3C5488;color:#fff;font-weight:500;}
tr:nth-child(even) td{background:#f7f8fa;}
.pass{color:#00A087;font-weight:600;}
.warn{color:#E64B35;font-weight:600;}
.na{color:#999;}
.badge{display:inline-block;padding:10px 16px;border-radius:6px;margin:0 12px 12px 0;
       font-size:14px;background:#fff;box-shadow:0 1px 3px rgba(0,0,0,.08);}
.badge b{display:block;font-size:16px;margin-top:2px;}
img{max-width:860px;width:100%;border:1px solid #eee;background:#fff;margin:8px 0 4px 0;}
.note{background:#fff;border-left:3px solid #4DBBD5;padding:10px 14px;font-size:13px;color:#333;}
code{background:#eef1f6;padding:1px 5px;border-radius:3px;font-size:12px;}
"""


def read_metrics(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            if line.strip():
                rows.append(dict(zip(header, line.rstrip("\n").split("\t"))))
    return rows


def img_tag(path):
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return ""
    ext = "png" if path.lower().endswith(".png") else "jpeg"
    with open(path, "rb") as fh:
        b64 = base64.b64encode(fh.read()).decode()
    return f'<img src="data:image/{ext};base64,{b64}" alt="{os.path.basename(path)}">'


def status_cell(s):
    cls = {"PASS": "pass", "WARN": "warn"}.get(s, "na")
    return f'<td class="{cls}">{s}</td>'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--metrics", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--project", default="ATAC-seq")
    ap.add_argument("--genome", default="")
    ap.add_argument("--samples", default="")
    ap.add_argument("--contrast", default="")
    args = ap.parse_args()

    rows = read_metrics(args.metrics)
    samples = [s for s in args.samples.split(",") if s]
    base = os.path.dirname(os.path.dirname(args.out))

    by_key = {}
    for r in rows:
        by_key.setdefault(r["key"], []).append(r)

    # ------------------------------ 三层判断
    def _finite(v):
        try:
            return math.isfinite(float(v))
        except (TypeError, ValueError):
            return False

    def coverage(key):
        """该指标是否覆盖配置里的每个样本：齐全、每样本恰一条、数值有限。"""
        rs = by_key.get(key, [])
        if not rs:
            return False, f"{key} 无记录"
        if not samples:
            return True, ""
        seen = {}
        for r in rs:
            seen.setdefault(r["sample"], []).append(r)
        missing = [s for s in samples if s not in seen]
        if missing:
            return False, f"{key} 缺样本 {','.join(missing)}"
        multi = [s for s, v in seen.items() if len(v) != 1]
        if multi:
            return False, f"{key} 样本重复 {','.join(multi)}"
        extra = [s for s in seen if s not in samples]
        if extra:
            return False, f"{key} 含配置外样本 {','.join(extra)}"
        bad = [s for s in samples if not _finite(seen[s][0]["value"])]
        if bad:
            return False, f"{key} 数值非有限 {','.join(bad)}"
        return True, ""

    def all_pass(keys, sample_level=True):
        """返回 (是否全部通过, 未通过原因列表)。

        =-= 完整性必须在这里校验 =-=
        原来只检查"已收集到的记录"：只要拿到的几行都是 PASS 就判 PASS。
        于是只跑了一个样本（配置两个）时，报告仍然显示"数据可用性 PASS"——
        这不是阈值判断的问题，是把"缺数据"读成了"数据合格"。
        现在三个条件一起要求：样本齐全、每样本一条、数值可解析。
        """
        reasons = []
        for k in keys:
            rs = by_key.get(k, [])
            if not rs:
                reasons.append(f"{k}：无记录")
                continue
            if sample_level:
                ok, why = coverage(k)
                if not ok:
                    reasons.append(why)
                    continue
            if all(r["status"] == "NA" for r in rs):
                reasons.append(f"{k}：全部 NA（未评估）")
                continue
            bad = [r for r in rs if r["status"] == "WARN"]
            if bad:
                reasons.append(f"{k}：{len(bad)}/{len(rs)} 条 WARN")
        return (len(reasons) == 0), reasons

    # =-= 成对完整性也进"数据可用性" =-=
    # 它不在原来的四项里，但逻辑上必须一起看：reads_filt 把孤儿 read 也算进去了，
    # 真正能被 fragment 长度 / featureCounts -p 用掉的只有完整配对。
    # 若只把它作为 WARN 行显示在下面，而徽标仍写 PASS，读者会以为一切正常。
    DATA_KEYS = [("FRiP", "FRiP"), ("tss_enrichment", "TSS"),
                 ("chrM_rate", "chrM"), ("nfr_fraction", "NFR"),
                 ("pair_complete_rate", "成对完整性")]
    data_ok, data_why = all_pass([k for k, _ in DATA_KEYS])

    frip_ok, frip_why = all_pass(["FRiP_delta"])

    # =-= 差异统计要能区分"0 个"和"没读到"，且必须锁定当前 contrast =-=
    # 两个历史 bug 都出在这里：
    #   1) 原来 `next(..., "0")` 在 n_up 记录缺失时也返回 "0"，报告写
    #      "0 个显著区间"，读者会以为统计做完了、确实没有差异——
    #      实际可能是 diff_peaks 没跑或路径对不上。
    #   2) 换过数据集后 metrics.tsv 会同时躺着旧 contrast（MGUS_vs_MM）
    #      和当前 contrast（Myeloid_vs_Liver）的记录，`up_rec[0]` 取的是
    #      **文件里第一条**，恰好是陈旧的旧对比，于是报告显示旧对比的
    #      "0 个显著区间"，与当前对比完全对不上。
    #   现在按 args.contrast 精确锁定记录：取不到就按"未统计"处理，绝不回退到别的对比。
    def _contrast_rec(key):
        """取 key 指标里属于当前 contrast 的那条记录；没有则返回 None。"""
        rs = by_key.get(key, [])
        if not args.contrast:
            # 没指定 contrast 时退化为取第一条（向后兼容单对比场景）
            return rs[0] if rs else None
        return next((r for r in rs if r["sample"] == args.contrast), None)

    up_rec = _contrast_rec("n_up")
    down_rec = _contrast_rec("n_down")
    if up_rec is None or down_rec is None:
        n_da = None
    else:
        try:
            n_da = int(float(up_rec["value"])) + int(float(down_rec["value"]))
        except (ValueError, TypeError):
            n_da = None
    diff_contrast = up_rec["sample"] if up_rec is not None else None
    contrast_mismatch = bool(args.contrast and diff_contrast
                            and diff_contrast != args.contrast)
    n_total_rec = _contrast_rec("n_intervals_total")
    n_untest_rec = _contrast_rec("n_not_testable")
    n_total = n_total_rec["value"] if n_total_rec is not None else None
    n_untest = n_untest_rec["value"] if n_untest_rec is not None else None

    tfs = next((r["value"] for r in by_key.get("tfs_with_footprint_change", [])), None)
    # =-= "NA" 不等于"已运行" =-=
    # collect_metrics 在读不到 p 值列时会写 NA（"没算"），关闭 TOBIAS 时也会写 NA。
    # 直接用 `tfs is not None` 判断会把这两种情况都当成"BINDetect 已完成 0 个变化"，
    # 在徽标上显示"NA 个 TF 有变化 / BINDetect 已完成"，比不显示更糟。
    # 只有真能转成整数时才算"有结果"。
    try:
        tfs_val = int(float(tfs)) if tfs is not None else None
    except (TypeError, ValueError):
        tfs_val = None
    fp_note = next((r["value"] for r in by_key.get("bindetect_status", [])), "")
    fp_col = next((r["value"] for r in by_key.get("bindetect_pvalue_column", [])), "")

    def badge(title, verdict, color, detail):
        return (f'<div class="badge" style="border-left:5px solid {color}">'
                f'{title}<b style="color:{color}">{verdict}</b>'
                f'<span style="color:#666;font-size:12px">{detail}</span></div>')

    badges = []
    badges.append(badge("① 数据可用性", "PASS" if data_ok else "未通过",
                        "#00A087" if data_ok else "#E64B35",
                        f"{len(samples)} 个样本，" + " / ".join(n for _, n in DATA_KEYS)
                        + " 均齐全且达标"
                        if data_ok else "；".join(data_why[:3]) or "见下表 WARN 行"))
    if n_da is None:
        da_verdict, da_color = "未统计", "#999"
        da_detail = "metrics 里没有 n_up / n_down 记录（diff_peaks 未跑或路径不符）"
    else:
        da_verdict, da_color = f"{n_da} 个显著区间", "#3C5488"
        # frip_ok 为 False 有两种原因：缺样本、或两种 FRiP 算法确实不一致。
        # 一律写"差 >0.02"会把"少了一个样本"误报成"文件对齐有问题"。
        da_detail = ("FRiP 双算法一致" if frip_ok
                     else "FRiP 口径未通过：" + "；".join(frip_why[:2]))
        if n_total is not None and n_untest is not None:
            da_detail += f"；{n_total} 个区间中 {n_untest} 个不可检验"
        if contrast_mismatch:
            da_detail += f"；注意：记录来自 {diff_contrast}，与当前对比 {args.contrast} 不一致"
    badges.append(badge("② 差异分析", da_verdict, da_color, da_detail))

    if tfs_val is not None:
        badges.append(badge("③ Footprint", f"{tfs_val} 个 TF 有变化", "#4DBBD5",
                            f"BINDetect 已完成（p 值列：{fp_col or '?'}）"))
    else:
        # 三种情况要分开说，不能让读者猜
        if fp_note == "not_run":
            why = "TOBIAS 未运行（tobias.enabled=false 或尚未跑到）"
        elif str(fp_col).startswith("NOT_FOUND"):
            why = f"BINDetect 有输出但认不出 p 值列（{fp_col}）"
        else:
            why = "BINDetect 结果不可用"
        badges.append(badge("③ Footprint", "无可用结果", "#999", why))

    # ------------------------------ QC 表（指标 × 样本）
    qc_keys = ["reads_raw", "reads_filt", "proper_pair_rate", "pair_complete_rate",
               "dup_rate", "chrM_rate",
               "FRiP", "FRiP_delta", "peak_count", "tss_enrichment",
               "nf_fraction", "nfr_fraction", "mono_fraction", "poly_fraction"]
    qc_rows = []
    for k in qc_keys:
        rs = {r["sample"]: r for r in by_key.get(k, [])}
        if not rs:
            continue
        cells = []
        bench = ""
        for s in samples:
            r = rs.get(s)
            if not r:
                cells.append('<td class="na">-</td>')
                continue
            bench = r["benchmark"] or bench
            cells.append(f'<td>{r["value"]}</td>')
        qc_rows.append(f"<tr><td>{k}</td>{''.join(cells)}<td>{bench}</td></tr>")

    qc_table = ('<table><tr><th>指标</th>' + "".join(f"<th>{s}</th>" for s in samples)
                + "<th>阈值</th></tr>" + "".join(qc_rows) + "</table>")

    # ------------------------------ 状态汇总
    warn_rows = [r for r in rows if r["status"] == "WARN"]
    if warn_rows:
        warn_html = "<table><tr><th>step</th><th>样品</th><th>指标</th><th>值</th><th>阈值</th></tr>"
        for r in warn_rows:
            warn_html += (f'<tr><td>{r["step"]}</td><td>{r["sample"]}</td><td>{r["key"]}</td>'
                          f'<td class="warn">{r["value"]}</td><td>{r["benchmark"]}</td></tr>')
        warn_html += "</table>"
    else:
        warn_html = '<p class="note">没有 WARN 项。</p>'

    # ------------------------------ 其它表
    def kv_table(keys, title):
        body = ""
        for k in keys:
            for r in by_key.get(k, []):
                body += (f'<tr><td>{r["key"]}</td><td>{r["value"]}</td>'
                         f'<td>{r["unit"]}</td></tr>')
        if not body:
            return ""
        return (f'<h2>{title}</h2><table><tr><th>项目</th><th>值</th><th>单位</th></tr>'
                f'{body}</table>')

    cons_table = kv_table([r["key"] for r in rows if r["step"] == "06_consensus"], "Consensus peak")
    diff_table = kv_table([r["key"] for r in rows if r["step"] == "07_diffbind"], "差异可及性")

    # =-= 归一化方案必须写进报告 =-=
    # diffbind.R 有一条四级降级链（默认 → 全库大小 → 全库大小+RLE → edgeR）。
    # 实际用的是哪一级，决定这份差异结果能不能和别人的结果直接比。
    # 报告里不写，读者只能默认"就是 DESeq2 默认"，而那恰恰可能是没跑通的那一级。
    method_txt = ""
    mpath = os.path.join(base, "diffbind", "diffbind_method.txt")
    if os.path.exists(mpath):
        with open(mpath) as fh:
            method_txt = fh.read().strip()
    method_html = (f'<div class="note">DiffBind 归一化方案：<code>{method_txt}</code></div>'
                   if method_txt else
                   '<div class="note">未找到 <code>diffbind_method.txt</code>，'
                   '无法确认实际使用的归一化方案。</div>')


    # ------------------------------ 图
    fig = lambda name: os.path.join(base, name)
    figures = [
        ("片段长度分布", fig("qc/fragment_size.png")),
        ("TSS 富集曲线", fig("qc/tss_profile.png")),
        ("Fingerprint", fig("qc/fingerprint.png")),
        ("样本 PCA（5 kb bins）", fig("qc/pca.png")),
        ("样本相关性（Spearman）", fig("qc/correlation.png")),
        ("差异火山图", fig(f"diffbind/{args.contrast}.volcano.png")),
    ]
    fig_html = ""
    for title, path in figures:
        tag = img_tag(path)
        if tag:
            fig_html += f"<h2>{title}</h2>{tag}"

    # ------------------------------ 下一步
    todo = []
    if not data_ok:
        # =-= 这里给的是"待排查项"，不是因果结论 =-=
        # 低 FRiP 的常见原因有好几种（chrM 残留、重复率过高、peak caller 参数、
        # 文库复杂度不足），哪一个才是本批数据的原因需要看对应指标才能定。
        # 把"低 FRiP 多数是 chrM 未去干净"写成结论，会让人跳过排查直接改参数。
        todo.append("先解决上表 WARN 项再谈差异。低 FRiP 的常见方向（需逐个看指标确认，"
                    "不能预设是哪一种）：chrM 残留 → 看 chrM_rate；重复率过高 → 看 dup_rate；"
                    "peak 数异常 → 看 peak_count；文库复杂度不足 → 看去重后有效片段数。")
    if n_da is None:
        todo.append("差异统计缺失：metrics 里没有 n_up / n_down，"
                    "确认 diff_peaks 是否跑到、以及 contrast 名字与 "
                    f"<code>{args.contrast}.stats.tsv</code> 是否一致。")
    elif n_da == 0:
        todo.append("没有显著差异区间：n=2 vs 2 的检验功效本来就低。"
                    "先看 PCA/相关性确认组内是否真的相似，再考虑放宽 FDR 或用 explore 口径表述。")
    if tfs_val is None:
        todo.append("footprint 结果不可用（未运行 / 无输出 / 认不出 p 值列）："
                    "确认 <code>tobias.enabled: true</code> 且 08_footprint 跑到了 bindetect。")
    if n_da is not None and n_da > 0:
        # "GC 偏倚"是一个需要排除的替代解释，不是已经证实的成因。
        todo.append("差异区间数已足够做 motif：UP/DOWN 两侧分别看 motif 富集。"
                    "若两侧同时富集同一批 GC-box motif，则 GC 含量差异是一个必须先排除的"
                    "替代解释（做法：按 GC 分层或换匹配背景后重跑），在排除之前不能把"
                    "富集直接读成 TF 活性差异。")
    todo_html = "".join(f"<li>{t}</li>" for t in todo) or "<li>无。</li>"

    when = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    html = f"""<!DOCTYPE html><html lang="zh"><head><meta charset="utf-8">
<title>{args.project} ATAC-seq 报告</title><style>{CSS}</style></head><body>
<h1>{args.project} · ATAC-seq 分析报告</h1>
<div class="sub">基因组 {args.genome} · 样本 {len(samples)} 个 · 对比 {args.contrast} · 生成于 {when}</div>
{''.join(badges)}
<h2>需要关注的项目</h2>{warn_html}
<h2>单样本 QC</h2>{qc_table}
{cons_table}
{diff_table}
{method_html}
{fig_html}
<h2>下一步</h2><ul>{todo_html}</ul>
<div class="sub" style="margin-top:28px">指标来源：<code>{os.path.relpath(args.metrics, base)}</code>；
所有阈值见 config/config.yaml 的 report 段。报告不重新计算指标，只呈现表里的数字。</div>
</body></html>"""

    os.makedirs(os.path.dirname(args.out) or ".", exist_ok=True)
    with open(args.out, "w") as fh:
        fh.write(html)
    print(f"[report] {args.out}")


if __name__ == "__main__":
    main()
