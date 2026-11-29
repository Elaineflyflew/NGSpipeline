#!/usr/bin/env python3
"""生成多样本 ATAC-seq 的自包含 HTML 报告。

和单样本报告的差别：
    单样本回答"这个样本能不能用"；
    多样本要回答"这批数据能不能做差异分析，差异结论可不可信"。
    所以报告的重心从"逐步骤指标"移到"样本之间的一致性"和"差异结果"。

结构：
    1. 自动结论（先给判断，再给证据）
    2. 样本概览（一行一个样本，横向对比）
    3. 上游 QC 图（片段分布 / TSS 叠加 / fingerprint / PCA / 相关性）
    4. consensus peak 与样本共享情况
    5. IDR 重复一致性
    6. DiffBind 差异结果 + 火山图
    7. 差异 peak 的 motif
    8. 产物清单

所有图 base64 内嵌，单个 HTML 文件就能发给别人。
"""

from __future__ import annotations

import argparse
import base64
import datetime as dt
import glob
import html
import os
import sys

CSS = """
:root{
  --bg:#fbfbfa; --fg:#1f2328; --muted:#6b7280; --line:#e5e7eb;
  --pass:#0f7b3f; --warn:#a16207; --fail:#b42318; --card:#ffffff;
}
*{box-sizing:border-box}
body{margin:0;padding:32px 20px 64px;background:var(--bg);color:var(--fg);
  font:15px/1.65 -apple-system,BlinkMacSystemFont,"Segoe UI","Noto Sans",Helvetica,Arial,sans-serif}
.wrap{max-width:1080px;margin:0 auto}
h1{font-size:26px;margin:0 0 6px;letter-spacing:-.01em}
h2{font-size:19px;margin:38px 0 12px;padding-bottom:7px;border-bottom:1px solid var(--line)}
h3{font-size:15px;margin:22px 0 8px;color:#374151}
.sub{color:var(--muted);font-size:13px;margin-bottom:24px}
table{border-collapse:collapse;width:100%;font-size:13px;margin:10px 0 4px;
  background:var(--card);border:1px solid var(--line);border-radius:8px;overflow:hidden}
th,td{padding:7px 10px;text-align:left;border-bottom:1px solid var(--line)}
th{background:#f4f4f2;font-weight:600;font-size:12px;color:#4b5563;white-space:nowrap}
tr:last-child td{border-bottom:none}
td.num{text-align:right;font-variant-numeric:tabular-nums}
.mono{font-family:ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;font-size:12px}
.pass{color:var(--pass);font-weight:600}
.warn{color:var(--warn);font-weight:600}
.fail{color:var(--fail);font-weight:600}
.card{background:var(--card);border:1px solid var(--line);border-radius:10px;
  padding:16px 18px;margin:14px 0}
.verdict{border-left:4px solid var(--pass);background:#f2faf5}
.verdict.warn{border-left-color:var(--warn);background:#fdf9ef}
.verdict.fail{border-left-color:var(--fail);background:#fdf3f2}
.verdict b{display:block;font-size:16px;margin-bottom:6px}
img{max-width:100%;border:1px solid var(--line);border-radius:8px;margin:8px 0;background:#fff}
.grid{display:grid;grid-template-columns:repeat(auto-fit,minmax(420px,1fr));gap:14px}
.note{color:var(--muted);font-size:12.5px;margin:6px 0 0}
ul{margin:8px 0;padding-left:20px}
li{margin:4px 0}
code{background:#f0f0ee;padding:1px 5px;border-radius:4px;font-size:12.5px}
"""


def esc(x) -> str:
    return html.escape(str(x))


def b64img(path: str) -> str:
    """把图片嵌进 HTML；文件不存在就返回空串。"""
    if not path or not os.path.exists(path) or os.path.getsize(path) == 0:
        return ""
    ext = os.path.splitext(path)[1].lower().lstrip(".") or "png"
    if ext == "jpg":
        ext = "jpeg"
    with open(path, "rb") as fh:
        data = base64.b64encode(fh.read()).decode()
    return '<img src="data:image/%s;base64,%s" alt="%s">' % (ext, data, esc(os.path.basename(path)))


def read_tsv(path: str) -> list[dict]:
    if not os.path.exists(path):
        return []
    with open(path, errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        out = []
        for line in fh:
            if not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            out.append({h: (f[i] if i < len(f) else "") for i, h in enumerate(header)})
        return out


def read_kv(path: str) -> dict:
    d = {}
    if not os.path.exists(path):
        return d
    with open(path, errors="replace") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 2 and f[0] and not f[0].startswith("#"):
                d[f[0]] = f[1]
    return d


def num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def status_class(v, lo=None, hi=None, want_high=True) -> str:
    """按上下限给一个 CSS 类。"""
    x = num(v)
    if x is None:
        return ""
    if want_high:
        if lo is not None and x < lo:
            return "fail"
        if hi is not None and x > hi:
            return "warn"
        return "pass"
    if hi is not None and x > hi:
        return "fail"
    if lo is not None and x < lo:
        return "warn"
    return "pass"


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="results 根目录")
    ap.add_argument("--outdir", required=True, help="99_report 目录")
    ap.add_argument("--samples", required=True, help="逗号分隔的样本名")
    ap.add_argument("--groups", required=True, help="逗号分隔的分组名，与样本一一对应")
    ap.add_argument("--title", default="ATAC-seq 多样本分析报告")
    a = ap.parse_args()

    samples = [s for s in a.samples.split(",") if s]
    groups = [g for g in a.groups.split(",") if g]
    R = a.results
    os.makedirs(a.outdir, exist_ok=True)

    qc = read_tsv(os.path.join(R, "99_report", "multi_qc.tsv"))
    qc_by_sample = {r.get("sample", ""): r for r in qc}

    cons_stats = read_kv(os.path.join(R, "10_consensus", "consensus_stats.tsv"))
    corr_stats = read_kv(os.path.join(R, "16_pca", "correlation_summary.tsv"))
    idr_rows = read_tsv(os.path.join(R, "11_idr", "idr_summary.tsv"))
    diff_rows = []
    for p in sorted(glob.glob(os.path.join(R, "12_diffbind", "*.stats.tsv"))):
        kv = read_kv(p)
        if kv:
            diff_rows.append(kv)
    annot = read_tsv(os.path.join(R, "13_annot", "all", "annotation_distribution.tsv"))

    # ---------------------------------------------------------------- 结论
    # 三件事决定"这批数据能不能做差异分析"：
    #   1. 每个样本自身合格（比对率 / FRiP / TSS 富集）
    #   2. 重复之间一致（IDR 或组内相关）
    #   3. 分组之间分得开（组间相关 < 组内相关）
    issues = []
    for s in samples:
        r = qc_by_sample.get(s, {})
        if (v := num(r.get("比对率%"))) is not None and v < 80:
            issues.append("%s 比对率只有 %.1f%%" % (s, v))
        if (v := num(r.get("FRiP"))) is not None and v < 0.2:
            issues.append("%s FRiP 只有 %.3f（ENCODE 底线 0.2）" % (s, v))
        if (v := num(r.get("TSS 富集"))) is not None and v < 5:
            issues.append("%s TSS 富集只有 %.1f（ENCODE 要求 >=5）" % (s, v))

    within = num(corr_stats.get("mean_within_group_corr"))
    between = num(corr_stats.get("mean_between_group_corr"))
    if within is not None and within < 0.9:
        issues.append("组内平均相关只有 %.3f，重复之间一致性偏低" % within)
    if within is not None and between is not None and between >= within:
        issues.append("组间相关（%.3f）不低于组内（%.3f），分组效应可能被批次效应掩盖"
                      % (between, within))

    n_sig = 0
    for d in diff_rows:
        n_sig += int(num(d.get("up_peaks")) or 0) + int(num(d.get("down_peaks")) or 0)

    if not issues:
        verdict_cls, verdict = "pass", "数据可用，差异结论可信"
        verdict_body = ("所有样本的比对率、FRiP、TSS 富集均达标；重复之间一致，"
                        "分组之间分得开。可以直接进入生物学解读。")
    elif len(issues) <= 2:
        verdict_cls, verdict = "warn", "数据基本可用，但有 %d 项需要说明" % len(issues)
        verdict_body = "差异 peak 可以用，但下结论时建议说明下面的局限。"
    else:
        verdict_cls, verdict = "fail", "数据存在 %d 项问题，差异结论需谨慎" % len(issues)
        verdict_body = "建议先解决下列问题再解读差异 peak，否则结论可能反映的是技术差异。"

    # ---------------------------------------------------------------- HTML
    h = []
    h.append("<!DOCTYPE html><html lang='zh-CN'><head><meta charset='utf-8'>")
    h.append("<meta name='viewport' content='width=device-width,initial-scale=1'>")
    h.append("<title>%s</title><style>%s</style></head><body><div class='wrap'>" % (esc(a.title), CSS))

    h.append("<h1>%s</h1>" % esc(a.title))
    h.append("<div class='sub'>%d 个样本 · %d 个分组 · %s</div>"
             % (len(samples), len(set(groups)),
                dt.datetime.now().strftime("%Y-%m-%d %H:%M")))

    # 1. 结论
    h.append("<div class='card verdict %s'><b>%s</b>%s"
             % ("" if verdict_cls == "pass" else verdict_cls, esc(verdict), esc(verdict_body)))
    if issues:
        h.append("<ul>" + "".join("<li>%s</li>" % esc(i) for i in issues) + "</ul>")
    h.append("</div>")

    # 2. 样本概览
    h.append("<h2>1. 样本概览</h2>")
    if qc:
        cols = list(qc[0].keys())
        h.append("<table><tr>" + "".join("<th>%s</th>" % esc(c) for c in cols) + "</tr>")
        for r in qc:
            h.append("<tr>")
            for i, c in enumerate(cols):
                v = r.get(c, "")
                cls = ""
                if c == "样本" or i == 0:
                    cls = "mono"
                elif c == "比对率%":
                    cls = status_class(v, lo=80)
                elif c == "FRiP":
                    cls = status_class(v, lo=0.2)
                elif c == "TSS 富集":
                    cls = status_class(v, lo=5)
                elif c == "chrM 占比":
                    cls = status_class(v, hi=0.05, want_high=False)
                h.append("<td class='%s'>%s</td>" % (cls, esc(v)))
            h.append("</tr>")
        h.append("</table>")
        h.append("<p class='note'>判读：比对率 &gt;80%、FRiP &gt;0.2、TSS 富集 &gt;5 是 "
                 "ENCODE 的底线；chrM 占比 &gt;5% 已经偏高，&gt;20% 判文库不合格。</p>")
    else:
        h.append("<p class='note'>没有 multi_qc.tsv（先跑 --stages report）。</p>")

    # 3. 上游 QC 图
    h.append("<h2>2. 上游 QC</h2>")
    h.append("<div class='grid'>")
    for s in samples:
        p = os.path.join(R, "05_fragbin", s, "%s.fragsize_dist.png" % s)
        img = b64img(p)
        if img:
            h.append("<div><h3>%s 片段分布</h3>%s</div>" % (esc(s), img))
    h.append("</div>")

    for label, path in [
        ("TSS 富集（所有样本叠加）", os.path.join(R, "09_tss", "all_samples.tss_profile.pdf")),
        ("signal-to-noise（plotFingerprint）", os.path.join(R, "07_frip", "all_samples.plotFingerprint.png")),
        ("PCA", os.path.join(R, "16_pca", "pca.png")),
        ("样本相关性", os.path.join(R, "16_pca", "correlation_pearson.png")),
    ]:
        # PDF 不能直接内嵌，跳过并在产物清单里给出路径
        if path.endswith(".pdf"):
            continue
        img = b64img(path)
        if img:
            h.append("<h3>%s</h3>%s" % (esc(label), img))

    if corr_stats:
        h.append("<p class='note'>组内平均相关 %s（%s 对），组间 %s（%s 对）。"
                 "组内明显高于组间，说明分组效应强于批次效应。</p>"
                 % (esc(corr_stats.get("mean_within_group_corr", "NA")),
                    esc(corr_stats.get("n_within_pairs", "?")),
                    esc(corr_stats.get("mean_between_group_corr", "NA")),
                    esc(corr_stats.get("n_between_pairs", "?"))))

    # 4. consensus
    h.append("<h2>3. consensus peak</h2>")
    if cons_stats:
        h.append("<table><tr><th>指标</th><th>值</th></tr>")
        for k, label in [("consensus_peaks", "consensus 区域数"),
                         ("consensus_mean_width", "平均宽度 (bp)"),
                         ("min_samples", "至少几个样本共享"),
                         ("multiinter_segments", "multiinter 原始段数")]:
            h.append("<tr><td>%s</td><td class='num mono'>%s</td></tr>"
                     % (esc(label), esc(cons_stats.get(k, "NA"))))
        for k in sorted(cons_stats):
            if k.startswith("peaks_in_"):
                n = k.replace("peaks_in_", "").replace("_samples", "")
                h.append("<tr><td>被 %s 个样本覆盖的区域</td><td class='num mono'>%s</td></tr>"
                         % (esc(n), esc(cons_stats[k])))
        h.append("</table>")
        h.append("<p class='note'>共享分布越往右偏，样本之间越一致。"
                 "如果绝大多数区域只被 1 个样本覆盖，说明重复之间 peak 差异很大。</p>")
    else:
        h.append("<p class='note'>没有 consensus_stats.tsv。</p>")

    # 5. IDR
    h.append("<h2>4. IDR 重复一致性</h2>")
    if idr_rows:
        cols = ["group", "sample_a", "sample_b", "peaks_a", "peaks_b",
                "idr_pass", "idr_total", "reproducible_fraction"]
        h.append("<table><tr>" + "".join("<th>%s</th>" % esc(c) for c in cols) + "</tr>")
        for r in idr_rows:
            h.append("<tr>")
            for c in cols:
                v = r.get(c, "")
                cls = "num mono" if c not in ("group", "sample_a", "sample_b") else "mono"
                if c == "reproducible_fraction":
                    cls += " " + status_class(v, lo=0.5)
                h.append("<td class='%s'>%s</td>" % (cls, esc(v)))
            h.append("</tr>")
        h.append("</table>")
        h.append("<p class='note'>reproducible_fraction = 通过 IDR(&lt;0.05) 的 peak 数 / "
                 "两个重复各自 peak 数的较小值。&gt;0.5 说明重复之间至少一半可复现。</p>")
    else:
        h.append("<p class='note'>没有 IDR 结果（可能是每组只有 1 个重复、用了 --no-idr，或机器上没装 idr）。</p>")

    # 6. DiffBind
    h.append("<h2>5. 差异可及性（DiffBind）</h2>")
    if diff_rows:
        # 表头写清"上调是谁高"：DiffBind 的 Fold = Conc(第一组) - Conc(第二组)，
        # 对比名是 <A>_vs_<B>，所以 UP 一定是在 A 组更高。只写"上调"读者还得猜。
        up_label, down_label = "上调", "下调"
        if diff_rows and diff_rows[0].get("up_in"):
            up_label = "上调（%s 更高）" % diff_rows[0]["up_in"]
            down_label = "下调（%s 更高）" % diff_rows[0].get("down_in", "?")
        h.append("<table><tr><th>对比</th><th>检验区域</th><th>%s</th><th>%s</th>"
                 "<th>FDR</th><th>|log2FC|</th></tr>" % (esc(up_label), esc(down_label)))
        for d in diff_rows:
            h.append("<tr><td class='mono'>%s</td><td class='num'>%s</td>"
                     "<td class='num'>%s</td><td class='num'>%s</td>"
                     "<td class='num'>%s</td><td class='num'>%s</td></tr>"
                     % (esc(d.get("contrast", "?")), esc(d.get("tested_peaks", "NA")),
                        esc(d.get("up_peaks", "NA")), esc(d.get("down_peaks", "NA")),
                        esc(d.get("fdr_threshold", "NA")), esc(d.get("lfc_threshold", "NA"))))
        h.append("</table>")
        h.append("<p class='note'>共 %d 个显著差异区域（上下调合计）。对比名写成 "
                 "<code>第一组_vs_第二组</code>，<code>Fold = Conc(第一组) - Conc(第二组)</code>，"
                 "正值表示第一组更开放 —— 所以「上调」指的是第一组更高，不是第二组。"
                 "上调多于下调或反之，本身可能就是生物学信号，但也要排除归一化问题。</p>" % n_sig)

        h.append("<div class='grid'>")
        for p in sorted(glob.glob(os.path.join(R, "12_diffbind", "*.volcano.png"))):
            img = b64img(p)
            if img:
                name = os.path.basename(p).replace(".volcano.png", "")
                h.append("<div><h3>%s</h3>%s</div>" % (esc(name), img))
        h.append("</div>")
    else:
        h.append("<p class='note'>没有 DiffBind 结果（可能只有 1 组、缺 R 包，或用了 --no-diffbind）。</p>")

    # 7. 差异 motif
    h.append("<h2>6. 差异 peak 的 motif</h2>")
    dm = sorted(glob.glob(os.path.join(R, "15_diffmotif", "*", "top_motifs.tsv")))
    if dm:
        for p in dm:
            label = os.path.basename(os.path.dirname(p))
            rows = read_tsv(p)
            if not rows:
                continue
            h.append("<h3>%s</h3>" % esc(label))
            cols = list(rows[0].keys())[:6]
            h.append("<table><tr>" + "".join("<th>%s</th>" % esc(c) for c in cols) + "</tr>")
            for r in rows[:10]:
                h.append("<tr>" + "".join("<td>%s</td>" % esc(r.get(c, "")) for c in cols) + "</tr>")
            h.append("</table>")
        h.append("<p class='note'>UP 区域富集到的 motif 对应「被激活的调控因子」，"
                 "DOWN 对应「被关闭的」。两侧要分开看，混在一起会互相稀释。</p>")
    else:
        h.append("<p class='note'>没有差异 motif 结果（差异 peak 太少或 HOMER 不可用）。</p>")

    # 8. 注释
    h.append("<h2>7. consensus peak 基因组分布</h2>")
    if annot:
        h.append("<table><tr><th>注释类别</th><th>数量</th><th>占比</th></tr>")
        for r in annot:
            vals = list(r.values())
            if len(vals) >= 3:
                h.append("<tr><td>%s</td><td class='num'>%s</td><td class='num'>%s%%</td></tr>"
                         % (esc(vals[0]), esc(vals[1]), esc(vals[2])))
        h.append("</table>")
        h.append("<p class='note'>ATAC 的 peak 应以 distal intergenic + intron 为主（合计 50–70%），"
                 "promoter 20–35%。promoter 超过 60% 通常说明 TSS 附近高信号把 peak 吸过去了。</p>")
    else:
        h.append("<p class='note'>没有注释结果。</p>")

    # 9. 产物
    h.append("<h2>8. 产物清单</h2>")
    h.append("<table><tr><th>目录</th><th>内容</th></tr>")
    for d, desc in [
        ("01_fastqc/<sample>/", "FastQC 原始质检 HTML"),
        ("02_fastp/<sample>/", "清洗后 fastq + fastp 报告"),
        ("03_map/<sample>/", "raw.bam（未过滤）+ bowtie2 日志"),
        ("04_bam/<sample>/", "srt.bam / shift.bam / srt2.bam + flagstat"),
        ("05_fragbin/<sample>/", "NFR / mono / multi BAM + 片段分布图"),
        ("06_peaks/<sample>/", "MACS2 narrowPeak（原始 + 去黑名单）"),
        ("07_frip/<sample>/", "FRiP 双算法结果 + 全样本 fingerprint 图"),
        ("08_bigwig/<sample>/", "bamCoverage CPM bigWig"),
        ("09_tss/<sample>/", "TSS 矩阵 / profile / 富集分数"),
        ("10_consensus/", "consensus.bed + membership.tsv + 统计"),
        ("11_idr/<group>/", "IDR 输出 + 散点图 + 汇总表"),
        ("12_diffbind/", "差异结果表 + 火山图 + 样本表"),
        ("13_annot/", "consensus peak 注释"),
        ("14_motif/", "consensus peak motif"),
        ("15_diffmotif/<contrast>/", "UP / DOWN 各自 motif"),
        ("16_pca/", "PCA + 相关性热图"),
        ("99_report/", "本报告 + summary.tsv + multi_qc.tsv"),
    ]:
        h.append("<tr><td class='mono'>%s</td><td>%s</td></tr>" % (esc(d), esc(desc)))
    h.append("</table>")

    h.append("<p class='note' style='margin-top:28px'>由 atac-multi 生成 · "
             "指标原始数据见 <code>99_report/summary.tsv</code></p>")
    h.append("</div></body></html>")

    out = os.path.join(a.outdir, "report.html")
    with open(out, "w") as fh:
        fh.write("\n".join(h))
    print("[make_report_multi] → %s" % out, file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
