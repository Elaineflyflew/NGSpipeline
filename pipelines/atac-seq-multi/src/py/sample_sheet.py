#!/usr/bin/env python3
"""解析并校验多样本 sample sheet。

为什么单独一个脚本：
    bash 3.2（macOS 自带）没有关联数组，直接在 shell 里按样本名查 group /
    replicate 会写成一大堆 grep。这里一次性把 TSV 解析成规范化的五列，
    并额外提供 --emit bash，输出可直接 eval 的并行数组赋值语句。

    并行数组而不是关联数组，是为了兼容 bash 3.2：
        SAMPLES=(HCV_rep1 HCV_rep2 Mock_rep1 Mock_rep2)
        S_GROUP=(HCV HCV Mock Mock)
        S_REP=(1 2 1 2)

输入格式（制表符或逗号分隔，必须有表头）：
    sample  r1  r2  group  replicate  [control]

    必填列：sample / r1 / r2 / group / replicate
    可选列：control —— MACS2 的 -c 对照 BAM（一般 ATAC 不用，留空即可）

校验项：
    · sample 名唯一、不含空白和斜杠（会进所有文件名）
    · group 非空（DiffBind 的 Condition）
    · replicate 是正整数
    · r1/r2 存在且非空（--no-file-check 可跳过，供 --dry-run 用）
    · 每个 group 的样本数、有无重复（没有重复就没法做 IDR，只警告不报错）

退出码：
    0  通过
    1  有硬错误（缺列 / 重名 / 文件不存在）
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shlex
import sys
from collections import OrderedDict

REQUIRED = ["sample", "r1", "r2", "group", "replicate"]
OPTIONAL = ["control"]

# 样本名会拼进文件路径，限制在保守字符集内。
# 允许点号（sub20M.SRR13849313 这种 SRA 名很常见），不允许斜杠和空白。
SAFE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._+-]*$")


def sniff_delim(path: str) -> str:
    """按第一行猜分隔符：有制表符就是 TSV，否则按逗号。"""
    with open(path, errors="replace") as fh:
        first = fh.readline()
    return "\t" if "\t" in first else ","


def load(path: str) -> tuple[list[dict], list[str]]:
    """读成 list[dict]，同时返回列名顺序。"""
    delim = sniff_delim(path)
    with open(path, errors="replace", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter=delim))
        # csv.DictReader 的 fieldnames 在读完第一行后才有
        cols = list(rows[0].keys()) if rows else []
    # 去掉表头里的空格（手工编辑的表很容易多出空格）
    clean = []
    for r in rows:
        clean.append({(k or "").strip().lower(): (v or "").strip() for k, v in r.items()})
    return clean, [c.strip().lower() for c in cols]


def validate(rows: list[dict], cols: list[str], check_files: bool) -> tuple[list[str], list[str]]:
    """返回 (errors, warnings)。errors 非空即视为不可继续。"""
    errors: list[str] = []
    warnings: list[str] = []

    missing = [c for c in REQUIRED if c not in cols]
    if missing:
        errors.append("缺少必需列: %s（实际列: %s）" % (", ".join(missing), ", ".join(cols)))
        return errors, warnings

    if not rows:
        errors.append("sample sheet 里没有任何数据行")
        return errors, warnings

    seen: dict[str, int] = {}
    for i, r in enumerate(rows, start=2):  # 第 1 行是表头
        name = r.get("sample", "")
        if not name:
            errors.append("第 %d 行: sample 为空" % i)
            continue
        if not SAFE_NAME.match(name):
            errors.append("第 %d 行: sample 名 %r 含非法字符（只允许字母数字和 . _ + -）" % (i, name))
        if name in seen:
            errors.append("第 %d 行: sample %r 与第 %d 行重名" % (i, name, seen[name]))
        else:
            seen[name] = i

        for col in ("r1", "r2"):
            v = r.get(col, "")
            if not v:
                errors.append("第 %d 行 (%s): %s 为空" % (i, name, col))
                continue
            if check_files:
                if not os.path.exists(v):
                    errors.append("第 %d 行 (%s): %s 不存在: %s" % (i, name, col, v))
                elif os.path.getsize(v) == 0:
                    errors.append("第 %d 行 (%s): %s 是空文件: %s" % (i, name, col, v))

        if not r.get("group", ""):
            errors.append("第 %d 行 (%s): group 为空" % (i, name))

        rep = r.get("replicate", "")
        if not rep.isdigit() or int(rep) < 1:
            errors.append("第 %d 行 (%s): replicate 必须是正整数，实际 %r" % (i, name, rep))

        ctl = r.get("control", "")
        if ctl and check_files and not os.path.exists(ctl):
            warnings.append("第 %d 行 (%s): control 不存在: %s" % (i, name, ctl))

    # 分组统计：没有重复做不了 IDR，只有一组做不了 DiffBind —— 都是警告，
    # 因为用户可以只跑上游（qc..peaks）而不做差异分析。
    groups: dict[str, list[str]] = OrderedDict()
    for r in rows:
        if r.get("group"):
            groups.setdefault(r["group"], []).append(r.get("sample", "?"))

    if len(groups) < 2:
        warnings.append("只有 %d 个分组，DiffBind 差异分析会被跳过（至少需要 2 组）" % len(groups))
    for g, members in groups.items():
        if len(members) < 2:
            warnings.append("分组 %s 只有 1 个样本，该组不参与 IDR" % g)
        # 同一组里 replicate 重复也要提醒：IDR 配对会重复
        reps = [r["replicate"] for r in rows if r.get("group") == g and r.get("replicate")]
        if len(reps) != len(set(reps)):
            warnings.append("分组 %s 的 replicate 编号有重复: %s" % (g, ",".join(reps)))

    return errors, warnings


def emit_bash(rows: list[dict]) -> str:
    """输出可直接 eval 的并行数组（bash 3.2 没有关联数组）。"""
    out = []
    out.append("SAMPLES=(%s)" % " ".join(shlex.quote(r["sample"]) for r in rows))
    for var, col in (("S_R1", "r1"), ("S_R2", "r2"),
                     ("S_GROUP", "group"), ("S_REP", "replicate"),
                     ("S_CTRL", "control")):
        vals = [r.get(col, "") or "" for r in rows]
        out.append("%s=(%s)" % (var, " ".join(shlex.quote(v) for v in vals)))
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("sheet", help="sample sheet（TSV 或 CSV，带表头）")
    ap.add_argument("--out", help="把规范化后的表写到这里（默认不写）")
    ap.add_argument("--emit", choices=["tsv", "bash"], default="tsv",
                    help="tsv=规范化表格；bash=可直接 eval 的数组赋值")
    ap.add_argument("--no-file-check", action="store_true",
                    help="不检查 r1/r2 是否存在（--dry-run 用）")
    ap.add_argument("--quiet", action="store_true", help="不打印摘要")
    a = ap.parse_args()

    if not os.path.exists(a.sheet):
        print("[sample_sheet] 文件不存在: %s" % a.sheet, file=sys.stderr)
        return 1

    rows, cols = load(a.sheet)
    errors, warnings = validate(rows, cols, check_files=not a.no_file_check)

    for w in warnings:
        print("[sample_sheet] WARN  %s" % w, file=sys.stderr)
    if errors:
        for e in errors:
            print("[sample_sheet] ERROR %s" % e, file=sys.stderr)
        return 1

    if not a.quiet:
        groups: dict[str, int] = OrderedDict()
        for r in rows:
            groups[r["group"]] = groups.get(r["group"], 0) + 1
        desc = "  ".join("%s=%d" % (g, n) for g, n in groups.items())
        print("[sample_sheet] %d 个样本，%d 个分组（%s）"
              % (len(rows), len(groups), desc), file=sys.stderr)

    text = emit_bash(rows) if a.emit == "bash" else ""
    if a.emit == "tsv":
        text = "sample\tr1\tr2\tgroup\treplicate\tcontrol\n"
        for r in rows:
            text += "\t".join([r["sample"], r["r1"], r["r2"], r["group"],
                               r["replicate"], r.get("control", "")]) + "\n"

    if a.out:
        with open(a.out, "w") as fh:
            fh.write(text if text.endswith("\n") else text + "\n")
        if not a.quiet:
            print("[sample_sheet] → %s" % a.out, file=sys.stderr)
    else:
        sys.stdout.write(text if text.endswith("\n") else text + "\n")

    return 0


if __name__ == "__main__":
    sys.exit(main())
