#!/usr/bin/env bash
# Aggregate footprint plot for one TF from a BINDetect run.
#
# 这个脚本以前会"成功但产出空图"：找不到 TFBS 文件时 touch 一个 0 字节 PDF
# 然后 exit 0，Snakemake 认为规则成功，报告里就出现一张打不开的图，而日志里
# 只有一行没人看的提示。现在改成硬失败 —— 宁可让流程停下，也不要一张假图。
set -euo pipefail
TF=$1
BINDETECT_DIR=$2
OUT_PDF=$3
shift 3
SIGNALS=("$@")

# =-= 文件名匹配必须容忍 motif ID 后缀 =-=
# TOBIAS BINDetect 输出的 bed 名是 {TF}_{motif_id}_all.bed
# （例如 Nrf1_MA0506.2_all.bed），不是简单的 {TF}_all.bed。
# 只匹配 Nrf1_all.bed 会一个都找不到 —— 这正是当初"空 PDF"的根因。
# 另外 JASPAR 的 TF 名大小写不统一（NRF1 在 JASPAR2022 里写作 "Nrf1"），
# 所以用 -iname 做大小写不敏感匹配。
TFBS=$(find "$BINDETECT_DIR" -maxdepth 3 -type f \
        \( -iname "${TF}_all.bed" -o -iname "${TF}_*_all.bed" \) \
       | LC_ALL=C sort | head -n 1 || true)

if [ -z "${TFBS}" ]; then
  {
    echo "[plot_aggregate] 在 ${BINDETECT_DIR} 下找不到 ${TF} 的 *_all.bed"
    echo ""
    echo "可能原因："
    echo "  1) tf_of_interest 里的名字不是 JASPAR 的写法。NRF1 在 JASPAR2022 里是 'Nrf1'（MA0506.2）。"
    echo "  2) BINDetect 没有在这个 TF 的 motif 上找到足够位点，所以没产出 bed。"
    echo ""
    echo "该目录下实际存在的 *_all.bed（前 20 个）："
    find "$BINDETECT_DIR" -maxdepth 3 -type f -iname "*_all.bed" 2>/dev/null \
      | LC_ALL=C sort | head -n 20 || echo "  （一个都没有）"
  } >&2
  # 不要在失败路径上留下 0 字节 PDF，避免下游误当成有效产物
  rm -f "$OUT_PDF"
  exit 1
fi

echo "[plot_aggregate] ${TF} → ${TFBS}" >&2
mkdir -p "$(dirname "$OUT_PDF")"

TOBIAS PlotAggregate \
  --TFBS "$TFBS" \
  --signals "${SIGNALS[@]}" \
  --output "$OUT_PDF" \
  --share_y both \
  --plot_boundaries \
  --signal-on-x

# 再确认一次产物非空：TOBIAS 偶尔会在数据退化时写一个没有图形对象的 PDF
if [ ! -s "$OUT_PDF" ]; then
  echo "[plot_aggregate] PlotAggregate 退出码为 0，但 ${OUT_PDF} 是空文件" >&2
  rm -f "$OUT_PDF"
  exit 1
fi
