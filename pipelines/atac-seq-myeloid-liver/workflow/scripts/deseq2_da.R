#!/usr/bin/env Rscript
# =============================================================================
#  deseq2_da.R —— 正交验证：featureCounts 计数 + DESeq2
#
#  为什么还要再跑一遍：
#    DiffBind 封装了计数、归一化、检验三件事，任何一环出问题都只表现为"结果不一样"。
#    用 featureCounts（HTSeq 风格的区间计数）+ DESeq2 独立跑一遍，两套结果的
#    log2FC 相关性 > 0.9、显著集合重叠 Jaccard > 0.5，才能说"差异是真的"，
#    而不是某个包的默认参数造成的。
#
#  与 DiffBind 的口径差异（要在 methods 里写清楚）：
#    - 计数单位：featureCounts -p 按 fragment 计；DiffBind bUseSummarizeOverlaps 同理
#    - 归一化：DESeq2 默认 size factor（与 DiffBind 的 DESeq2 后端一致）
#    - 因此两套结果应当高度一致；不一致时优先怀疑 consensus 区间与 BAM 的坐标一致性
# =============================================================================

suppressPackageStartupMessages({
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    cat("[deseq2] 没装 DESeq2\n", file = stderr()); quit(status = 1)
  }
  library(DESeq2)
})

parse_args <- function(argv) {
  opt <- list(counts = NULL, sheet = NULL, out = NULL, g1 = NULL, g2 = NULL)
  i <- 1
  while (i <= length(argv)) {
    k <- argv[i]; v <- if (i < length(argv)) argv[i + 1] else ""
    if (k == "--counts")      { opt$counts <- v; i <- i + 2 }
    else if (k == "--sheet")  { opt$sheet <- v; i <- i + 2 }
    else if (k == "--out")    { opt$out <- v; i <- i + 2 }
    else if (k == "--g1")     { opt$g1 <- v; i <- i + 2 }
    else if (k == "--g2")     { opt$g2 <- v; i <- i + 2 }
    else { cat("[deseq2] 未知参数：", k, "\n", file = stderr()); quit(status = 2) }
  }
  opt
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(opt$counts) || is.null(opt$sheet) || is.null(opt$out)) {
  cat("[deseq2] 需要 --counts --sheet --out\n", file = stderr()); quit(status = 2)
}

raw <- read.delim(opt$counts, comment.char = "#", stringsAsFactors = FALSE,
                  check.names = FALSE)
mat <- as.matrix(raw[, 7:ncol(raw), drop = FALSE])
rownames(mat) <- raw$Geneid
# featureCounts 的列名是 BAM 的完整路径或文件名，形如
#   /path/CB02_MGUS.filt.bam  或  CB02_MGUS.filt.bam
# 只 sub("\\.bam$") 会留下 "CB02_MGUS.filt"，与 sample sheet 的 SampleID
# （CB02_MGUS）匹配不上，match() 全变 NA → 直接退出。
# 这里把 .filt/.markdup/.sorted 这类中间后缀一起去掉。
colnames(mat) <- sub(".*/", "", colnames(mat))
colnames(mat) <- sub("\\.bam$", "", colnames(mat))
colnames(mat) <- sub("\\.(filt|markdup|sorted|nsort|shift)$", "", colnames(mat))

sheet <- read.csv(opt$sheet, stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("SampleID", "Condition") %in% colnames(sheet))) {
  cat("[deseq2] sample sheet 缺少 SampleID / Condition 列：",
      paste(colnames(sheet), collapse = ","), "\n", file = stderr())
  quit(status = 1)
}
# 用 bamReads 的 basename 做精确映射，比猜列名可靠
if ("bamReads" %in% colnames(sheet)) {
  key <- sub("\\.bam$", "", basename(sheet$bamReads))
  key <- sub("\\.(filt|markdup|sorted|nsort|shift)$", "", key)
  idx <- match(colnames(mat), key)
} else {
  idx <- match(colnames(mat), sheet$SampleID)
}
if (any(is.na(idx))) {
  cat("[deseq2] 计数矩阵的样本与 sample sheet 对不上\n", file = stderr())
  cat("[deseq2]   计数列：", paste(colnames(mat), collapse = ", "), "\n", file = stderr())
  cat("[deseq2]   SampleID：", paste(sheet$SampleID, collapse = ", "), "\n", file = stderr())
  quit(status = 1)
}
sheet <- sheet[idx, ]
if (anyDuplicated(sheet$SampleID)) {
  cat("[deseq2] sample sheet 映射后出现重复样本\n", file = stderr()); quit(status = 1)
}
coldata <- data.frame(condition = factor(sheet$Condition), row.names = sheet$SampleID)
if (!all(c(opt$g1, opt$g2) %in% levels(coldata$condition))) {
  cat("[deseq2] --g1/--g2 不在 Condition 里：",
      paste(levels(coldata$condition), collapse = ","), "\n", file = stderr())
  quit(status = 1)
}
# 固定 factor 水平顺序，保证 log2FC 的方向恒为 g1/g2，与 DiffBind 的
# <group1>_vs_<group2>（正值 = group1 更高）保持同一坐标
coldata$condition <- factor(coldata$condition, levels = c(opt$g2, opt$g1))

dds <- DESeqDataSetFromMatrix(countData = mat, colData = coldata, design = ~ condition)
keep <- rowSums(counts(dds) >= 10) >= 2
dds <- dds[keep, ]
cat(sprintf("[deseq2] 保留 %d / %d 个区间（至少在 2 个样本里 >=10 reads）\n",
            sum(keep), length(keep)), file = stderr())

dds <- DESeq(dds, quiet = TRUE)
res <- results(dds, contrast = c("condition", opt$g1, opt$g2))
out <- as.data.frame(res)
out$interval <- rownames(out)
out <- out[order(out$padj), ]
write.table(out, opt$out, sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("[deseq2] 完成：padj<0.05 的区间 %d 个\n",
            sum(out$padj < 0.05, na.rm = TRUE)), file = stderr())
