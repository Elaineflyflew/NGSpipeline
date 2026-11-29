#!/usr/bin/env Rscript
# =============================================================================
#  src/py/diffbind.R —— DiffBind 差异可及性分析
#
#  为什么用固定 consensus peak 集（dba.count(peaks=...)）而不是让 DiffBind
#  自己合并各样本 peak：
#    自己合并时，每个样本只在自己有 peak 的区域有计数，其他区域是 NA，
#    DiffBind 会用 "summits" 模式补，但那会把区域边界重新定义一遍，
#    不同运行之间结果不可复现。固定一个 consensus 集，所有样本在同一批
#    区域上数 reads，结果可比、可复现，也和 ⑩ 的 consensus 统计对得上。
#
#  输出（每个对比一份）：
#    <contrast>.report.tsv     全部 peak 的统计（未过滤，阈值留给下游）
#    <contrast>.norm_counts.tsv 归一化后的计数
#    diffbind_contrasts.tsv    对比列表
#    diffbind_pca.pdf          样本在 peak 信号上的 PCA（看批次效应）
#
#  阈值不在这里过滤：报告里要展示"如果换个 FDR 会剩多少"，所以把全量结果
#  交给 diff_peaks.py 按参数切。
# =============================================================================

suppressPackageStartupMessages({
  ok <- requireNamespace("DiffBind", quietly = TRUE)
  if (!ok) {
    cat("[diffbind] 没有 DiffBind 包。装：\n", file = stderr())
    cat("  BiocManager::install(c('DiffBind','DESeq2'))\n", file = stderr())
    quit(status = 1)
  }
  library(DiffBind)
})

# ---------------------------------------------------------------- 参数
parse_args <- function(argv) {
  opt <- list(sheet = NULL, outdir = ".", method = "DESeq2", fdr = 0.05,
              lfc = 1.0, consensus = NULL, min_members = 2)
  i <- 1
  while (i <= length(argv)) {
    k <- argv[i]
    v <- if (i < length(argv)) argv[i + 1] else ""
    if (k == "--sheet")            { opt$sheet <- v; i <- i + 2 }
    else if (k == "--outdir")      { opt$outdir <- v; i <- i + 2 }
    else if (k == "--method")      { opt$method <- v; i <- i + 2 }
    else if (k == "--fdr")         { opt$fdr <- as.numeric(v); i <- i + 2 }
    else if (k == "--lfc")         { opt$lfc <- as.numeric(v); i <- i + 2 }
    else if (k == "--consensus")   { opt$consensus <- v; i <- i + 2 }
    else if (k == "--min-members") { opt$min_members <- as.integer(v); i <- i + 2 }
    else { cat("[diffbind] 未知参数:", k, "\n", file = stderr()); quit(status = 2) }
  }
  opt
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(opt$sheet) || is.null(opt$consensus)) {
  cat("[diffbind] 必须给 --sheet 和 --consensus\n", file = stderr())
  quit(status = 2)
}
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------- 读样本表
sheet <- read.csv(opt$sheet, stringsAsFactors = FALSE)
if (nrow(sheet) < 2) {
  cat("[diffbind] 样本表少于 2 行，无法做差异分析\n", file = stderr())
  quit(status = 1)
}

cat(sprintf("[diffbind] %d 个样本，%d 个分组，方法 %s\n",
            nrow(sheet), length(unique(sheet$Condition)), opt$method),
    file = stderr())

dba_obj <- dba(sampleSheet = sheet)

# ---------------------------------------------------------------- 固定 consensus 集
cons <- read.table(opt$consensus, header = FALSE, stringsAsFactors = FALSE)
colnames(cons)[1:3] <- c("chr", "start", "end")
cons_gr <- GRanges(seqnames = cons$chr,
                   ranges = IRanges(start = cons$start + 1, end = cons$end))

cat(sprintf("[diffbind] 在 %d 个 consensus 区域上计数\n", length(cons_gr)),
    file = stderr())

# summits = FALSE：不要重新定义 peak 中心，否则区域边界会随样本变化
# bParallel = FALSE：避免在共享服务器上开出几十个 fork
dba_obj <- dba.count(dba_obj, peaks = cons_gr, summits = FALSE, bParallel = FALSE)

# ---------------------------------------------------------------- 对比与检验
# 注意：出错点可能在 dba.contrast 里 —— DiffBind 在 contrast 阶段就会按
# 分析方法算归一化因子（DESeq2 用 estimateSizeFactorsForMatrix），
# 所以只包 dba.analyze 是不够的，必须整段（contrast + analyze）一起兜底。
method <- if (tolower(opt$method) == "edger") DBA_EDGER else DBA_DESEQ2
base_obj <- dba_obj          # 保住计数结果，重试时从干净对象重新 contrast

run_analysis <- function(m, norm = NULL) {
  obj <- base_obj
  # norm = NULL 走 DiffBind 默认（RLE，内部用 DESeq2 的 size factor，
  # 稀疏矩阵上会炸）；DBA_NORM_LIB 用文库大小，对零计数免疫。
  if (!is.null(norm)) obj <- dba.normalize(obj, normalize = norm)
  obj <- dba.contrast(obj, categories = DBA_CONDITION,
                      minMembers = opt$min_members)
  if (length(obj$contrasts) == 0) return(NULL)
  dba.analyze(obj, method = m, bGreylist = FALSE)
}

# DESeq2 的 size factor 用对数几何均值，要求每个区域至少在部分样本里有计数。
# 峰集小、数据稀疏、或某些区域整组都是 0 时会直接报
#   every gene contains at least one zero, cannot compute log geometric means
# 这不是换阈值能躲掉的，所以自动降级到 edgeR（TMM 对零计数宽容得多）。
method_used <- if (method == DBA_DESEQ2) "DESeq2" else "edgeR"
dba_obj <- tryCatch(
  run_analysis(method),
  error = function(e) {
    cat(sprintf("[diffbind] 默认归一化 + %s 失败：%s\n", method_used, conditionMessage(e)),
        file = stderr())
    cat("[diffbind] 自动降级：文库大小归一化（DBA_NORM_LIB）+ edgeR 重试\n",
        file = stderr())
    method_used <<- "edgeR (DBA_NORM_LIB)"
    run_analysis(DBA_EDGER, norm = DBA_NORM_LIB)
  }
)
if (is.null(dba_obj)) {
  cat("[diffbind] 没有可用的对比（每组样本数不足 minMembers）\n", file = stderr())
  quit(status = 1)
}
# 分析失败时 dba.analyze 不抛错、只打一行 "Unable to complete analysis."，
# 后面 dba.report 才炸出一句 "DESeq2 analysis has not been run" —— 极容易
# 误导人去查 R 包版本。这里先自己检查，把真实原因说清楚。
db_cols <- grep("^DB\\.", colnames(dba.show(dba_obj, bContrasts = TRUE)), value = TRUE)
if (length(db_cols) == 0) {
  cat("[diffbind] 检验没有产出任何显著结果列 —— 分析本身失败了。\n",
      file = stderr())
  cat("[diffbind] 常见原因：对比组内样本数不足、计数矩阵过度稀疏（大量区域整组为 0）、\n",
      file = stderr())
  cat("[diffbind] 或 peak 集与 BAM 不匹配。先看上面的 DiffBind 原始报错。\n",
      file = stderr())
  quit(status = 1)
}

writeLines(method_used, file.path(opt$outdir, "diffbind_method.txt"))
cat(sprintf("[diffbind] 检验方法：%s\n", method_used), file = stderr())

# ---------------------------------------------------------------- 输出
info <- dba.show(dba_obj, bContrasts = TRUE)

# dba.show 的行名是 1/2/...（对比序号），不是"哪两组比"——直接拿来当文件名，
# 出来的就是 1.report.tsv，报告里也没法读。真正的组名在 Group / Group2 两列。
#
# 方向很关键：dba.report 的 Fold = Conc(Group) - Conc(Group2)，**正值表示第一组
# （Group）更高**。所以文件名必须写成 <Group>_vs_<Group2>，这样 "UP = 前者更高"
# 才和读者的直觉一致。写成 Group2_vs_Group 会把 UP/DOWN 全部读反。
if (all(c("Group", "Group2") %in% colnames(info))) {
  ct_names <- paste0(as.character(info$Group), "_vs_", as.character(info$Group2))
} else {
  ct_names <- rownames(info)
}
if (is.null(ct_names)) ct_names <- paste0("contrast_", seq_len(nrow(info)))
# 多因子设计下可能出现同名对比，加序号区分，否则后一个会覆盖前一个
if (anyDuplicated(ct_names)) {
  ct_names <- paste0(ct_names, "_", seq_along(ct_names))
}

# 对比列表：报告里要显示"哪两组比、各多少样本"
write.table(
  data.frame(contrast = ct_names, method = method_used, info, check.names = FALSE),
  file = file.path(opt$outdir, "diffbind_contrasts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 保留大小写：文件名直接进报告和 diffmotif 的目录名，mock_vs_hcv 比
# Mock_vs_HCV 难读。只把非字母数字换成下划线。
slug <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  gsub("^_+|_+$", "", x)
}

for (i in seq_along(ct_names)) {
  nm <- ct_names[i]
  # th = 1 表示不过滤：下游按 --fdr / --lfc 自己切，报告里也能画火山图
  res <- dba.report(dba_obj, contrast = i, th = 1, bCounts = TRUE)
  df <- as.data.frame(res)
  if (nrow(df) == 0) {
    cat(sprintf("[diffbind] 对比 %s 无结果，跳过\n", nm), file = stderr())
    next
  }
  out <- file.path(opt$outdir, sprintf("%s.report.tsv", slug(nm)))
  write.table(df, file = out, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("[diffbind] %s: %d 个区域 → %s\n", nm, nrow(df), basename(out)),
      file = stderr())
}

# ---------------------------------------------------------------- 归一化计数与 PCA
counts <- tryCatch({
  ps <- dba.peakset(dba_obj, bRetrieve = TRUE)
  as.data.frame(mcols(ps))
}, error = function(e) NULL)

if (!is.null(counts) && ncol(counts) > 0) {
  write.table(counts,
              file = file.path(opt$outdir, "diffbind_norm_counts.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}

# PCA：判断样本是按分组聚在一起（好），还是按批次/建库顺序聚（坏）
tryCatch({
  pdf(file.path(opt$outdir, "diffbind_pca.pdf"), width = 6, height = 5)
  dba.plotPCA(dba_obj, DBA_CONDITION, label = DBA_ID)
  dev.off()
}, error = function(e) {
  cat("[diffbind] PCA 画不出来（不影响结果表）:", conditionMessage(e), "\n",
      file = stderr())
  try(dev.off(), silent = TRUE)
})

cat("[diffbind] 完成\n", file = stderr())
