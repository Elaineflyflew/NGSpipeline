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
method_name <- if (method == DBA_DESEQ2) "DESeq2" else "edgeR"
base_obj <- dba_obj          # 保住计数结果，重试时从干净对象重新 contrast

# 归一化失败的两类真实原因（都在服务器上实测过）：
#   1) DESeq2 的 size factor 用对数几何均值，要求每个区域都至少在部分样本里
#      有计数。ATAC 的 consensus 是并集，零膨胀严重（实测 4 样本时 29% 的区域
#      至少一个样本为 0），于是直接报
#        every gene contains at least one zero, cannot compute log geometric means
#      这是归一化阶段就炸，跟 FDR / LFC 阈值无关。
#   2) 部分 edgeR 版本（实测 5.0.0 + DiffBind 3.24）在稀疏矩阵上会给出 NA
#      归一化因子，随后 qr.default(contrast) 报 NA/NaN/Inf。
#
# 对症的解法是别再从峰内计数去估 size factor，直接用全库测序深度：
#   library = DBA_LIBSIZE_FULL  → 用 BAM 里的总 reads 当文库大小
# 这条路不依赖任何估计，对零计数免疫，也是 DiffBind 文档里针对
# "peak 内 reads 归一化被少数强峰带偏" 时推荐的设置。
# 所以按 默认 → 全库大小 → 全库大小+RLE → 换 edgeR 的顺序逐级降级。
attempts <- list(
  list(label = sprintf("%s（默认归一化）", method_name),
       method = method, norm = NULL, library = NULL),
  list(label = sprintf("%s（全库大小归一化）", method_name),
       method = method, norm = DBA_NORM_LIB, library = DBA_LIBSIZE_FULL),
  list(label = sprintf("%s（全库大小 + RLE）", method_name),
       method = method, norm = DBA_NORM_RLE, library = DBA_LIBSIZE_FULL),
  list(label = "edgeR（全库大小归一化）",
       method = DBA_EDGER, norm = DBA_NORM_LIB, library = DBA_LIBSIZE_FULL)
)
# 用户选了 edgeR 时，第 1 条和第 4 条其实是同一套参数，去掉重复
key <- function(a) paste(a$method, a$norm, a$library)
attempts <- attempts[!duplicated(vapply(attempts, key, character(1)))]

run_analysis <- function(m, norm = NULL, library = NULL) {
  obj <- base_obj
  if (!is.null(norm) || !is.null(library)) {
    # method 必须显式传：DiffBind 的归一化因子是按分析方法分别存的
    # （pv$norm$DESeq2 / pv$norm$edgeR）。不传就按 config 的默认方法算，
    # 之后换成 edgeR 分析时拿不到这套因子，等于白算。
    a <- list(DBA = obj, method = m,
              normalize = if (is.null(norm)) DBA_NORM_DEFAULT else norm)
    if (!is.null(library)) a$library <- library
    obj <- do.call(dba.normalize, a)
  }
  obj <- dba.contrast(obj, categories = DBA_CONDITION,
                      minMembers = opt$min_members)
  # 对比数为 0 说明样本数不够，换归一化也救不回来 —— 单独标出来，别当成
  # 归一化失败，否则最后给用户的建议会指错方向
  if (length(obj$contrasts) == 0) {
    stop(simpleCondition("no usable contrast", class = "atacNoContrast"))
  }
  obj <- dba.analyze(obj, method = m, bGreylist = FALSE)
  # 分析失败时 dba.analyze 不抛错、只打一行 "Unable to complete analysis."，
  # 后面 dba.report 才炸出一句 "DESeq2 analysis has not been run" —— 极容易
  # 误导人去查 R 包版本。这里就地判失败，好让降级链继续往下走。
  db <- grep("^DB\\.", colnames(dba.show(obj, bContrasts = TRUE)), value = TRUE)
  if (length(db) == 0) stop("分析没有产出任何结果列（见上面的 DiffBind 原始报错）")
  obj
}

dba_obj <- NULL
method_used <- NULL
no_contrast <- FALSE
for (a in attempts) {
  cat(sprintf("[diffbind] 尝试：%s\n", a$label), file = stderr())
  res <- tryCatch(
    run_analysis(a$method, a$norm, a$library),
    error = function(e) {
      if (inherits(e, "atacNoContrast")) {
        no_contrast <<- TRUE
        return(NULL)
      }
      cat(sprintf("[diffbind]   → 失败：%s\n", conditionMessage(e)), file = stderr())
      NULL
    }
  )
  if (no_contrast) break
  if (is.null(res)) next
  dba_obj <- res
  method_used <- a$label
  break
}

if (is.null(dba_obj)) {
  if (no_contrast) {
    cat("[diffbind] 没有可用的对比（每组样本数不足 minMembers）\n", file = stderr())
    quit(status = 1)
  }
  cat("[diffbind] 所有归一化方案都没跑通 —— 差异分析失败。\n", file = stderr())
  cat("[diffbind] 常见原因：计数矩阵过度稀疏、对比组内样本数不足、peak 集与 BAM 不匹配。\n",
      file = stderr())
  cat("[diffbind] 如果上面反复出现 every gene contains at least one zero，\n", file = stderr())
  cat("[diffbind] 最有效的办法是把 consensus 收窄成更密的交集集：\n", file = stderr())
  cat("[diffbind]   bin/atac-multi ... --min-samples 2 --stages consensus,diffbind --force\n",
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
