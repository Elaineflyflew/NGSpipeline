#!/usr/bin/env Rscript
# =============================================================================
#  diffbind.R —— 差异可及性（DiffBind + DESeq2/edgeR）
#
#  三个关键决定，都是踩过坑之后定的：
#
#  1) 固定 consensus 区间计数（dba.count(peaks = GRanges, summits = FALSE)）
#     让 DiffBind 自己合并各样本峰时，每个样本只在自己有峰的区域有值，
#     它会用 summits 模式补，等于把区间边界重新定义一遍，两次运行结果不一致。
#     固定一套区间，所有样本在同一批区域上数 reads，结果可复现，也和
#     consensus 统计对得上。
#
#  2) 归一化四级降级链
#     ATAC 的 consensus 是并集，零膨胀严重（4 样本实测约 29% 的区域至少有
#     一个样本计数为 0），DESeq2 的 size factor 用对数几何均值，直接报
#       every gene contains at least one zero, cannot compute log geometric means
#     这是**归一化阶段**就炸，跟 FDR/LFC 阈值无关。对症的做法是改用全库大小
#     归一化（DBA_NORM_LIB + DBA_LIBSIZE_FULL），它不依赖峰内计数。
#     所以按 默认 → 全库大小 → 全库大小+RLE → edgeR 逐级降级，并把实际用到的
#     方案写进 diffbind_method.txt（论文 methods 要写清楚用的是哪一套）。
#
#  3) 阈值不在这里切
#     报告输出全量（th = 1），FDR/LFC 由 diff_peaks.py 按参数秒级重切。
#     这样"换成 FDR 0.1 会剩多少"不用重跑 DiffBind。
# =============================================================================

suppressPackageStartupMessages({
  ok <- requireNamespace("DiffBind", quietly = TRUE)
  if (!ok) {
    cat("[diffbind] 没装 DiffBind。装：BiocManager::install(c('DiffBind','DESeq2'))\n",
        file = stderr())
    quit(status = 1)
  }
  library(DiffBind)
})

parse_args <- function(argv) {
  opt <- list(sheet = NULL, consensus = NULL, outdir = ".", prefix = "contrast",
              method = "DESeq2", min_members = 2L, g1 = NULL, g2 = NULL)
  i <- 1
  while (i <= length(argv)) {
    k <- argv[i]
    v <- if (i < length(argv)) argv[i + 1] else ""
    if (k == "--sheet")            { opt$sheet <- v; i <- i + 2 }
    else if (k == "--consensus")   { opt$consensus <- v; i <- i + 2 }
    else if (k == "--outdir")      { opt$outdir <- v; i <- i + 2 }
    else if (k == "--prefix")      { opt$prefix <- v; i <- i + 2 }
    else if (k == "--method")      { opt$method <- v; i <- i + 2 }
    else if (k == "--min-members") { opt$min_members <- as.integer(v); i <- i + 2 }
    else if (k == "--g1")          { opt$g1 <- v; i <- i + 2 }
    else if (k == "--g2")          { opt$g2 <- v; i <- i + 2 }
    else { cat("[diffbind] 未知参数：", k, "\n", file = stderr()); quit(status = 2) }
  }
  opt
}

opt <- parse_args(commandArgs(trailingOnly = TRUE))
if (is.null(opt$sheet) || is.null(opt$consensus)) {
  cat("[diffbind] 必须给 --sheet 与 --consensus\n", file = stderr()); quit(status = 2)
}
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------- 读样本表
sheet <- read.csv(opt$sheet, stringsAsFactors = FALSE)
if (nrow(sheet) < 2) {
  cat("[diffbind] 样本表少于 2 行，无法做差异分析\n", file = stderr()); quit(status = 1)
}
cat(sprintf("[diffbind] %d 个样本，%d 个分组\n",
            nrow(sheet), length(unique(sheet$Condition))), file = stderr())

dba_obj <- dba(sampleSheet = sheet)

# ---------------------------------------------------------------- 固定区间计数
cons <- read.table(opt$consensus, header = FALSE, stringsAsFactors = FALSE)
colnames(cons)[1:3] <- c("chr", "start", "end")
cons_gr <- GRanges(seqnames = cons$chr,
                   ranges = IRanges(start = cons$start + 1, end = cons$end))
cat(sprintf("[diffbind] 在 %d 个 consensus 区间上计数\n", length(cons_gr)), file = stderr())

dba_obj <- dba.count(dba_obj, peaks = cons_gr, summits = FALSE,
                     bUseSummarizeOverlaps = TRUE,   # PE 数据按 fragment 计，更准也更快
                     bParallel = FALSE)              # 共享服务器上别开一堆 fork

# ---------------------------------------------------------------- 对比 + 检验 + 降级
method <- if (tolower(opt$method) == "edger") DBA_EDGER else DBA_DESEQ2
method_name <- if (method == DBA_DESEQ2) "DESeq2" else "edgeR"
base_obj <- dba_obj        # 保住计数结果，重试时从干净对象重新 contrast

attempts <- list(
  list(label = sprintf("%s（默认归一化）", method_name), method = method, norm = NULL),
  list(label = sprintf("%s（全库大小归一化）", method_name),
       method = method, norm = DBA_NORM_LIB, library = DBA_LIBSIZE_FULL),
  list(label = sprintf("%s（全库大小 + RLE）", method_name),
       method = method, norm = DBA_NORM_RLE, library = DBA_LIBSIZE_FULL),
  list(label = "edgeR（全库大小归一化）",
       method = DBA_EDGER, norm = DBA_NORM_LIB, library = DBA_LIBSIZE_FULL)
)
key <- function(a) paste(a$method, a$norm, a$library)
attempts <- attempts[!duplicated(vapply(attempts, key, character(1)))]

run_one <- function(m, norm = NULL, library = NULL) {
  obj <- base_obj
  if (!is.null(norm) || !is.null(library)) {
    # method 必须显式传：归一化因子是按分析方法分别存的（pv$norm$DESeq2 / $edgeR），
    # 不传就算在默认方法名下，换成 edgeR 分析时等于白算
    a <- list(DBA = obj, method = m,
              normalize = if (is.null(norm)) DBA_NORM_DEFAULT else norm)
    if (!is.null(library)) a$library <- library
    obj <- do.call(dba.normalize, a)
  }
  # =-= group1/group2 必须传**样本 mask**，不能传条件名字符串 =-=
  # 实测（DiffBind 3.24.0）：pv.addContrast() 里是这段
  #     if (!is.logical(group1)) {
  #         if (max(group1) > length(pv$peaks)) stop("Invalid sample number in first group.")
  #         temp <- rep(FALSE, length(pv$peaks)); temp[group1] <- TRUE; group1 <- temp
  #     }
  # 也就是说非逻辑的 group1 被当成**样本编号**用，传 "MGUS" 会在 max("MGUS") > 4
  # 处直接 stop("Invalid sample number in first group")。
  # 所以要在 DBA$masks 里按条件名取逻辑向量，并用 name1/name2 命名对比。
  # 实测通过：dba.show(bContrasts=TRUE) → Group=MGUS Samples=2 / Group2=MM Samples=2，
  # 反向传参得到 Group=MM / Group2=MGUS，方向确实随传参改变。
  if (!is.null(opt$g1) && !is.null(opt$g2)) {
    for (gg in c(opt$g1, opt$g2)) {
      if (is.null(obj$masks[[gg]])) {
        # %r 不是 R 的 sprintf 格式（那是 Python 的 repr），会直接报错；
        # 而且用 stop() 抛出的错误原来会被外层 tryCatch 当成"归一化失败"吞掉。
        stop(sprintf("DBA$masks 里没有分组 %s（现有：%s）",
                     gg, paste(setdiff(names(obj$masks), ""), collapse = ",")))
      }
    }
    obj <- dba.contrast(obj,
                        group1 = obj$masks[[opt$g1]],
                        group2 = obj$masks[[opt$g2]],
                        name1 = opt$g1, name2 = opt$g2,
                        minMembers = opt$min_members)
  } else {
    obj <- dba.contrast(obj, categories = DBA_CONDITION, minMembers = opt$min_members)
  }
  if (length(obj$contrasts) == 0) {
    stop(simpleCondition("no usable contrast", class = "atacNoContrast"))
  }
  obj <- dba.analyze(obj, method = m, bGreylist = FALSE)
  # dba.analyze 失败时**不抛错**，只打一行 "Unable to complete analysis."，
  # 后面 dba.report 才炸出 "DESeq2 analysis has not been run" —— 极易误导人去查包版本。
  # 这里就地判失败，好让降级链继续往下走。
  db <- grep("^DB\\.", colnames(dba.show(obj, bContrasts = TRUE)), value = TRUE)
  if (length(db) == 0) stop("分析没有产出任何结果列")
  list(obj = obj, method = m)
}

dba_obj <- NULL; method_used <- NULL; method_const <- NULL; no_contrast <- FALSE
failures <- character(0)

# =-= 只对"可恢复的归一化问题"降级 =-=
# 原来 error handler 把**所有** error 都当成"这个方案不行"，然后换下一个。
# 于是任何编程错误（列名写错、变量不存在、sprintf 格式错）都会被静默吞掉，
# 最后拿一个兜底方案（edgeR 全库大小）跑出结果，并把它写进
# diffbind_method.txt 当作"实际使用"的方法 —— 方法学上完全说不通：
# 换方法的理由不是归一化失败，而是代码有 bug。
# 现在只对已知的归一化/样本量问题降级，其余错误直接抛出。
RECOVERABLE <- c("at least one zero", "cannot compute", "size factor",
                 "normalization factor", "no rows", "not enough",
                 "Unable to complete analysis", "fewer than",
                 "NA/NaN/Inf", "missing value where", "zero-variance",
                 "all samples have zero")
is_recoverable <- function(msg) {
  any(vapply(RECOVERABLE, function(p) grepl(p, msg, ignore.case = TRUE),
             logical(1)))
}

for (a in attempts) {
  cat(sprintf("[diffbind] 尝试：%s\n", a$label), file = stderr())
  res <- tryCatch(
    run_one(a$method, a$norm, a$library),
    error = function(e) {
      msg <- conditionMessage(e)
      if (inherits(e, "atacNoContrast")) { no_contrast <<- TRUE; return(NULL) }
      if (!is_recoverable(msg)) {
        stop(sprintf(paste0("[diffbind] 非归一化类错误（不降级；继续换方案会掩盖 bug）：",
                            "\n  方案=%s\n  错误=%s"), a$label, msg),
             call. = FALSE)
      }
      cat(sprintf("[diffbind]   → 失败（归一化类，可降级）：%s\n", msg), file = stderr())
      failures <<- c(failures, sprintf("%s\t%s", a$label, msg))
      NULL
    })
  if (no_contrast) break
  if (is.null(res)) next
  dba_obj <- res$obj
  method_const <- res$method        # DBA_DESEQ2 / DBA_EDGER，dba.report 要用它
  method_used <- a$label
  break
}

# 把每次失败的原因留档：methods 里若要写"因归一化失败改用全库大小"，
# 依据就是这一行，而不是凭记忆。
if (length(failures) > 0) {
  writeLines(c("attempt\tfailure", failures),
             file.path(opt$outdir, "diffbind_attempts.txt"))
}

if (is.null(dba_obj)) {
  if (no_contrast) {
    cat("[diffbind] 没有可用对比：每组样本数不足 minMembers\n", file = stderr())
  } else {
    cat("[diffbind] 所有归一化方案都没跑通。\n", file = stderr())
    cat("[diffbind] 最有效的办法是把 consensus 收窄：consensus.min_samples: 2\n",
        file = stderr())
  }
  quit(status = 1)
}

writeLines(method_used, file.path(opt$outdir, "diffbind_method.txt"))
cat(sprintf("[diffbind] 实际使用：%s\n", method_used), file = stderr())

# ---------------------------------------------------------------- 输出
info <- dba.show(dba_obj, bContrasts = TRUE)
if (all(c("Group", "Group2") %in% colnames(info))) {
  # dba.report 的 Fold = Conc(Group) - Conc(Group2)，**正值表示 Group 更高**。
  # 文件名必须写 <Group>_vs_<Group2>，否则 UP/DOWN 会被整体读反。
  contrast_name <- paste0(as.character(info$Group[1]), "_vs_", as.character(info$Group2[1]))
  # 方向断言：显式指定过 group1/group2 之后，diffbind 必须按我们给的顺序出对比。
  # 如果这里不相等，说明 DiffBind 换了水平顺序，UP/DOWN 会整体反过来 —— 宁可停下。
  if (!is.null(opt$g1) && !is.null(opt$g2)) {
    if (as.character(info$Group[1]) != opt$g1 || as.character(info$Group2[1]) != opt$g2) {
      cat(sprintf("[diffbind] 对比方向与配置不符：得到 %s，期望 %s_vs_%s\n",
                  contrast_name, opt$g1, opt$g2), file = stderr())
      quit(status = 1)
    }
  }
} else {
  contrast_name <- opt$prefix
}

# =-= method 必须显式传 =-=
# 降级链可能最终用的是 edgeR，而 dba.report 默认取 DBA$config$AnalysisMethod
# （默认 DESeq2）。不传就会去取一份根本没跑过的结果，报
# "DESeq2 analysis has not been run"——看起来像包坏了，其实是参数没传。
rep <- as.data.frame(dba.report(dba_obj, method = method_const, th = 1, bCounts = TRUE))
write.table(rep, file.path(opt$outdir, sprintf("%s.report.tsv", opt$prefix)),
            sep = "\t", quote = FALSE, row.names = FALSE)

# =-= 归一化计数：走公开接口 dba.report(bNormalized=TRUE) =-=
# 之前读的是 DBA$norm[[method]]$norm.cnts —— 内部字段，不同版本可能改名或为 NULL；
# 而且兜底时抓 `^(Reads|Conc)_` 会误抓到 `Conc_<组名>`（那是组浓度，不是样本计数），
# 还会引用一个并不存在的 `interval` 列。这里全部改成公开接口。
norm_path <- file.path(opt$outdir, sprintf("%s.norm_counts.tsv", opt$prefix))
rep_norm <- tryCatch(
  as.data.frame(dba.report(dba_obj, method = method_const, th = 1,
                           bCounts = TRUE, bNormalized = TRUE)),
  error = function(e) NULL)

# =-= 计数列必须按 SampleID 选，不能靠 grep("^Reads_") =-=
# dba.report() 的样本计数列没有 `Reads_` 前缀这个保证：它直接用样本表里的
# SampleID 当列名（本项目是 CB02_MGUS / CB18_MGUS / tumour_024_MM / ...）。
# 原来 grep("^Reads_", ...) 在这种命名下命中 0 列，于是走到 else 分支，
# 写出一张 "normalized_counts_unavailable" 的状态说明——文件存在、格式合法、
# 但一个样本的计数都没有，下游 merge 时会静默丢列。
# 现在两个候选名都认（SampleID 与 Reads_<SampleID>），并逐个断言齐全。
sample_ids <- as.character(sheet$SampleID)
if (anyDuplicated(sample_ids)) {
  dups <- unique(sample_ids[duplicated(sample_ids)])
  cat("[diffbind] 样本表 SampleID 重复：", paste(dups, collapse = ", "),
      "—— DiffBind 要求唯一，否则计数列会互相覆盖\n", file = stderr())
  quit(status = 1)
}

cnt_cols <- character(0)
matched <- character(0)
if (!is.null(rep_norm)) {
  cn <- colnames(rep_norm)
  for (sid in sample_ids) {
    cand <- c(sid, paste0("Reads_", sid))
    hit <- cand[cand %in% cn]
    if (length(hit) > 0) {
      cnt_cols <- c(cnt_cols, hit[1])
      matched <- c(matched, sid)
    }
  }
}
missing_ids <- setdiff(sample_ids, matched)

if (length(cnt_cols) == length(sample_ids) && length(cnt_cols) > 0) {
  out_df <- rep_norm[, cnt_cols, drop = FALSE]
  colnames(out_df) <- matched      # 统一成纯 SampleID，下游 merge 才对得上
  # 区间 ID 用坐标重新构造，不依赖 report 的行名格式
  # （行名在 DiffBind 不同版本里可能是 "1"、"chr1:100-200" 或 GRanges 序号，
  #  拿它当 key 做 merge 是不可靠的）。
  if (all(c("seqnames", "start", "end") %in% colnames(rep_norm))) {
    out_df$interval <- sprintf("%s:%d-%d", as.character(rep_norm$seqnames),
                               as.integer(rep_norm$start), as.integer(rep_norm$end))
  } else {
    out_df$interval <- rownames(rep_norm)
    cat("[diffbind] 警告：report 里没有 seqnames/start/end，区间 ID 退回用行名\n",
        file = stderr())
  }
  out_df <- out_df[, c("interval", matched), drop = FALSE]
  write.table(out_df, norm_path, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(sprintf("[diffbind] 归一化计数：%d 个区间 × %d 个样本\n",
              nrow(out_df), length(matched)), file = stderr())
} else {
  # 这个文件是 rule 声明的 output，必须存在；但绝不能写成"看起来有数据"的空表。
  # 用 key/value 形式明确说明失败原因，下游/人工一看就知道该怎么处理。
  reason <- if (is.null(rep_norm)) {
    "dba.report(bNormalized=TRUE) 失败"
  } else if (length(missing_ids) > 0) {
    paste0("report 缺少样本列：", paste(missing_ids, collapse = ","))
  } else {
    "report 里没有可用的样本计数列"
  }
  writeLines(c("status\tnormalized_counts_unavailable",
               paste0("reason\t", reason),
               paste0("expected_samples\t", paste(sample_ids, collapse = ",")),
               paste0("report_columns\t", if (is.null(rep_norm)) ""
                      else paste(colnames(rep_norm), collapse = ","))), norm_path)
  cat("[diffbind] 警告：归一化计数导出失败（", reason,
      "），norm_counts.tsv 只写状态说明\n", file = stderr())
}

pick_col <- function(df, pats) {
  for (p in pats) {
    hit <- grep(p, colnames(df), value = TRUE)
    if (length(hit) > 0) return(hit[1])
  }
  NULL
}
fold_col <- pick_col(rep, c("^Fold$", "^Fold\\."))
fdr_col  <- pick_col(rep, c("^FDR$", "^FDR\\."))
if (!is.null(fold_col) && !is.null(fdr_col)) {
  lfc <- rep[[fold_col]]
  q <- rep[[fdr_col]]
  png(file.path(opt$outdir, sprintf("%s.volcano.png", opt$prefix)),
      width = 1400, height = 1200, res = 180)
  plot(lfc, -log10(q), pch = 20, cex = 0.4,
       col = ifelse(q < 0.05 & abs(lfc) > 1, "#C0392B", "grey60"),
       xlab = sprintf("log2 fold change (%s vs %s)", info$Group[1], info$Group2[1]),
       ylab = "-log10 FDR",
       main = sprintf("%s  (%d intervals, %d with FDR<0.05)",
                      contrast_name, nrow(rep), sum(q < 0.05, na.rm = TRUE)))
  abline(h = -log10(0.05), lty = 2, col = "grey40")
  abline(v = c(-1, 1), lty = 2, col = "grey40")
  dev.off()
}

# 样本层面 PCA（在 consensus 区间信号上）：先看批次还是先看分组，这张图说了算
png(file.path(opt$outdir, sprintf("%s.pca.png", opt$prefix)),
    width = 1400, height = 1200, res = 180)
try(dba.plotPCA(dba_obj, DBA_CONDITION, label = DBA_ID), silent = TRUE)
dev.off()

n_sig_msg <- if (!is.null(fdr_col)) {
  sprintf("%d", sum(rep[[fdr_col]] < 0.05, na.rm = TRUE))
} else {
  "NA（报告里没有 FDR 列）"
}
cat(sprintf("[diffbind] 完成：%d 个区间，FDR<0.05 的 %s 个\n",
            nrow(rep), n_sig_msg), file = stderr())
