# Public reanalysis of four paired cell lines, run from the project root.
# 公开数据再分析。四个配对细胞系，请从项目根目录运行。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]]))
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
local({
  if (!file.exists("01-bulk/paired-study.R")) stop("Open the repository root first.")
  if (dir.exists("local/study-library")) .libPaths(c("local/study-library", .libPaths()))
  needed <- c("limma", "edgeR", "SummarizedExperiment", "airway")
  if (length(setdiff(needed, rownames(installed.packages()))))
    stop("Run Rscript --vanilla 01-bulk/study-install.R first.")
  out <- "results/paired-study"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write_result <- function(tab, name)
    write.csv(tab, file.path(out, name), row.names = FALSE)

  # Retrospective target from the original paper. Correct across the full panel.
  # 按原文回顾性选定一个基因，只用于再分析。仍对全体受检基因校正。
  target <- "ENSG00000103196"   # CRISPLD2
  min_cpm <- 1
  min_samples <- 4L
  data("airway", package = "airway", envir = environment())
  x <- SummarizedExperiment::assay(airway, "counts")
  meta <- as.data.frame(SummarizedExperiment::colData(airway))
  s <- data.frame(sample = rownames(meta), donor = factor(meta$cell),
                  group = factor(meta$dex, levels = c("untrt", "trt")))
  validate_pairs <- function(mat, info) {
    stopifnot(is.matrix(mat), !anyNA(mat), !anyNA(info),
              !anyDuplicated(info$sample), !anyDuplicated(rownames(mat)),
              identical(colnames(mat), info$sample), all(colSums(mat) > 0),
              all(mat >= 0), all(is.finite(mat)), all(mat == floor(mat)),
              nlevels(info$group) == 2, nlevels(info$donor) >= 3,
              all(table(info$donor, info$group) == 1))
  }
  validate_pairs(x, s)
  stopifnot(ncol(x) == 8, all(as.character(meta$albut) == "untrt"),
            target %in% rownames(x))
  # Misalignment and a broken pair must fail. / 两个反例均必须触发报错。
  broken <- s
  broken$group[1] <- if (broken$group[1] == "trt") "untrt" else "trt"
  stopifnot(inherits(try(validate_pairs(x, s[8:1, ]), silent = TRUE), "try-error"),
            inherits(try(validate_pairs(x, broken), silent = TRUE), "try-error"))

  # A fixed, group-blind expression filter. Keep the same genes for all refits.
  # 先按总计数计算 CPM，不使用组别筛选。后续重拟合沿用同一受检集合。
  keep <- rowSums(edgeR::cpm(x) >= min_cpm) >= min_samples
  counts <- x[keep, , drop = FALSE]
  stopifnot(target %in% rownames(counts))
  write_result(cbind(s, total = colSums(x), retained = colSums(counts)), "design.csv")
  fit_model <- function(counts, s, paired = TRUE) {
    s <- droplevels(s)
    validate_pairs(counts, s)
    design <- if (paired) model.matrix(~ donor + group, s) else model.matrix(~ group, s)
    stopifnot(qr(design)$rank == ncol(design), nrow(design) > ncol(design))
    dge <- edgeR::calcNormFactors(edgeR::DGEList(counts), method = "TMM")
    v <- limma::voom(dge, design, plot = FALSE)
    fit <- limma::eBayes(limma::lmFit(v, design))
    tab <- limma::topTable(fit, coef = "grouptrt", number = Inf, sort.by = "none",
                           confint = 0.95, adjust.method = "BH")
    stopifnot(identical(rownames(tab), rownames(counts)), all(is.finite(tab$logFC)))
    list(table = data.frame(id = rownames(tab), tab, row.names = NULL),
         logcpm = v$E[target, ], residual_df = nrow(design) - ncol(design),
         moderated_df = unname(fit$df.total[match(target, rownames(counts))]))
  }
  primary <- fit_model(counts, s)
  # Deliberately omit pairing to diagnose sensitivity. Do not pick models by P.
  # 故意忽略配对作敏感性对照，不能根据显著性改选主模型。
  omitted <- fit_model(counts, s, FALSE)
  write_result(primary$table, "all-genes.csv")
  extract <- function(fit, label) {
    z <- fit$table[fit$table$id == target, ]
    data.frame(analysis = label, df_residual = fit$residual_df, df_moderated = fit$moderated_df,
               log2FC = z$logFC, lower = z$CI.L, upper = z$CI.R,
               p = z$P.Value, BH = z$adj.P.Val)
  }
  refits <- lapply(levels(s$donor), function(d) {
    j <- s$donor != d
    partial <- fit_model(counts[, j], s[j, ])
    extract(partial, paste0("omit_", d))
  })
  result <- do.call(rbind, c(list(extract(primary, "paired"),
                                 extract(omitted, "ignore_pairing")), refits))
  write_result(result, "sensitivity.csv")

  # A different estimand: the equal-weight mean within-donor logCPM difference.
  # 与加权回归不同，这里计算每位供者等权的 logCPM 差值。
  pairs <- do.call(rbind, lapply(levels(s$donor), function(d) {
    j <- s$donor == d
    data.frame(donor = d, control = unname(primary$logcpm[j & s$group == "untrt"]),
               treated = unname(primary$logcpm[j & s$group == "trt"]))
  }))
  delta <- pairs$treated - pairs$control
  pairs$delta <- delta
  flips <- as.matrix(expand.grid(rep(list(c(-1, 1)), length(delta))))
  means <- drop(flips %*% delta) / length(delta)
  p_flip <- mean(abs(means) >= abs(mean(delta)) - 1e-10)
  write_result(pairs, "pairs.csv")
  write_result(data.frame(permutation = seq_along(means), mean_change = means), "sign-flips.csv")
  summary <- data.frame(input_genes = nrow(x), tested = sum(keep), min_cpm, min_samples,
                        n_donors = nrow(pairs), n_sign_patterns = length(means),
                        flip_p = p_flip, average_change = mean(delta),
                        n_BH_05 = sum(primary$table$adj.P.Val < 0.05, na.rm = TRUE))
  write_result(summary, "summary.csv")
  stopifnot(nrow(result) == 6, result$df_residual[1] == 3,
            all(result$lower <= result$log2FC & result$log2FC <= result$upper),
            all(result$BH >= result$p - 1e-10), length(means) == 16,
            p_flip >= 2/length(means), max(abs(sort(means) + rev(sort(means)))) < 1e-8)
  png(file.path(out, "pairing.png"), width = 1800, height = 825, res = 160)
  tryCatch({
    par(mfrow = c(1, 2), bg = "#F7FAFC", fg = "#233950", col.axis = "#41576A",
        col.lab = "#233950", mar = c(4.6, 4.5, 4.6, 1.6), las = 1, family = "sans")
    pal <- c("#00685D", "#AE5014", "#654E9E", "#296CA6")
    plot(NA, xlim = c(.82, 2.18), ylim = range(c(pairs$control, pairs$treated)) + c(-.2,.2),
         xaxt = "n", xlab = "", ylab = "Normalized log2 CPM", bty = "l")
    axis(1, at = 1:2, labels = c("Control", "Treated"), tick = FALSE)
    segments(1, pairs$control, 2, pairs$treated, col = pal, lwd = 2.5)
    points(rep(1:2, each = 4), c(pairs$control, pairs$treated), col = pal, pch = 16, cex = 1.25)
    title("CRISPLD2 within donors", line = 2.2, adj = 0, col.main = "#112D48")
    mtext("Each line connects two samples from one donor", 3, line = .7, adj = 0, cex = .90)
    par(mar = c(4.6, 6.5, 4.6, 1.5))
    y <- rev(1:6)
    limits <- range(c(0, result$lower, result$upper)) + c(-.12,.12)
    plot(NA, xlim = limits, ylim = c(.5,6.5), yaxt = "n", xlab = "Log2 fold change", ylab = "", bty = "l")
    axis(2, at = y, labels = c("Paired", "Unpaired", paste("Omit", 1:4)), tick = FALSE, cex.axis = .9)
    abline(v = 0, lty = 2, col = "#8295A6")
    colors <- c("#132D49", "#818A96", pal)
    segments(result$lower, y, result$upper, y, col = colors, lwd = 2.6)
    points(result$log2FC, y, pch = 21, col = "white", bg = colors, cex = 1.5)
    title("Sensitivity to design", line = 2.2, adj = 0, col.main = "#112D48")
    mtext("Pointwise 95% intervals, one donor omitted per refit", 3, line = .7, adj = 0, cex = .86)
  }, finally = dev.off())
  writeLines(c(paste("airway", packageVersion("airway")), capture.output(sessionInfo())),
             file.path(out, "session.txt"))
  print(summary)
  print(result, digits = 4, row.names = FALSE)
  message("PASS -> ", out)
})
