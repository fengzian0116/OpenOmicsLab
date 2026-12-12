# R console: source("start.R") from the project root. Requires only base R.
# R 控制台：在项目根目录运行 source("start.R")。无需安装额外包。
local({
  if (!file.exists("start.R") || !dir.exists("01-bulk"))
    stop("Open the OpenOmicsLab folder first. Check getwd().")
  # Try changing 1.25 to 0, then repeat. / 试着把 1.25 改为 0，再运行。
  shift <- 1.25
  alpha <- 0.05
  stopifnot(is.finite(shift), alpha > 0, alpha < 1)
  set.seed(142)
  out <- "results/start"
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  path <- function(name) file.path(out, name)

  # Sixteen different samples. Both groups occur in each batch.
  # 16 个独立样本，每个批次都包含两组。已有 log2 强度，不能当作 RNA 整数计数。
  meta <- data.frame(id = sprintf("S%02d", 1:16),
                     batch = rep(c("B1", "B2"), each = 8),
                     group = rep(c("control", "case"), 8))
  x <- matrix(rnorm(16 * 6, 8, 0.42), 16, 6)
  colnames(x) <- paste0("Feature_", LETTERS[1:6])
  x <- x + 0.55 * (meta$batch == "B2")
  x[, 1] <- x[, 1] + shift * (meta$group == "case")
  x[, 2] <- x[, 2] - 0.95 * (meta$group == "case")
  # Scramble rows on purpose. / 故意打乱顺序，练习通过编号对齐。
  write.csv(meta[sample(16), ], path("samples.csv"), row.names = FALSE)
  write.csv(data.frame(id = meta$id, x), path("log2.csv"), row.names = FALSE)

  s <- read.csv(path("samples.csv"), stringsAsFactors = FALSE)
  d <- read.csv(path("log2.csv"), check.names = FALSE)
  stopifnot(!anyNA(s), !anyNA(d), !anyDuplicated(s$id), !anyDuplicated(d$id),
            setequal(s$id, d$id), all(vapply(d[-1], is.numeric, logical(1))))
  s <- s[match(d$id, s$id), ]
  s$group <- factor(s$group, levels = c("control", "case"))
  stopifnot(identical(d$id, s$id), !anyNA(s$group), all(table(s$group, s$batch) > 0))
  # Positive means higher in cases at the same batch. / 正值表示同批次下 case 更高。
  rows <- lapply(names(d)[-1], function(feature) {
    fit <- lm(d[[feature]] ~ batch + group, data = s)
    effect <- coef(summary(fit))["groupcase", ]
    ci <- confint(fit, "groupcase")
    data.frame(feature, log2FC = unname(effect[1]), lower = ci[1], upper = ci[2],
               p = unname(effect[4]))
  })
  result <- do.call(rbind, rows)
  result$BH <- p.adjust(result$p, method = "BH")
  result$ratio <- 2^result$log2FC
  result$selected <- result$BH < alpha
  write.csv(result, path("effects.csv"), row.names = FALSE)
  print(result, digits = 3, row.names = FALSE)

  # Pointwise 95% confidence intervals. Color uses a separate BH decision.
  # 区间为逐项 95% 置信区间，颜色根据 BH 校正结果决定。
  png(path("effects.png"), width = 1600, height = 760, res = 160)
  tryCatch({
    par(mar = c(4.6, 6.6, 3.3, 2), bg = "#F7FAFC", fg = "#293C54",
        col.axis = "#293C54", col.lab = "#293C54", family = "sans", las = 1)
    y <- rev(seq_len(nrow(result)))
    ink <- ifelse(result$selected, ifelse(result$log2FC > 0, "#00786F", "#A33C0A"), "#64748B")
    xlim <- range(c(-1, 1, result$lower, result$upper)) + c(-.25, .25)
    plot(NA, xlim = xlim, ylim = c(0.55, length(y) + 0.45),
         xlab = "Batch-adjusted log2 difference  (case - control)", ylab = "",
         axes = FALSE, yaxs = "i")
    abline(v = axTicks(1), col = "#DFE7F0")
    abline(v = 0, col = "#75859B", lty = 2)
    axis(1, lwd = 0, line = -0.5)
    axis(2, at = y, labels = gsub("_", " ", result$feature), tick = FALSE)
    segments(result$lower, y, result$upper, y, lwd = 3.2, col = ink)
    points(result$log2FC, y, bg = ink, col = "white", pch = 21, cex = 1.55)
    mtext("Six features across 16 simulated samples", 3, line = 1.65,
          font = 2, adj = 0, col = "#0F2946", cex = 1.19)
    mtext(sprintf("Pointwise 95%% intervals   /   Teal or rust indicates BH < %g", alpha),
          3, line = 0.35, adj = 0, col = "#52637A", cex = 0.88)
  }, finally = dev.off())
  message("OK -> results/start/effects.csv + effects.png")
})
