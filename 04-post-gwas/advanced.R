# Run from the repository root. This entire experiment uses synthetic data.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("04-post-gwas/region-functions.R", local = TRUE, encoding = "UTF-8")
  if (!requireNamespace("coloc", quietly = TRUE)) stop("Install coloc / 请安装 coloc")
  # 先只改 small_n 或 near_gap / Start by changing small_n or near_gap.
  small_n <- 500L
  near_gap <- 1L
  n <- 4000L
  repetitions <- 10000L
  seed <- 406
  stopifnot(small_n >= 100, small_n < n, small_n == floor(small_n),
            near_gap >= 1, near_gap <= 8, near_gap == floor(near_gap),
            repetitions >= 1000, repetitions == floor(repetitions))
  out <- "results/advanced/04-post-gwas"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_csv <- function(d, file) write.csv(d, file.path(out, file), row.names = FALSE)

  # 两个完全独立的队列。坐标和 SNP 名称虚构，变异由相关的二倍体剂量模拟。
  # Independent cohorts with correlated diploid dosages and fictional IDs.
  set.seed(seed)
  p <- 42
  lead <- 14L
  gamma <- .32
  theta <- .50
  environment_sd <- sqrt(1 - gamma^2)
  residual_sd <- sqrt(1 - theta^2)
  gx <- fake_dosage(2600, p, copy = .975)
  gy <- fake_dosage(n, p, copy = .975)
  # 模拟器每条单倍型的等位基因频率为 .34 / Generator allele frequency per haplotype.
  unit <- function(g) (g - 2 * .34) / sqrt(2 * .34 * .66)
  x <- gamma * unit(gx[, lead]) + environment_sd * rnorm(nrow(gx))
  u <- rnorm(n)
  noise <- rnorm(n)
  dose <- unit(gy[, lead])
  exposure_y <- gamma * dose + environment_sd * u

  # 两个结构模型能产生相同观测。固定 X 并干预它时，只有第一个 Y 会改变。
  # Two models agree observationally. Only the first responds to intervening on X.
  mediated <- function(X) theta * X + residual_sd * noise
  pleiotropic <- function(G, U) theta * gamma * G + theta * environment_sd * U + residual_sd * noise
  y_path <- mediated(exposure_y)
  y_direct <- pleiotropic(dose, u)
  stopifnot(max(abs(y_path - y_direct)) < 1e-12)
  common_error <- theta * environment_sd * u + residual_sd * noise
  scenarios <- list(
    mediated = y_path,
    pleiotropic = y_direct,
    linked_near = theta * gamma * unit(gy[, lead + near_gap]) + common_error,
    linked_far = theta * gamma * unit(gy[, lead + 9L]) + common_error,
    null = noise
  )
  truth <- data.frame(scenario = names(scenarios),
                      y_snp = c("v14", "v14", colnames(gy)[lead + near_gap], "v23", NA),
                      causal_X_to_Y = c(theta, 0, 0, 0, 0),
                      y_change_if_X_plus_one = c(mean(mediated(exposure_y + 1) - y_path),
                                                  0, 0, 0, 0))
  save_csv(truth, "answer-key.csv")

  # 等价于逐列 lm(y ~ g)，保留每个效应等位基因的尺度。
  # Marginal regressions with intercept, on the original per-allele scale.
  summarize_gwas <- function(g, value) {
    stopifnot(nrow(g) == length(value), nrow(g) > 2, all(is.finite(g)),
              all(is.finite(value)), !anyDuplicated(colnames(g)), sd(value) > 0)
    centered <- scale(g, center = TRUE, scale = FALSE)
    yy <- value - mean(value)
    xx <- colSums(centered^2)
    if (any(xx <= 0)) stop("Monomorphic variant / 单态变异")
    beta <- as.numeric(crossprod(centered, yy)) / xx
    se <- sqrt((sum(yy^2) - xx * beta^2) / (nrow(g) - 2) / xx)
    stopifnot(all(is.finite(se)), all(se > 0))
    data.frame(snp = colnames(g), position = seq_len(ncol(g)) * 1000, ea = "A", oa = "C",
               beta, se, n = nrow(g), row.names = NULL)
  }
  d1 <- summarize_gwas(gx, x)
  ref <- coef(summary(lm(x ~ gx[, lead])))[2, 1:2]
  stopifnot(abs(d1$beta[lead] - ref[1]) < 1e-10, abs(d1$se[lead] - ref[2]) < 1e-10)
  save_csv(d1, "exposure.csv")

  # 已知误差相关 rho，反演标准正态检验。只有有界区间才给出上下界。
  # Invert the normal test with known error correlation. Report endpoints only if bounded.
  ratio_set <- function(bx, by, sx, sy, rho = 0) {
    stopifnot(all(is.finite(c(bx, by, sx, sy, rho))), sx > 0, sy > 0, abs(rho) < 1)
    crit <- qnorm(.975)^2
    A <- bx^2 - crit * sx^2
    B <- -2 * (bx * by - crit * rho * sx * sy)
    C <- by^2 - crit * sy^2
    disc <- B^2 - 4 * A * C
    type <- if (A > 0) "bounded" else if (A == 0) "boundary" else if (disc > 0) "two_rays" else "all_real"
    limits <- if (type == "bounded") (-B + c(-1, 1) * sqrt(disc)) / (2 * A) else c(NA, NA)
    data.frame(wald = if (bx == 0) NA_real_ else by / bx, type,
               lower = limits[1], upper = limits[2])
  }
  # 基因型方差和残差方差按构造使性状总体标准差为 1。
  # Population trait SD is one by construction, consistent with as_coloc().
  priors <- c(1e-5, 1e-6, 1e-7)
  warnings_seen <- character()
  region_posts <- function(d2, label) {
    # 只记录低信号时包的最小 P 值提示，其余警告照常显示。
    # Retain weak-signal diagnostics in a log and let unrelated warnings surface.
    withCallingHandlers({
      rows <- lapply(priors, function(prior) {
        invisible(capture.output(post <- compare_region(d1, d2, prior)))
        post
      })
      do.call(rbind, rows)
    }, warning = function(w) {
      if (grepl("minimum p value|minimum p-value", conditionMessage(w), ignore.case = TRUE)) {
        warnings_seen <<- c(warnings_seen, paste(label, conditionMessage(w)))
        invokeRestart("muffleWarning")
      }
    })
  }
  outputs <- list()
  for (size in c(n, small_n)) {
    rows <- seq_len(size)
    gen <- gy[rows, , drop = FALSE]
    for (scenario in names(scenarios)) {
      label <- paste(scenario, size, sep = "-")
      d2 <- summarize_gwas(gen, scenarios[[scenario]][rows])
      save_csv(d2, paste0(label, ".csv"))
      # 工具位点在看数据之前固定，规避此例中的结果导向选择。
      # Use a prespecified instrument regardless of the observed associations.
      cs <- ratio_set(d1$beta[lead], d2$beta[lead], d1$se[lead], d2$se[lead])
      g2 <- match(truth$y_snp[truth$scenario == scenario], colnames(gen))
      ld_r <- if (is.na(g2)) NA_real_ else cor(gen[, lead], gen[, g2])
      summary <- data.frame(scenario, n_y = size, ld_r, z_x = d1$beta[lead] / d1$se[lead],
                            z_y = d2$beta[lead] / d2$se[lead], cs)
      post <- region_posts(d2, label)
      outputs[[label]] <- data.frame(summary[rep(1, nrow(post)), ], post, row.names = NULL)
    }
  }
  joint <- do.call(rbind, outputs)
  save_csv(joint, "evidence.csv")
  main <- subset(joint, n_y == n & p12 == 1e-5)
  save_csv(main, "start-here.csv")
  writeLines(unique(warnings_seen), file.path(out, "weak-signal-log.txt"))

  # 第二个实验使用汇总统计量的正态近似，不涉及先按显著性筛选。
  # Separate experiment under a normal summary-statistic model, without selection.
  set.seed(seed + 1)
  sim <- function(name, strength, rho, truth, direct) {
    sx <- sy <- .02
    ex <- rnorm(repetitions)
    ey <- rho * ex + sqrt(1 - rho^2) * rnorm(repetitions)
    bx <- strength + sx * ex
    by <- truth * strength + direct + sy * ey
    # 区间包含真值等价于在真值处未拒绝 / Coverage by test inversion.
    hit <- function(assumed_rho, ignore_x = FALSE) {
      variance <- if (ignore_x) sy^2 else sy^2 + truth^2 * sx^2 - 2 * truth * assumed_rho * sx * sy
      mean(abs(by - truth * bx) <= qnorm(.975) * sqrt(variance))
    }
    covered <- hit(rho)
    data.frame(case = name, strength, rho, truth, direct, repetitions,
               first_order = hit(0, TRUE), assumed_independent = hit(0),
               known_rho = covered, mc_se = sqrt(covered * (1 - covered) / repetitions),
               unbounded = mean(bx^2 <= qnorm(.975)^2 * sx^2))
  }
  coverage <- rbind(sim("strong", .16, 0, .8, 0), sim("weak", .02, 0, .8, 0),
                    sim("positive_error_corr", .16, .6, .8, 0),
                    sim("negative_error_corr", .16, -.6, .8, 0),
                    sim("invalid_direct_path", .16, 0, 0, .08))
  save_csv(coverage, "coverage.csv")
  save_csv(data.frame(seed, small_n, n, near_gap, repetitions, gamma, theta), "parameters.csv")

  # 自动核对：等价模型、概率总和、无效输入与置信集。
  # Verify equivalent models, probability sums, invalid inputs and confidence sets.
  fails <- function(expr) inherits(try(force(expr), silent = TRUE), "try-error")
  same_cols <- c("wald", "lower", "upper", paste0("H", 0:4))
  equal_worlds <- function(d) as.matrix(d[d$scenario == "mediated", same_cols]) -
    as.matrix(d[d$scenario == "pleiotropic", same_cols])
  stopifnot(nrow(joint) == 30, max(abs(equal_worlds(joint))) < 1e-8,
            max(abs(rowSums(joint[paste0("H", 0:4)]) - 1)) < 1e-6,
            ratio_set(0, .1, .01, .01)$type == "two_rays",
            ratio_set(0, 0, .01, .01)$type == "all_real",
            fails(ratio_set(.3, .2, 0, .02)), fails(ratio_set(.3, .2, .02, .02, 1)),
            fails(summarize_gwas(matrix(1, nrow = 10, ncol = 2), 1:10)),
            fails(compare_region(d1, d1[p:1, ], 1e-5)),
            max(abs(coverage$known_rho[1:4] - .95)) < 6 * sqrt(.95 * .05 / repetitions),
            coverage$known_rho[5] < .1, coverage$unbounded[2] > .5)
  # 一个图里并排看工具估计和区域证据 / Read the ratio and regional evidence together.
  pdf(file.path(out, "evidence.pdf"), width = 11, height = 6)
  tryCatch({
    par(mfrow = c(1, 2), mar = c(4, 8, 4, 1), las = 1)
    ii <- rev(seq_len(nrow(main)))
    ink <- c("#15715D", "#6B5299", "#A34B1E", "#A34B1E", "#546273")
    plot(main$wald, ii, xlim = range(main$lower, main$upper, 0), ylim = c(.5, 5.5),
         pch = 16, col = ink, cex = 1.25, xlab = "Wald ratio", ylab = "", yaxt = "n",
         main = "One instrument, Fieller 95% sets")
    segments(main$lower, ii, main$upper, ii, lwd = 2, col = ink)
    axis(2, at = ii, labels = main$scenario, tick = FALSE)
    abline(v = 0, lty = 2)
    pal <- c("#C9D1D9", "#7F94AA", "#DCC4A0", "#C77545", "#15715D")
    par(mar = c(4, 1, 4, 1))
    plot(NA, xlim = c(0, 1), ylim = c(.5, 5.5), xlab = "Posterior probability",
         ylab = "", yaxt = "n", main = "Whole region, p12 = 1e-5")
    left <- rep(0, nrow(main))
    for (h in 0:4) {
      right <- left + main[[paste0("H", h)]]
      rect(left, ii - .25, right, ii + .25, col = pal[h + 1], border = NA)
      left <- right
    }
    legend("top", legend = paste0("H", 0:4), fill = pal, horiz = TRUE, bty = "n", cex = .85)

    # 第二页用固定刻度比较不同样本量和先验下的 H4。
    # Page two puts H4 on one fixed scale across sizes and priors.
    par(mfrow = c(1, 1), mar = c(4, 10, 5, 2))
    mat <- matrix(joint$H4, ncol = length(priors), byrow = TRUE)
    nr <- nrow(mat)
    plot(NA, xlim = c(.5, 3.5), ylim = c(.5, nr + .5), xaxs = "i", yaxs = "i",
         xlab = "Shared prior per variant (p12)", ylab = "", axes = FALSE,
         main = "Posterior support for a shared signal (H4)")
    mtext("Read across to change the prior. Compare the two blocks to change the outcome sample.",
          side = 3, line = .5, cex = .9)
    axis(1, at = 1:3, labels = format(priors, scientific = TRUE), tick = FALSE)
    keys <- joint[seq(1, nrow(joint), by = length(priors)), ]
    axis(2, at = nr:1, labels = paste(keys$scenario, keys$n_y), tick = FALSE)
    blues <- colorRampPalette(c("#F0F6FA", "#114F72"))(101)
    for (i in seq_len(nr)) {
      y <- nr + 1 - i
      value <- mat[i, ]
      rect(1:3 - .5, y - .5, 1:3 + .5, y + .5, col = blues[1 + round(100 * value)],
           border = "white", lwd = 2)
      text(1:3, y, sprintf("%.3f", value), col = ifelse(value > .55, "white", "#163250"))
    }
    abline(h = 5.5, col = "#163250", lwd = 2)
  }, finally = dev.off())
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  print(main[c("scenario", "ld_r", "wald", "lower", "upper", "H1", "H3", "H4")],
        row.names = FALSE, digits = 3)
  print(coverage, row.names = FALSE, digits = 3)
  message("Advanced 04 checks passed / 进阶检查通过 -> ", out)
})
