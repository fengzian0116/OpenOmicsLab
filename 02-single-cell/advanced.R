# Independent base R lesson. Run from the repo root / 独立的基础 R 练习，从仓库根目录运行。
# Rscript --vanilla 02-single-cell/advanced.R
local({
  out <- file.path("results", "advanced", "02-single-cell")
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save_table <- function(x, name) write.csv(x, file.path(out, name), row.names = FALSE)
  set.seed(2201)
  # Change one setting at a time / 每次只改一个参数。
  B <- 1000L          # independent experiments per setting / 每种情景的独立实验次数
  cells <- 1200L      # across BOTH groups / 两组细胞总数
  donor_sd <- 0.65    # between people / 人际标准差
  cell_sd <- 1        # residual variation within a donor / 同一供者内细胞差异
  shift <- 0.60       # known difference in mean score / 已知的平均得分差
  n_per_arm <- c(4L, 20L)
  alpha <- 0.05
  stopifnot(B >= 100, B == as.integer(B), all(n_per_arm >= 2),
            length(n_per_arm) == 2, n_per_arm[2] > n_per_arm[1],
            all(cells %% (2 * n_per_arm) == 0), cells > 0, donor_sd > 0,
            cell_sd > 0, shift > 0, alpha > 0, alpha < 1)

  # Continuous score of one preselected feature, not counts / 一个预先选定的连续得分，不是 UMI。
  # Each column is one independent donor / 一列是一位独立供者的全部细胞。
  simulate_scores <- function(n, m, tau, delta) {
    effect <- rnorm(2 * n, sd = tau) + rep(c(0, delta), each = n)
    sweep(matrix(rnorm(m * 2 * n, sd = cell_sd), nrow = m), 2, effect, "+")
  }

  # Two-sided t test under the equal variance model used by the simulator.
  # 本例两组方差相等，使用双侧等方差 t 检验。平衡设计中两种算法的点估计相同。
  test_scores <- function(x, by_donor) {
    score <- if (by_donor) colMeans(x) else as.vector(x)
    half <- length(score) / 2
    t.test(score[half + seq_len(half)], score[seq_len(half)], var.equal = TRUE,
           conf.level = 1 - alpha)
  }
  check_design <- function(d) {
    stopifnot(all(c("cell", "donor", "group", "score") %in% names(d)), !anyNA(d),
              !anyDuplicated(d$cell), all(nzchar(d$donor)), all(is.finite(d$score)))
    mapping <- unique(d[c("donor", "group")])
    if (anyDuplicated(mapping$donor)) stop("Repeated donor requires a paired design")
    if (!setequal(mapping$group, c("control", "case")) ||
        any(table(mapping$group) < 2)) stop("Insufficient independent replication")
    invisible(TRUE)
  }

  # Worked example chosen in advance, before inspecting p-values.
  # 先固定演示样本，再查看 P 值，不按结果挑选样本。
  n <- n_per_arm[1]
  m <- cells / (2 * n)
  x <- simulate_scores(n, m, donor_sd, 0)
  example <- data.frame(cell = seq_len(cells), donor = rep(sprintf("D%02d", 1:(2*n)), each = m),
                        group = rep(c("control", "case"), each = cells/2), score = as.vector(x))
  check_design(example)
  means <- aggregate(score ~ donor + group, example, mean)
  save_table(example, "cells.csv")
  save_table(means, "donors.csv")
  compare <- do.call(rbind, lapply(c(FALSE, TRUE), function(by_donor) {
    fit <- test_scores(x, by_donor)
    data.frame(unit = if (by_donor) "donor" else "cell_naive", df = unname(fit$parameter),
               difference = unname(fit$estimate[1] - fit$estimate[2]), se = fit$stderr,
               lower = fit$conf.int[1], upper = fit$conf.int[2], p = fit$p.value)
  }))
  stopifnot(abs(diff(compare$difference)) < 1e-10)
  save_table(compare, "worked-test.csv")

  # Repeat complete experiments. Every run redraws both people and cells.
  # 每次完整重做实验，重新抽取供者和细胞，避免在同一批人上反复抽样。
  run_design <- function(n, tau, delta, label) {
    m <- cells / (2 * n)
    rho <- tau^2 / (tau^2 + cell_sd^2)
    trial <- replicate(B, {
      x <- simulate_scores(n, m, tau, delta)
      naive <- test_scores(x, FALSE)
      valid <- test_scores(x, TRUE)
      c(cell_naive = naive$p.value, donor = valid$p.value,
        difference = unname(valid$estimate[1] - valid$estimate[2]))
    })
    p <- data.frame(scenario = label, trial = seq_len(B), t(trial))
    rates <- colMeans(p[c("cell_naive", "donor")] < alpha)
    summary <- data.frame(scenario = label, n_per_group = n, cells_per_donor = m,
                          true_shift = delta, donor_sd = tau, cell_sd = cell_sd,
                          ICC = rho, design_effect = 1 + (m - 1) * rho,
                          method = names(rates), rejection_rate = unname(rates),
                          MCSE = sqrt(unname(rates) * (1 - unname(rates)) / B))
    list(p = p, summary = summary)
  }
  settings <- list(run_design(n_per_arm[1], 0, 0, "independent_null"),
                   run_design(n_per_arm[1], donor_sd, 0, "few_null"),
                   run_design(n_per_arm[2], donor_sd, 0, "many_null"),
                   run_design(n_per_arm[1], donor_sd, shift, "few_signal"),
                   run_design(n_per_arm[2], donor_sd, shift, "many_signal"))
  trials <- do.call(rbind, lapply(settings, "[[", "p"))
  rates <- do.call(rbind, lapply(settings, "[[", "summary"))
  save_table(rates, "rates.csv")
  save_table(trials, "trials.csv")
  stopifnot(nrow(trials) == 5 * B, all(is.finite(trials$difference)),
            all(rates$rejection_rate >= 0 & rates$rejection_rate <= 1))
  # A deliberately broken donor map, duplicated barcode and single-donor arm must fail.
  # 三种输入必须报错。跨组供者、重复细胞编号，以及每组只有一位供者。
  broken <- example
  broken$group[1] <- "case"
  cases <- list(cross_group = broken, duplicate_cell = rbind(example, example[1, ]),
                single_donor = example[example$donor %in% unique(example$donor)[c(1, n+1)], ])
  messages <- vapply(cases, function(d) tryCatch({ check_design(d); "MISSED" },
                                                error = conditionMessage), character(1))
  stopifnot(!any(messages == "MISSED"))
  save_table(data.frame(problem = names(messages), reason = messages), "rejected-inputs.csv")

  draw <- function() {
    pdf(file.path(out, "replication.pdf"), width = 11, height = 5)
    on.exit(dev.off())
    par(mfrow = c(1, 2), mar = c(5, 4.5, 3, 1))
    palette <- c("#206965", "#B35028")
    idx <- match(example$donor, unique(example$donor))
    plot(idx + rep(seq(-0.23, .23, length.out = m), 2*n), example$score, pch = 16, cex = .4,
         col = adjustcolor(palette[1 + (idx > n)], alpha.f = 0.36),
         xlab = "Donor index", ylab = "Synthetic score", main = "One null experiment",
         ylim = extendrange(example$score, f = c(.02, .26)))
    abline(v = n + .5, col = "grey55", lty = 2)
    points(seq_len(2*n), colMeans(x), pch = 23, bg = "white", cex = 1.3)
    legend("topright", c("Control", "Case", "Donor mean"), col = c(palette, "black"),
           pch = c(16, 16, 23), cex = .8, bty = "n", horiz = TRUE)
    tab <- matrix(rates$rejection_rate, nrow = 2)
    bp <- barplot(tab, beside = TRUE, names.arg = c("Independent", "Fewer", "More", "Fewer", "More"),
                  col = c("#A8A8A8", "#206965"), border = NA, ylim = c(0, 1.18),
                  cex.names = .82, ylab = "Proportion rejected", main = "Same total cell count")
    segments(bp[1, 1] - .5, alpha, bp[2, 3] + .5, alpha, col = "#B35028", lty = 2, lwd = 1.8)
    abline(v = mean(c(bp[2, 3], bp[1, 4])), col = "grey60", lty = 3)
    mtext("Null", 1, line = 2.6, at = mean(bp[, 1:3]), font = 2)
    mtext("Signal", 1, line = 2.6, at = mean(bp[, 4:5]), font = 2)
    legend("topleft", c("Cell, naive", "Donor"), fill = c("#A8A8A8", "#206965"),
           border = NA, horiz = TRUE, bty = "n", cex = .8)
  }
  draw()
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  print(rates[c("scenario", "method", "rejection_rate", "MCSE")], row.names = FALSE)
  message("OK: ", out)
})
