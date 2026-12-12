# Madduri et al., 2026. https://doi.org/10.1038/s41467-026-77651-5
# Fig. 2a, recompute AUC from ROC coordinates only / 从 ROC 点重算图 2a 的曲线下面积。
local({
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
    previous <- Sys.getlocale("LC_CTYPE")
    Sys.setlocale("LC_CTYPE", "English_United States.utf8")
    on.exit(Sys.setlocale("LC_CTYPE", previous))
  }
  source("02-single-cell/papers/common.R", encoding = "UTF-8", local = TRUE)
  out <- start_case("case2", "readxl")
  path <- fetch_input(
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77651-5/MediaObjects/41467_2026_77651_MOESM29_ESM.xlsx",
    "a8207d653d8827c57b2b396cfe748891c2efe3ee37833368de9a06e35ab32999", out)
  # Read only this sheet, which contains curve coordinates and aggregate performance.
  # 仅读取汇总曲线页，不读取任何个体信息表。
  x <- as.data.frame(readxl::read_excel(path, sheet = "Fig2a",
    col_types = c(rep("text", 3), rep("numeric", 8))))
  stopifnot(nrow(x) == 44065, all(c("curve", "cell_type", "model_config", "split",
            "FPR", "TPR", "split_AUC", "mean_AUC", "sd_AUC") %in% names(x)))
  individual <- x[x$curve == "individual_split", ]
  published <- unique(x[x$curve == "mean_across_splits",
                        c("cell_type", "model_config", "mean_AUC", "sd_AUC")])
  stopifnot(nrow(published) == 24, !anyNA(published), !anyNA(individual$split))

  # Consecutive trapezoids have width delta FPR and mean height TPR.
  # 相邻点组成梯形。底为假阳性率的增量，高取两个真阳性率的平均数。
  integrate_roc <- function(fpr, tpr) {
    stopifnot(length(fpr) == length(tpr), length(fpr) >= 2, all(is.finite(c(fpr, tpr))),
              all(diff(fpr) >= 0), all(diff(tpr) >= 0),
              fpr[1] == 0, tpr[1] == 0, tail(fpr, 1) == 1, tail(tpr, 1) == 1)
    sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2)
  }
  stopifnot(integrate_roc(c(0, 1), c(0, 1)) == .5,
            inherits(try(integrate_roc(c(0, .6, .4, 1), c(0, .5, .8, 1)), silent = TRUE),
                     "try-error"))
  id <- with(individual, interaction(cell_type, model_config, split, drop = TRUE))
  runs <- do.call(rbind, lapply(split(individual, id), function(curve) {
    stopifnot(length(unique(curve$split_AUC)) == 1L)
    data.frame(cell_type = curve$cell_type[1], model_config = curve$model_config[1],
               split = curve$split[1], points = nrow(curve),
               auc = integrate_roc(curve$FPR, curve$TPR), expected = curve$split_AUC[1])
  }))
  # One split gets one vote. Averaging the original rows weights denser curves more.
  # 每次划分权重相同。直接按坐标行平均会给点数更多的曲线更高权重。
  stopifnot(nrow(runs) == 120, all(table(runs$cell_type, runs$model_config) == 5))
  id2 <- with(runs, interaction(cell_type, model_config, drop = TRUE))
  summary <- do.call(rbind, lapply(split(runs, id2), function(s) {
    center <- mean(s$auc)
    data.frame(cell_type = s$cell_type[1], model_config = s$model_config[1],
               mean = center, sd_population = sqrt(mean((s$auc - center)^2)),
               sd_sample = sd(s$auc))
  }))
  compare <- merge(summary, published, by = c("cell_type", "model_config"))
  stopifnot(nrow(compare) == 24)
  save_csv(runs, "auc-splits.csv")
  save_csv(compare, "auc-summary.csv")
  focus <- compare[compare$model_config == "APOE + Genes", ]
  focus <- focus[order(focus$mean), ]
  print(focus[c("cell_type", "mean", "sd_population")], row.names = FALSE)
  draw_auc <- function() {
    pdf(file.path(out, "auc.pdf"), width = 9, height = 5)
    on.exit(dev.off())
    par(mar = c(4, 14, 3, 1))
    plot(NA, xlim = c(0, 1), ylim = c(.5, nrow(focus)+.5), yaxt = "n", ylab = "",
         xlab = "ROC area per split", main = "APOE + Genes   /   five splits per cell type")
    abline(v = .5, lty = 2, col = "grey60")
    axis(2, seq_len(nrow(focus)), focus$cell_type, las = 2, cex.axis = .8)
    for (i in seq_len(nrow(focus))) {
      z <- runs[runs$model_config == "APOE + Genes" & runs$cell_type == focus$cell_type[i], ]
      points(z$auc, i + seq(-.14, .14, length.out = nrow(z)), col = "#17706E", pch = 16)
    }
    points(focus$mean, seq_len(nrow(focus)), pch = 23, bg = "#E5A745", cex = 1.3)
    legend("topleft", c("Split", "Mean"), pch = c(16, 23), col = c("#17706E", "black"),
           pt.bg = c(NA, "#E5A745"), bty = "n")
  }
  draw_auc()
  finish_case(rbind(
    check_values(c("paper_low_mean", "paper_high_mean", "paper_low_SD", "paper_high_SD"),
                 c(.620, .695, .072, .052), c(focus$mean[c(1, 6)], focus$sd_population[c(1, 6)]),
                 0.0005),
    check_values(c("max_split_error", "max_mean_error", "max_population_SD_error"), rep(0,3),
                 c(max(abs(runs$auc - runs$expected)), max(abs(compare$mean - compare$mean_AUC)),
                   max(abs(compare$sd_population - compare$sd_AUC))), 1e-10)
  ))
})
