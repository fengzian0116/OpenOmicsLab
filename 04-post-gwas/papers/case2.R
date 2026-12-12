# Fragoso-Bargas et al. 10.1038/s41467-026-79465-x, Fig. 5.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("04-post-gwas/papers/common.R", local = TRUE, encoding = "UTF-8")
  io <- paper_input(2)
  # 独立扩展：从每个 SNP 的估计出发，复核研究间效应方向。无需凭行号配对。
  # Independent extension. Match variant-level estimates across studies by ID.
  discovery <- io$sheet("S_5", 2)
  effects <- io$sheet("S_6", 2)
  ref <- discovery[match(effects$SNP, discovery$SNP), ]
  stopifnot(nrow(discovery) == 179, nrow(effects) == 173, !anyDuplicated(effects$SNP),
            !anyDuplicated(discovery$SNP), identical(ref$SNP, effects$SNP),
            all(ref$Chromosome == effects$Chromosome), all(ref$Position == effects$Position),
            all(ref[["Effect allele"]] == effects[["Effect allele"]]),
            all(ref[["Other allele"]] == effects[["Other allele"]]),
            max(abs(as.numeric(ref$Beta) - effects$Effect_MoBa)) < 1e-9,
            all(ref$Cluster == effects$Cluster))
  io$save(data.frame(missing_from_S6 = setdiff(discovery$SNP, effects$SNP)), "unmatched")
  allele_pair <- paste0(effects[["Effect allele"]], effects[["Other allele"]])
  palindromic <- allele_pair %in% c("AT", "TA", "CG", "GC")
  # S_6 只给出共用编码，无法从此表独立恢复原研究的链方向。
  # S_6 provides a common coding. Original strand calls cannot be verified here.
  both <- function(which_rows, label) {
    x <- effects[which_rows, ]
    stopifnot(nrow(x) > 0, all(x$Effect_MoBa != 0), all(x$Effect_10y_UKB != 0),
              all(x$Effect_adult_UKB != 0))
    same_10 <- x$Effect_MoBa * x$Effect_10y_UKB > 0
    same_adult <- x$Effect_MoBa * x$Effect_adult_UKB > 0
    data.frame(subset = label, total = nrow(x), age10_same = sum(same_10),
               adult_same = sum(same_adult), age10_fraction = mean(same_10),
               adult_fraction = mean(same_adult))
  }
  compare <- rbind(both(rep(TRUE, nrow(effects)), "all"), both(!palindromic, "nonpalindromic"),
                   do.call(rbind, lapply(unique(effects$Cluster), function(g) both(effects$Cluster == g, g))))
  drop_chr <- do.call(rbind, lapply(sort(unique(effects$Chromosome)), function(j) {
    both(effects$Chromosome != j, paste0("omit_chr", j))
  }))
  stopifnot(compare$age10_same[1] == 164, compare$adult_same[1] == 166, nrow(drop_chr) == 22)
  io$save(compare, "direction-check")
  io$save(drop_chr, "omit-chromosome")
  # A. 遗传相关的点估计和逐项区间 / Genetic correlations and pointwise intervals.
  rg <- io$sheet("S_22", 2)
  stopifnot(nrow(rg) == 55, all(table(rg[["Reference GWAS"]]) == 11),
            !anyDuplicated(rg[c("Reference GWAS", "Correlated GWAS")]),
            all(is.finite(rg$rg)), all(rg$se > 0))
  critical <- qnorm(.975)
  rg$lower <- rg$rg - critical * rg$se
  rg$upper <- rg$rg + critical * rg$se
  rg$p_calc <- normal_p(rg$rg, rg$se)
  # 四舍五入导致少量差异 / The published rg and SE values are rounded.
  stopifnot(max(abs(rg$rg / rg$se - rg$z)) < .005, max(abs(rg$p_calc - rg$p)) < .001)
  io$save(rg[c("Reference GWAS", "Correlated GWAS", "rg", "lower", "upper", "p_calc")],
          "correlations")

  # B/C. 识别配对模型，不能把成人身高项当成四次独立验证。
  # Identify each child-adult model. Adult terms from different pairs are distinct coefficients.
  uni <- io$sheet("S_23", 2)
  multi <- io$sheet("S_24", 2)
  stopifnot(identical(names(uni)[1:3], c("Exposure", "N SNPs", "Outocme")),
            identical(names(multi)[1:3], c("Exposures", "N SNPs", "Outcome")),
            nrow(uni) == 45, nrow(multi) == 72)
  names(uni)[1:3] <- names(multi)[1:3] <- c("term", "instruments", "outcome")
  # 两行代表同一个模型。先检查顺序、结局和工具数 / Check paired rows before indexing.
  first <- seq(1, nrow(multi), by = 2)
  adult <- "Adult height (UKB)"
  multi$Method <- sub("^MVMR *", "", multi$Method)
  stopifnot(all(multi$term[first] != adult), all(multi$term[first + 1] == adult),
            all(multi$Method[first] == multi$Method[first + 1]),
            all(multi$outcome[first] == multi$outcome[first + 1]))
  # 原表中一组加权中位数结果的工具数不一致，保留原值并单独记录。
  # Preserve the single sensitivity pair with discordant reported instrument counts.
  mismatch <- first[multi$instruments[first] != multi$instruments[first + 1]]
  stopifnot(length(mismatch) == 1L, mismatch == 65, multi$Method[mismatch] == "WMED",
            all(multi$instruments[c(65, 66)] == c(1656, 1761)))
  io$save(multi[c(mismatch, mismatch + 1), ], "discordant-instrument-counts")
  multi$model <- "MVMR"
  multi$pair <- rep(multi$term[first], each = 2)
  uni$model <- "UVMR"
  uni$pair <- uni$term
  d <- rbind(uni, multi)
  stopifnot(!anyDuplicated(d[c("model", "pair", "term", "outcome", "Method")]),
            setequal(d$Method, c("IVW", "EGGER", "WMED")))
  d$p_calc <- normal_p(d$Beta, d$SE)
  stopifnot(max(abs(d$p_calc - d$Pvalue)) < 1e-12)
  d$lo_beta <- d$Beta - critical * d$SE
  d$hi_beta <- d$Beta + critical * d$SE
  # 保存图示的指数尺度。只有二元结局使用优势比解释。
  # Retain the exponential scale for comparison. Only the binary outcome uses odds ratios.
  d$exp_beta <- exp(d$Beta)
  d$exp_low <- exp(d$lo_beta)
  d$exp_high <- exp(d$hi_beta)
  d$scale <- ifelse(d$outcome == "Type 2 diabetes", "odds_ratio", "exp_beta")
  io$save(d, "mr-all")
  primary <- d[d$Method == "IVW", ]
  io$save(primary, "ivw")
  t2d <- subset(primary, outcome == "Type 2 diabetes" & model == "MVMR" & term != adult)
  order_age <- c("Length at birth", "Height at 1 year", "Height at 7 years",
                 "Comparative body size at age 10 (UKB)", adult)
  stopifnot(identical(t2d$term, order_age[1:4]))
  io$save(t2d[c("term", "instruments", "exp_beta", "exp_low", "exp_high", "p_calc")],
          "t2d-adjusted")

  # 每个区间单独覆盖 95%，没有跨检验校正 / Intervals are pointwise, without multiplicity adjustment.
  forest <- function(estimate, lo, hi, labels, title, xlab, null, ink) {
    y <- rev(seq_along(labels))
    plot(estimate, y, xlim = range(lo, hi, null), ylim = c(.5, length(y) + .5),
         pch = 16, col = ink, yaxt = "n", ylab = "", xlab = xlab, main = title)
    abline(v = null, lty = 2, col = "#607484")
    segments(lo, y, hi, y, col = ink, lwd = 1.7)
    axis(2, y, labels = labels, las = 1, tick = FALSE, cex.axis = .8)
  }
  pdf(file.path(io$out, "effect-intervals.pdf"), width = 10, height = 7.5)
  tryCatch({
    par(mar = c(4, 13, 4, 1))
    for (ref in unique(rg[["Reference GWAS"]])) {
      z <- rg[rg[["Reference GWAS"]] == ref, ]
      forest(z$rg, z$lower, z$upper, z[["Correlated GWAS"]], ref,
             "Genetic correlation and 95% interval", 0, "#236880")
    }
    par(mar = c(4, 16, 4, 1))
    label <- c("Birth", "Age 1", "Age 7", "Age 10 proxy", "Adult")
    for (o in unique(primary$outcome)) {
      z <- primary[primary$outcome == o, ]
      time <- label[match(z$pair, order_age)]
      group <- ifelse(z$model == "UVMR", "Single", ifelse(z$term == adult, "Adult term", "Child term"))
      names_y <- paste(time, group, sep = " / ")
      ink <- c("Single" = "#236880", "Child term" = "#975124", "Adult term" = "#52675B")[group]
      if (o == "Type 2 diabetes") {
        forest(z$exp_beta, z$exp_low, z$exp_high, names_y, o, "Odds ratio and 95% interval", 1, ink)
      } else {
        forest(z$Beta, z$lo_beta, z$hi_beta, names_y, o, "Beta and 95% interval", 0, ink)
      }
    }
  }, finally = dev.off())
  target <- c(correlations = 55, single_IVW = 15, paired_IVW = 24, birth_OR = .8549,
              age1_OR = 1.0217, age7_OR = 1.0973, age10_proxy_OR = 1.4180)
  actual <- c(nrow(rg), sum(primary$model == "UVMR"), sum(primary$model == "MVMR"), t2d$exp_beta)
  check_case(io, setNames(actual, names(target)), target, tol = c(rep(0, 3), rep(.00005, 4)))
})
