# Francis et al. 10.1038/s41467-026-79691-3. Independent blood SMR and TWAS overlap analysis.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("04-post-gwas/papers/common.R", local = TRUE, encoding = "UTF-8")
  io <- paper_input(3)
  d <- io$sheet("S37.SMR Blood")
  stopifnot(nrow(d) == 6970, !anyDuplicated(d$probeID),
            is.numeric(d$p_HEIDI), all(is.finite(d$b_eQTL)), all(d$b_eQTL != 0),
            all(d$se_GWAS > 0), all(d$se_eQTL > 0))
  # 不依赖作者 b_SMR 列，重新计算比值和含分母误差的 delta 法标准误。
  # Recompute the ratio with denominator uncertainty under independent sampling errors.
  b <- d$b_GWAS / d$b_eQTL
  se <- sqrt((d$se_GWAS / d$b_eQTL)^2 + (b * d$se_eQTL / d$b_eQTL)^2)
  p <- normal_p(b, se)
  adj <- p.adjust(p, "BH")
  error <- c(beta = max(abs(b - d$b_SMR)), se = max(abs(se - d$se_SMR)),
             p = max(abs(p - d$p_SMR)), fdr = max(abs(adj - d$FDR)))
  # 原表数值已经舍入 / Inputs in the workbook are rounded.
  tol <- c(6e-6, 6e-7, 2e-7, 1e-6)
  io$save(data.frame(metric = names(error), max_abs_error = error, tolerance = tol), "rounding")
  stopifnot(all(error <= tol), all((adj < .05) == (d$FDR < .05)))
  # HEIDI 值直接来自补充表。无检验结果的行不能当作通过。
  # Use supplied HEIDI results. Missing values do not pass.
  allowed <- !is.na(d$p_HEIDI) & d$p_HEIDI >= .05
  keep <- adj < .05 & allowed
  stopifnot(!anyDuplicated(d$Gene[keep]), !anyNA(d$Gene[keep]))
  evidence <- data.frame(gene = d$Gene, id = d$probeID, b, se, p, adj, heidi = d$p_HEIDI, keep)
  io$save(evidence, "smr-recomputed")
  fate <- c(FDR_not_passed = sum(adj >= .05), HEIDI_unavailable = sum(adj < .05 & is.na(d$p_HEIDI)),
            HEIDI_below_cutoff = sum(adj < .05 & !allowed & !is.na(d$p_HEIDI)),
            eligible = sum(keep))
  io$save(data.frame(stage = names(fate), count = fate), "flow")

  # 三张表均使用全分析 Bonferroni 列，先取并集，再求交集。
  # Apply the study-wide Bonferroni field and union three lists before intersecting.
  tissues <- list(blood = io$sheet("S34.TWAS Blood STARNET"),
                  brain = io$sheet("S35.TWAS Brain DLPFC"), meta = io$sheet("S36.ACAT MA"))
  hits <- lapply(tissues, function(z) {
    stopifnot(all(is.finite(z$Bonferroni_all)))
    z[z$Bonferroni_all < .05, , drop = FALSE]
  })
  identifiers <- function(t) {
    id <- if ("Feature" %in% names(t)) t$Feature else t$Gene
    sub("[.][0-9]+$", "", id)
  }
  symbols <- function(t) if ("Feature_name" %in% names(t)) t$Feature_name else t$Gene_name
  all_ids <- unique(unlist(lapply(hits, identifiers), use.names = FALSE))
  all_names <- unique(unlist(lapply(hits, symbols), use.names = FALSE))
  by_name <- keep & d$Gene %in% all_names
  by_id <- keep & d$probeID %in% all_ids
  stopifnot(all(by_name == (d$IN_TWAS == 1)))
  compare <- data.frame(id = d$probeID, gene = d$Gene, by_name, by_id)
  io$save(compare[keep, ], "matching")
  io$save(compare[by_id != by_name, ], "discordant")
  blood <- sum(keep & d$Gene %in% symbols(hits$blood))

  # 额外敏感性检查采用不同 HEIDI 下限 / Sensitivity to the HEIDI lower bound.
  sensitivity <- do.call(rbind, lapply(c(.01, .05, .1), function(cut) {
    accepted <- adj < .05 & !is.na(d$p_HEIDI) & d$p_HEIDI >= cut
    data.frame(HEIDI_min = cut, accepted = sum(accepted),
               blood_TWAS = sum(accepted & d$Gene %in% symbols(hits$blood)),
               any_TWAS = sum(accepted & d$Gene %in% all_names))
  }))
  io$save(sensitivity, "thresholds")
  pdf(file.path(io$out, "smr-audit.pdf"), width = 10, height = 5)
  tryCatch({
    par(mfrow = c(1, 2), mar = c(4, 4, 3, 1))
    plot(d$b_SMR, b, pch = 16, cex = .4, col = "#21647B99", xlab = "Reported SMR estimate",
         ylab = "Recomputed ratio", main = "All blood probes")
    abline(0, 1, lty = 2, col = "#964917")
    counts <- c(sum(adj < .05), sum(keep), sum(by_name), sum(by_id))
    positions <- barplot(counts, border = NA, names.arg = c("FDR", "+ HEIDI", "Name", "ID"),
                         ylim = c(0, 540), col = c("#738C9F", "#236880", "#197162", "#975124"),
                         main = "Filtering and two matching rules", ylab = "Probes")
    text(positions, counts, labels = counts, pos = 3)
    mtext("Last two bars start from the same HEIDI-filtered probes", 1, line = 2.5, cex = .68)
  }, finally = dev.off())
  observed <- c(blood_TWAS = nrow(hits$blood), brain_TWAS = nrow(hits$brain), ACAT = nrow(hits$meta),
                SMR_HEIDI = sum(keep), blood_overlap = blood, combined_overlap = sum(by_name))
  expected <- c(blood_TWAS = 117, brain_TWAS = 191, ACAT = 683, SMR_HEIDI = 234,
                blood_overlap = 23, combined_overlap = 51)
  check_case(io, observed, expected)
})
