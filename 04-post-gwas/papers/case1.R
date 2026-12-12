# Lyu et al. 10.1038/s41467-026-79302-1. Run from the repository root.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("04-post-gwas/papers/common.R", local = TRUE, encoding = "UTF-8")
  io <- paper_input(1)
  # 在作者列出的显著关联中重建两阶段判断。分母取自论文的完整检验族。
  # Reclassify listed hits using published family sizes, never the number of exported rows.
  twas <- io$sheet("SD9")
  eu <- twas[["P (Meta EUR)"]]
  meta <- twas[["P (Meta EUR+EAS)"]]
  eur_hit <- !is.na(eu) & eu < .05 / 15307
  additional <- !eur_hit & meta < .05 / 16447
  stopifnot(nrow(twas) == 755, all(eur_hit | additional),
            all(ifelse(eur_hit, "EUR_sig", "EUR_EAS_sig") == twas$Meta_Tag))
  gid <- twas[["Gene ID"]]
  stopifnot(!anyNA(gid))
  genes_eur <- unique(gid[eur_hit])
  genes_extra <- setdiff(unique(gid[additional]), genes_eur)
  io$save(data.frame(family = c("EUR", "EUR+EAS additional"), tests = c(15307, 16447),
                     hits = c(sum(eur_hit), sum(additional)),
                     new_unique = c(length(genes_eur), length(genes_extra))), "twas")
  # 检查转录组整体模型的 FOCUS 列，按符号去重，与 ID 统计分开。
  # The bulk FOCUS worksheet supplies names only. Count these separately from IDs.
  focus <- io$sheet("SD10")
  high_pip <- focus[["Gene Name"]][focus$PIP > .5]
  stopifnot(!anyNA(high_pip), all(focus$PIP >= 0 & focus$PIP <= 1))

  # SD23 是整合后的候选表。只复核其中注释和后续支持，不能重建整项发现过程。
  # SD23 is the published integrated list. Audit annotations and follow-up support.
  base <- io$sheet("SD23")
  candidates <- unique(base[["Gene ID"]])
  unseen <- unique(base[["Gene ID"]][base[["Reported resources"]] == "Not reported"])
  smr <- io$sheet("SD24")
  p <- normal_p(smr$b_SMR, smr$se_SMR)
  stopifnot(max(abs(p - smr$p_SMR)) < 2e-7,
            all((p < smr$bonferroni_cutoff) == (smr$p_SMR < smr$bonferroni_cutoff)))
  a <- unique(smr[["Gene ID"]][p < smr$bonferroni_cutoff])
  coloc <- io$sheet("SD25")
  probabilities <- as.matrix(coloc[paste0("PP.H", 0:4, ".abf")])
  stopifnot(all(probabilities >= 0 & probabilities <= 1),
            max(abs(rowSums(probabilities) - 1)) < 1e-8)
  b <- unique(coloc[["Gene ID"]][coloc$PP.H4.abf > .8])
  stopifnot(all(c(a, b) %in% candidates), !anyNA(candidates))
  membership <- data.frame(id = candidates, SMR = candidates %in% a, H4 = candidates %in% b)
  io$save(membership, "membership")
  count <- c(SMR_only = length(setdiff(a, b)), both = length(intersect(a, b)),
             H4_only = length(setdiff(b, a)), neither = length(setdiff(candidates, union(a, b))))
  io$save(data.frame(category = names(count), genes = count), "overlap")

  # 额外练习只在已发表的阳性行中收紧门槛 / Tighten cutoffs only among listed positive rows.
  sensitivity <- do.call(rbind, lapply(c(.8, .9, .95, .99), function(t) {
    ids <- unique(coloc[["Gene ID"]][coloc$PP.H4.abf > t])
    data.frame(cutoff = t, coloc_genes = length(ids), any_support = length(union(a, ids)))
  }))
  io$save(sensitivity, "thresholds")
  pdf(file.path(io$out, "evidence.pdf"), width = 8, height = 4.6)
  tryCatch({
    par(mar = c(4, 7, 3, 1), las = 1)
    y <- barplot(rev(count), horiz = TRUE, xlim = c(0, 245), border = NA,
                 col = c("#99ABB6", "#996021", "#705295", "#176E68"),
                 xlab = "Distinct candidate gene IDs", main = "How do two lines of evidence overlap?")
    text(rev(count), y, labels = rev(count), pos = 4)
  }, finally = dev.off())
  observed <- c(EUR = length(genes_eur), additional = length(genes_extra), TWAS = unique_n(gid),
                bulk_FOCUS = unique_n(high_pip), candidates = length(candidates), unreported = length(unseen),
                SMR = length(a), extra_H4 = length(setdiff(b, a)), any_support = length(union(a, b)))
  expected <- c(EUR = 376, additional = 29, TWAS = 405, bulk_FOCUS = 141, candidates = 441,
                unreported = 324, SMR = 283, extra_H4 = 8, any_support = 291)
  check_case(io, observed, expected)
})
