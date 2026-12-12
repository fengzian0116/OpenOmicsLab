# Start at the repository root / 在仓库根目录运行。
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
local({
  source("01-bulk/papers/common.R", local = TRUE, encoding = "UTF-8")
  job <- start_case(3)
  # Lou et al. (2026), doi:10.1038/s41467-026-78387-y
  # Use only aggregate feature tests for the discovery contrast (Supplementary data 5).
  # 只读发现队列的汇总检验，工作表名称保留原文件拼写。
  met <- job$read(5, "PMDvsNC_Metbolites")
  rna <- job$read(5, "PMDvsNC_Gene")
  pro <- job$read(5, "PMDvsNC_Protein")
  stopifnot(all(met$fc > 0), max(abs(log2(met$fc) - met$logFC)) < 1e-10)
  cutoff <- log2(1.5)
  audit <- function(assay, id, raw, supplied, effect, published, extra = rep(TRUE, length(id))) {
    stopifnot(!anyDuplicated(id), !anyNA(id), all(is.finite(raw)), all(is.finite(effect)),
              all(raw >= 0 & raw <= 1), !anyNA(extra))
    # Preserve eligibility. A missing adjusted P is never zero.
    # 仅对具有已报告校正值的行独立重算 BH，缺失值不能以零代替。
    eligible <- is.finite(supplied)
    q <- rep(NA_real_, length(raw))
    q[eligible] <- p.adjust(raw[eligible], method = "BH")
    error <- max(abs(q[eligible] - supplied[eligible]))
    stopifnot(error < 1e-10)
    significant <- eligible & q < .05
    pass <- significant & abs(effect) > cutoff & extra
    # Cross-check direct labels only after computing calls from numbers.
    # 先从数字生成分类，再与作者的文字标签交叉核对。
    up <- pass & effect > 0
    down <- pass & effect < 0
    stopifnot(all(up == (published %in% "Up")), all(down == (published %in% "Down")))
    pooled <- p.adjust(raw, method = "BH")
    data.frame(assay, rows = length(id), eligible = sum(eligible), max_BH_error = error,
               BH_below_05 = sum(significant), above_effect = sum(significant & abs(effect) > cutoff),
               up = sum(up), down = sum(down), hits = sum(pass),
               stricter_2fold = sum(significant & abs(effect) > 1 & extra),
               BH_over_all_rows = sum(pooled < .05 & abs(effect) > cutoff & extra))
  }
  counts <- rbind(
    audit("Metabolites", met$Metabolites, met$p, met$padjust, met$logFC, met$Class, met$VIP > 1),
    audit("RNA", rna$Gene, rna$pvalue, rna$padj, rna$log2FoldChange, rna$sig_fc1.5),
    audit("Proteins", pro$Accession, pro$P_value, pro$P_value_adjust,
          pro[["log2(foldchange)"]], pro$Class))
  write.csv(counts, job$out("thresholds.csv"), row.names = FALSE)
  stopifnot(all(counts$eligible == c(898L, 19872L, 821L)), all(counts$up == c(52L,49L,0L)),
            all(counts$down == c(9L,85L,0L)))
  pdf(job$out("thresholds.pdf"), width = 9, height = 5)
  tryCatch({
    bars <- rbind(counts$down, counts$up)
    bp <- barplot(bars, names.arg = counts$assay, border = NA, ylim = c(0,160),
                  col = c("#275780", "#BC572A"), main = "Discovery contrast | thresholded features",
                  ylab = "Feature count")
    text(bp, counts$hits + 6, labels = counts$hits, font = 2)
    legend("topright", c("Lower", "Higher"), fill = c("#275780","#BC572A"), bty = "n")
  }, finally = dev.off())
  verify(job, setNames(counts$hits, counts$assay), c(Metabolites = 61, RNA = 134, Proteins = 0))
})
