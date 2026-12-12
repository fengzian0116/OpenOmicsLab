# Start at the repository root / 在仓库根目录运行。
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
local({
  source("01-bulk/papers/common.R", local = TRUE, encoding = "UTF-8")
  job <- start_case(2)
  # Barente et al. (2026), doi:10.1038/s41467-026-78443-7
  # Probe pair, not gene, is the analysis unit. / 一对探针为分析单位，同一基因可有多对探针。
  a <- job$read(1, "SD1", skip = 1)
  b <- job$read(2, "SD2", skip = 1)
  ref <- job$read(3, "SD3", skip = 1, na = c("", "NA"))
  key <- function(d) paste(d[["Olink ID"]], d[["SomaSeq ID"]], sep = ":")
  stopifnot(!anyNA(a[c("Olink ID","SomaSeq ID","Study")]), !anyDuplicated(key(ref)),
            setequal(key(a), key(ref)), all(abs(a[["Probe Pair Correlation"]]) <= 1))
  dat <- data.frame(pair = key(a), study = a$Study, rho = a[["Probe Pair Correlation"]])
  # Four platform combinations from one cohort. / 同一队列贡献四种平台组合。
  dat$cohort <- sub("^Kirsher .*", "Kirsher", dat$study)
  # Fig. 1A counts distinct comparisons per pair. SD3 summarizes all supplied observations.
  # 图 1A 对每对探针计算不同研究比较的数量。复核附表 3 的中位数时保留所有观测。
  n_comparisons <- table(unique(dat[c("pair", "study")])$pair)
  n_cohorts <- table(unique(dat[c("pair", "cohort")])$pair)
  by_pair <- split(dat$rho, dat$pair)
  med <- vapply(by_pair, median, numeric(1))
  scatter <- vapply(by_pair, sd, numeric(1))
  j <- match(names(med), key(ref))
  ref_sd <- as.numeric(ref[["SD of Probe Pair Correlation"]][j])
  stopifnot(all(n_cohorts[names(med)] == ref[["Number of Cohorts"]][j]),
            max(abs(med - ref[["Median Probe Pair Correlation"]][j])) < 1e-10,
            all(is.na(scatter) == is.na(ref_sd)), max(abs(scatter - ref_sd), na.rm = TRUE) < 1e-10)
  # A sensitivity analysis: collapse repeated records before pooling.
  # 敏感性检查：先将相同探针对与研究的多行压缩为一条。
  reduced <- aggregate(rho ~ pair + study, dat, median)
  alt <- tapply(reduced$rho, reduced$pair, median)
  cutoff <- seq(.1,.9,by=.1)
  sensitivity <- data.frame(cutoff,
    all_rows = vapply(cutoff, function(t) sum(med > t), integer(1)),
    one_per_study = vapply(cutoff, function(t) sum(alt > t), integer(1)))
  write.csv(sensitivity, job$out("cutoffs.csv"), row.names = FALSE)
  # Supplementary Fig. 2C: paired difference for each probe, then study median.
  # 先按每对探针算标准化前后之差，再按研究取中位数。
  changes <- b[["Correlation Coefficient (normalized)"]] - b[["Correlation Coefficient (prenormalized)"]]
  stopifnot(max(abs(changes - b[["Correlation Coefficient (difference)"]])) < 1e-10)
  shift <- tapply(changes, b$Study, median)
  write.csv(data.frame(study = names(shift), median_change = as.vector(shift)),
            job$out("normalization.csv"), row.names = FALSE)

  # Keep known secondary discrepancies visible. Never tune thresholds to force agreement.
  # 对次要差异单独记录，禁止为凑数修改阈值。
  eligible <- n_cohorts[names(med)] >= 5
  reliable <- as.logical(eligible) & med > .6
  observed <- c(sum(reliable & scatter < .1), sum(reliable & scatter < .2))
  report <- data.frame(SD_below = c(.1, .2), article = c(431L,757L), observed,
                       matches_article = observed == c(431L, 757L))
  write.csv(report, job$out("discrepancies.csv"), row.names = FALSE)
  print(report)
  if (!all(report$matches_article)) message("Secondary counts differ. Read discrepancies.csv.")
  stopifnot(all(observed == c(449L,773L)), nrow(dat)-nrow(reduced) == 6L)
  pdf(job$out("agreement.pdf"), width = 10, height = 5)
  tryCatch({
    par(mfrow = c(1,2), mar = c(5,4,3,1))
    hist(med, breaks = 35, col = "#176a75", border = "white", xlab = "Median Spearman correlation",
         main = "Probe pairs", ylab = "Count")
    abline(v = c(.3,.6), col = "#9D420D", lty = 2, lwd = 2)
    plot(cutoff, sensitivity$all_rows, type = "b", pch = 19, col = "#176a75",
         xlab = "Strict lower cutoff", ylab = "Retained pairs", main = "Threshold sensitivity")
  }, finally = dev.off())
  verify(job, c(comparisons = length(unique(dat$study)), cohorts = length(unique(dat$cohort)),
                measured_in_12_plus = sum(n_comparisons >= 12), median = median(med),
                rho_above_03 = sum(med > .3), rho_above_04 = sum(med > .4),
                rho_above_06 = sum(med > .6), five_cohorts = sum(eligible),
                median_sd = median(scatter[eligible]), min_change = min(shift), max_change = max(shift)),
         c(comparisons = 14, cohorts = 11, measured_in_12_plus = 1654, median = .27,
           rho_above_03 = 1588, rho_above_04 = 1394, rho_above_06 = 945, five_cohorts = 2703,
           median_sd = .11, min_change = -.0627, max_change = -.0338),
         c(0,0,0,.005,0,0,0,0,.005,.00005,.00005))
  if ("--strict" %in% commandArgs(TRUE) && !all(report$matches_article))
    stop("Secondary counts disagree with text / 次要指标与正文不符")
})
