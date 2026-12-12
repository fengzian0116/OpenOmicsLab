# Standalone, base R only. / 独立运行，仅用 R 自带功能。
# Run from repo root / 仓库根目录运行: Rscript --vanilla 01-bulk/advanced.R
path <- function(name) file.path("results", "advanced", "01-bulk", name)
dir.create(dirname(path("summary.csv")), showWarnings = FALSE, recursive = TRUE)
save_csv <- function(x, name) write.csv(x, path(name), row.names = FALSE)

# Change one setting at a time. / 每次只改一个参数。
p <- 1800L          # Candidate features / 候选特征总数
k <- 24L            # Prespecified panel size / 预先规定保留特征数
effect <- 0.85      # Shift for cases, first 8 features / 前八个特征的组间均值差
site_shift <- 1.1   # Instrument offset in all samples at site C / C 中心所有样本的仪器偏移
n_boot <- 1000L     # External stratified bootstrap / 外部分层自助抽样次数
n_null <- 30L       # Paired null experiments / 成对重复的无信号试验
stopifnot(p >= 8, k >= 1, k <= p, k == as.integer(k), n_boot >= 100, n_null >= 2,
          all(is.finite(c(effect, site_shift))))

# Simulated log intensities. One row per independent person.
# 模拟对数强度。每行代表一个独立个体。
cohort <- function(site, seed, n_case, n_control, delta, offset = 0) {
  set.seed(seed)
  y <- sample(rep(c(1L, 0L), c(n_case, n_control)))
  n <- length(y)
  x <- matrix(rnorm(n * p), nrow = n,
              dimnames = list(sprintf("%s-%03d", site, seq_len(n)), sprintf("F%04d", seq_len(p))))
  x[, 1:8] <- x[, 1:8] + delta * y + offset
  list(x = x, y = y)
}
check_matrix <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) stop("nonfinite_or_invalid")
  for (ids in list(rownames(x), colnames(x))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("invalid_ids")
  }
}
check_labels <- function(y, n) {
  if (length(y) != n || !all(y %in% 0:1) || length(unique(y)) != 2) stop("need_both_classes")
}

# Standardized difference in means. / 用训练样本的标准化均值差排列特征。
choose_panel <- function(x, y) {
  mu <- colMeans(x)
  variance <- (colMeans(x^2) - mu^2) * nrow(x) / (nrow(x) - 1)
  keep <- which(variance > 1e-10)
  if (length(keep) < k) stop("too_few_variable_features")
  delta <- colMeans(x[y == 1, , drop = FALSE]) - colMeans(x[y == 0, , drop = FALSE])
  importance <- abs(delta[keep]) / sqrt(variance[keep])
  names(importance)[order(-importance, names(importance))[seq_len(k)]]
}
# A nearest-centroid score in standardized space. Freeze every learned quantity.
# 标准化后比较样本到两组中心的距离。保存训练时确定的全部参数。
freeze <- function(x, y, panel) {
  candidates <- x[, panel, drop = FALSE]
  sigma <- apply(candidates, 2, sd)
  if (any(sigma <= 0)) stop("constant_feature")
  a <- colMeans(candidates[y == 0, , drop = FALSE])
  b <- colMeans(candidates[y == 1, , drop = FALSE])
  list(ids = rownames(x), features = panel, midpoint = (a + b) / 2, scale = sigma,
       weight = (b - a) / sigma, threshold = 0)
}
# No validation labels in the prediction interface. / 预测函数不接收验证集标签。
predict_margin <- function(fit, x) {
  check_matrix(x)
  if (any(rownames(x) %in% fit$ids)) stop("participant_overlap")
  if (!all(fit$features %in% colnames(x))) stop("missing_feature")
  z <- scale(x[, fit$features, drop = FALSE], center = fit$midpoint, scale = fit$scale)
  as.numeric(z %*% fit$weight) - fit$threshold
}
metrics <- function(y, score) {
  check_labels(y, length(score))
  sensitivity <- mean(score[y == 1] >= 0)
  specificity <- mean(score[y == 0] < 0)
  c(sensitivity = sensitivity, specificity = specificity,
    balanced_accuracy = (sensitivity + specificity) / 2)
}

# Same folds and classifier, different access to labels during selection.
# 两条路线只改变筛选特征时能看到的标签，折分与分类器完全一致。
develop <- function(d, seed) {
  x <- d$x
  y <- d$y
  check_matrix(x)
  check_labels(y, nrow(x))
  if (min(table(y)) < 5) stop("too_few_per_class")
  full_panel <- choose_panel(x, y)
  set.seed(seed)
  fold <- integer(length(y))
  for (label in 0:1) {
    idx <- which(y == label)
    fold[idx] <- sample(rep(1:5, length.out = length(idx)))
  }
  leaked <- honest <- numeric(length(y))
  panels <- vector("list", 5)
  for (f in 1:5) {
    train <- fold != f
    tx <- x[train, , drop = FALSE]
    ty <- y[train]
    vx <- x[!train, , drop = FALSE]
    # Deliberately biased negative example, never use to estimate performance.
    # 错误示范：全体开发样本选特征，含该折的验证标签。
    leaked[!train] <- predict_margin(freeze(tx, ty, full_panel), vx)
    panels[[f]] <- choose_panel(tx, ty)
    honest[!train] <- predict_margin(freeze(tx, ty, panels[[f]]), vx)
  }
  cv <- rbind(leaky_cv = metrics(y, leaked), foldwise_cv = metrics(y, honest))
  list(cv = cv, model = freeze(x, y, full_panel), panels = panels,
       predictions = data.frame(id = rownames(x), y, fold, leaked, honest))
}

# Estimate only validation-sample uncertainty conditional on the locked model.
# 固定模型，只估计重新抽取外部验证样本造成的不确定性。
external <- function(model, d, seed) {
  score <- predict_margin(model, d$x)
  estimate <- metrics(d$y, score)
  idx <- split(seq_along(score), d$y)
  set.seed(seed)
  draws <- replicate(n_boot, {
    i <- unlist(lapply(idx, function(g) g[sample.int(length(g), length(g), replace = TRUE)]))
    metrics(d$y[i], score[i])[["balanced_accuracy"]]
  })
  ci <- quantile(draws, c(.025, .975), names = FALSE)
  list(summary = c(estimate, lower95 = ci[1], upper95 = ci[2]),
       predictions = data.frame(id = rownames(d$x), y = d$y, score, predicted = as.integer(score >= 0)))
}

# Train before generating the two external cohorts. / 先锁定模型，再生成两个外部队列。
discovery <- cohort("A", 1701, 60, 60, effect)
fit <- develop(discovery, 1702)
saveRDS(fit$model, path("frozen.rds"))
locked <- readRDS(path("frozen.rds"))
site_b <- cohort("B", 1703, 100, 200, effect)
site_c <- cohort("C", 1704, 100, 200, effect, site_shift)
b <- external(locked, site_b, 1705)
c_site <- external(locked, site_c, 1706)
summary_table <- as.data.frame(rbind(cbind(fit$cv, lower95 = NA_real_, upper95 = NA_real_),
                                     external_B = b$summary, external_C = c_site$summary))
summary_table <- data.frame(evaluation = rownames(summary_table), n = c(120,120,300,300), summary_table)
save_csv(summary_table, "summary.csv")
save_csv(fit$predictions, "discovery_predictions.csv")
save_csv(rbind(b$predictions, c_site$predictions), "external_predictions.csv")
# Endpoint check: when a class has no observed errors, the bootstrap always repeats that.
# 边界检查：若某类样本全部判对，自助法的重抽样无法产生该类错误。
conservative_ci <- function(pred, site) {
  rates <- lapply(1:0, function(label) {
    z <- pred$predicted[pred$y == label] == label
    # Two exact 97.5% intervals give at least 95% simultaneous coverage by Bonferroni.
    # 两个 97.5% 精确区间按 Bonferroni 保证至少 95% 的联合覆盖率。
    bounds <- binom.test(sum(z), length(z), conf.level = .975)$conf.int
    c(correct = sum(z), total = length(z), low = bounds[1], high = bounds[2])
  })
  names(rates) <- c("sensitivity", "specificity")
  ba <- (rates[[1]] + rates[[2]]) / 2
  ba[1:2] <- NA_real_
  data.frame(site, metric = c(names(rates), "balanced_accuracy"),
             rbind(rates[[1]], rates[[2]], ba), row.names = NULL)
}
save_csv(rbind(conservative_ci(b$predictions, "B"), conservative_ci(c_site$predictions, "C")),
         "conservative_intervals.csv")
features <- colnames(discovery$x)
panel <- data.frame(feature = features, planted = seq_len(p) <= 8 & effect != 0,
                    folds_selected = tabulate(match(unlist(fit$panels), features), nbins = p),
                    in_frozen = features %in% locked$features)
save_csv(panel[order(-panel$folds_selected, panel$feature), ], "selection.csv")

# Negative control: no group effect, fresh data and labels each repeat.
# 阴性对照：完全去掉组间效应，每次独立生成新数据和新标签。
null <- do.call(rbind, lapply(seq_len(n_null), function(i) {
  seed <- 5000 + i * 3
  m <- develop(cohort("N", seed, 60, 60, 0), seed + 1)
  test <- cohort("T", seed + 2, 100, 200, 0)
  outside <- metrics(test$y, predict_margin(m$model, test$x))
  data.frame(repeat_id = i, leaky_cv = m$cv[1, 3], foldwise_cv = m$cv[2, 3],
             external = outside[3], row.names = NULL)
}))
save_csv(null, "null_repeats.csv")
# Paired simulation error, not an interval for future individuals or sites.
# 成对模拟的蒙特卡洛误差，不代表未来受试者或新中心的不确定性。
gap <- null$leaky_cv - null$foldwise_cv
save_csv(data.frame(repeats = n_null, mean_gap = mean(gap), mcse = sd(gap) / sqrt(n_null),
                    leaky_higher = sum(gap > 0)), "null_gap.csv")

# Failure tests also check the exact reason. / 反例不仅要失败，错误原因也必须正确。
expect_error <- function(code, expr) {
  actual <- tryCatch({force(expr); "did_not_fail"}, error = conditionMessage)
  if (!identical(actual, code)) stop("Unexpected result for ", code, ": ", actual)
}
overlap <- site_b$x
rownames(overlap)[1] <- locked$ids[1]
expect_error("participant_overlap", predict_margin(locked, overlap))
missing <- site_b$x[, colnames(site_b$x) != locked$features[1], drop = FALSE]
expect_error("missing_feature", predict_margin(locked, missing))
bad <- site_b$x
bad[1, 1] <- NA_real_
expect_error("nonfinite_or_invalid", predict_margin(locked, bad))
expect_error("need_both_classes", metrics(rep(1, 5), 1:5))
stopifnot(isTRUE(all.equal(b$predictions$score, predict_margin(locked, site_b$x[, p:1]))),
          identical(locked, fit$model), nrow(null) == n_null,
          !anyDuplicated(c(locked$ids, b$predictions$id, c_site$predictions$id)),
          all(summary_table$balanced_accuracy >= 0 & summary_table$balanced_accuracy <= 1))

pdf(path("validation.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), mar = c(5, 4, 3, 1))
cols <- c("#bc5231","#207670","#275588","#735090")
boxplot(null[, -1], names = c("Leaky CV", "Foldwise CV", "External"), col = cols[1:3],
        ylab = "Balanced accuracy", main = "No signal | repeated simulations", ylim = c(0, 1))
abline(h = .5, lty = 2)
plot(1:4, summary_table$balanced_accuracy, ylim = c(0, 1), xlim = c(.6, 4.4),
     xaxt = "n", xlab = "", ylab = "Balanced accuracy", main = "One development study",
     pch = 19, col = cols, cex = 1.5)
axis(1, at = 1:4, labels = c("Leaky CV", "Foldwise CV", "Site B", "Site C"), cex.axis = .85)
abline(h = .5, lty = 2)
segments(3:4, summary_table$lower95[3:4], 3:4, summary_table$upper95[3:4], col = cols[3:4], lwd = 2)
mtext("External intervals condition on the frozen model", 1, line = 3, cex = .8)
invisible(dev.off())
save_csv(data.frame(p, k, effect, site_shift, n_boot, n_null), "settings.csv")
writeLines(capture.output(sessionInfo()), path("session.txt"))
print(summary_table, row.names = FALSE, digits = 3)
print(colMeans(null[, -1]))
message("PASS | results/advanced/01-bulk")
