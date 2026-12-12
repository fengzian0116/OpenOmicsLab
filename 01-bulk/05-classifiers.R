source("01-bulk/common.R", encoding = "UTF-8")
# Start with all raw counts, never a DE-selected subset. / 回到原始计数，避免全数据差异筛选泄漏。
s <- read_samples(input("samples.csv"))
m <- read_assay(input("counts.csv"), s)
# Each sample uses its own library size. / 每个样本只使用自身文库大小。
x <- t(log2(1 + sweep(m, 2, colSums(m) / 1e6, "/")))
y <- s$group
if (min(table(y)) < 10L) stop("Use >=10 independent observations per class for this demo / 每类至少十例")
set.seed(32)
hold <- unlist(lapply(split(seq_along(y), y), function(indices) {
  sample(indices, max(2L, floor(length(indices) * .25)))
}), use.names = FALSE)
train <- setdiff(seq_along(y), hold)
# Stratified inner folds. / 只在训练集内做分层交叉验证。
fold <- integer(nrow(x))
for (g in levels(y)) {
  idx <- train[y[train] == g]
  fold[idx] <- sample(rep(1:4, length.out = length(idx)))
}
write_table(data.frame(sample_id = rownames(x), set = ifelse(fold == 0, "test", "train"),
                       inner_fold = fold), "split.csv")

# Fit feature filters and scaling only on the current training rows.
# 每折只用本折训练行估计过滤规则和标准化参数。
prepare <- function(i, j) {
  keep <- colMeans(x[i, , drop = FALSE] > 0) >= .5 & apply(x[i, , drop = FALSE], 2, sd) > 0
  if (sum(keep) < 2) stop("Too few features / 特征太少")
  a <- scale(x[i, keep, drop = FALSE])
  b <- scale(x[j, keep, drop = FALSE], center = attr(a, "scaled:center"),
             scale = attr(a, "scaled:scale"))
  list(a = a, b = b)
}
lambda <- c(.3, .2, .1, .05, .02, .01)
cost <- c(.001, .01, .1, 1)
fit_lasso <- function(z, g, penalties) {
  glmnet::glmnet(z, as.integer(g == "case"), family = "binomial", alpha = 1,
                 lambda = penalties, standardize = FALSE)
}
fit_svm <- function(z, g, C) {
  e1071::svm(x = z, y = g, kernel = "linear", cost = C, scale = FALSE)
}
balanced <- function(pred, truth) {
  mean(c(mean(pred[truth == "case"] == "case"), mean(pred[truth == "control"] == "control")))
}
acc <- matrix(NA_real_, 4, length(lambda) + length(cost))
for (k in 1:4) {
  i <- which(fold > 0 & fold != k)
  j <- which(fold == k)
  z <- prepare(i, j)
  model <- fit_lasso(z$a, y[i], lambda)
  p <- predict(model, z$b, type = "response", s = lambda)
  acc[k, seq_along(lambda)] <- apply(p, 2, function(pr) {
    balanced(ifelse(pr >= .5, "case", "control"), y[j])
  })
  acc[k, length(lambda) + seq_along(cost)] <- vapply(cost, function(C) {
    balanced(predict(fit_svm(z$a, y[i], C), z$b), y[j])
  }, numeric(1))
}
cv <- data.frame(model = rep(c("LASSO", "SVM"), c(length(lambda), length(cost))),
                 value = c(lambda, cost), mean_balanced_accuracy = colMeans(acc))
write_table(cv, "cv.csv")
# Freeze both tuning parameters before a single evaluation on the holdout.
# 固定两个模型的超参数，最后一次性评估独立留出集。
best_lambda <- lambda[which.max(colMeans(acc)[seq_along(lambda)])]
best_cost <- cost[which.max(colMeans(acc)[length(lambda) + seq_along(cost)])]
z <- prepare(train, hold)
lasso <- fit_lasso(z$a, y[train], lambda)
svm <- fit_svm(z$a, y[train], best_cost)
p <- as.numeric(predict(lasso, z$b, s = best_lambda, type = "response"))
pred <- data.frame(sample_id = rownames(z$b), truth = y[hold],
                   LASSO = ifelse(p >= .5, "case", "control"), SVM = predict(svm, z$b))
write_table(pred, "held_out.csv")
metrics <- do.call(rbind, lapply(c("LASSO", "SVM"), function(name) {
  cls <- pred[[name]]
  data.frame(model = name, parameter = if (name == "LASSO") best_lambda else best_cost,
             sensitivity = mean(cls[pred$truth == "case"] == "case"),
             specificity = mean(cls[pred$truth == "control"] == "control"),
             balanced_accuracy = balanced(cls, pred$truth))
}))
write_table(metrics, "metrics.csv")
# Magnitudes of the linear SVM weights have no class sign here. / 仅比较线性 SVM 权重绝对值。
beta <- as.matrix(coef(lasso, s = best_lambda))[-1, 1]
weight <- as.vector(crossprod(svm$coefs, svm$SV))
importance <- data.frame(feature_id = colnames(z$a), lasso_beta = beta,
                         svm_abs_weight = abs(weight))
write_table(importance[order(-importance$svm_abs_weight), ], "features.csv")
print(metrics)
