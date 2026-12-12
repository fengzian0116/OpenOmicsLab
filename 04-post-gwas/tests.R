# 从 run.R 执行或在完成四课后单独执行 / Run via run.R or after all four lessons.
source("04-post-gwas/mr-functions.R", local = TRUE, encoding = "UTF-8")
source("04-post-gwas/region-functions.R", local = TRUE, encoding = "UTF-8")
failed_as_expected <- function(expr) {
  inherits(try(force(expr), silent = TRUE), "try-error")
}
read_out <- function(...) read.csv(file.path("results/04-post-gwas", ...))

x <- read_out("mr", "exposure.csv")
y <- read_out("mr", "outcome.csv")
a <- align_iv(x, y)
small <- x[1:3, ]
small$beta <- c(.20, .10, .01)
toy <- diag(3)
dimnames(toy) <- list(small$id, small$id)
toy[2, 1] <- toy[1, 2] <- -.8
stopifnot(identical(select_iv(small, toy)$audit$reason, c("selected", "LD", "p")))
stopifnot(nrow(a$keep) == 14,
          setequal(a$audit$id[a$audit$status == "flipped"], c("IV3", "IV7")),
          all(c("missing", "coordinate", "palindrome", "alleles", "frequency", "weak") %in%
                a$audit$status),
          abs(a$keep$by[3] + y$beta[match("IV3", y$id)]) < 1e-10,
          max(abs(a$keep$fx - a$keep$fy)) < 1e-10,
          failed_as_expected(align_iv(rbind(x, x[1, ]), y)),
          failed_as_expected(align_iv(x, transform(y, se = 0))),
          failed_as_expected(align_iv(x, transform(y, build = "another"))))

# 手算 IVW 斜率，验证读入方向与权重 / Cross-check slope with the weighted formula.
manual <- with(a$keep, sum(bx * by / sy^2) / sum(bx^2 / sy^2))
iv <- read_out("mr", "ivw.csv")
stopifnot(abs(iv$estimate - manual) < 1e-8, nrow(read_out("mr", "leave-one-out.csv")) == 14)
panel <- read_out("pwmr", "proteome.csv")
stopifnot(nrow(panel) == 8, panel$method[5] == "Wald", panel$k[8] == 0, is.na(panel$p_BH[8]),
          abs(panel$p_Bonf[1] - min(1, panel$p[1] * 8)) < 1e-10)
s1 <- read_out("sem", "small-fit.csv")
s2 <- read_out("sem", "large-fit.csv")
stopifnot(s1$df == 2, s1$SRMR < s2$SRMR)

v <- read_out("region", "variants.csv")
ld <- as.matrix(read.csv("results/04-post-gwas/region/signed-LD.csv",
                         row.names = 1, check.names = FALSE))
summary_cs <- read_out("region", "sets.csv")
diag_s <- read_out("region", "diagnostic.csv")
post <- read_out("region", "coloc.csv")
coding <- v[c("snp", "ea", "oa")]
coding[2, c("ea", "oa")] <- list("C", "A")
mixed <- ld
mixed[2, ] <- -mixed[2, ]
mixed[, 2] <- -mixed[, 2]
stopifnot(isTRUE(all.equal(orient_ld(v, mixed, coding), ld)))
stopifnot(all(v$pip >= 0 & v$pip <= 1), any(summary_cs$snp == "v16"),
          failed_as_expected(fit_region(v, ld[nrow(ld):1, ])),
          failed_as_expected(fit_region(v, ld * 2)),
          failed_as_expected(compare_region(v, v[72:1, ], 1e-5)),
          diag_s$s[2] > diag_s$s[1], nrow(post) == 6,
          max(abs(rowSums(post[paste0("H", 0:4)]) - 1)) < 1e-6,
          post$H4[1] > post$H4[2])
message("04-post-gwas: checks passed / 检查通过")
