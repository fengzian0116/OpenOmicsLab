# Synthetic data only / 只生成模拟计数。No sequencing reads or external data.
set.seed(201)
out <- file.path("results", "02-single-cell")
dir.create(out, showWarnings = FALSE, recursive = TRUE)
save_table <- function(x, filename) write.csv(x, file.path(out, filename), row.names = FALSE)
# Three made-up marker panels. The first five markers in each are used for labels.
# 三套虚构标志物，每套前五个用于注释。No clinical interpretation.
panels <- lapply(c(A = "Alpha", B = "Beta", C = "Gamma"), function(tag) paste0(tag, 1:24))
genes <- c(unlist(panels, use.names = FALSE), paste0("Shift", 1:8), paste0("MT-", 1:8),
           paste0("Soup", 1:4), paste0("Other", 1:708))

# Two multiplexed captures, each containing two donors per condition.
# 两个混样捕获通道，每个通道内两组各有两位独立供者。
design <- data.frame(donor = paste0("D", 1:8), capture = rep(c("C1", "C2"), each = 4),
                     condition = rep(c("control", "case"), 4))
meta <- design[rep(1:8, each = 150), ]
meta$cell <- sprintf("%s-%04d", meta$capture, seq_len(nrow(meta)))
truth <- rep(rep(names(panels), each = 50), 8)
baseline <- rgamma(length(genes), shape = 2, rate = 5)
donor_effect <- matrix(rlnorm(length(genes) * 8, sdlog = 0.15), ncol = 8)
mu <- (baseline * donor_effect[, match(meta$donor, design$donor)])
rownames(mu) <- genes
for (label in names(panels)) mu[panels[[label]], truth == label] <- 5
# This synthetic shift is confined to class A. Keep it out of the label definitions.
# 人为信号只出现在 A 类，注释时不用这些基因。
mu[paste0("Shift", 1:8), truth == "A" & meta$condition == "case"] <- 3
mu[grep("^Soup", genes), ] <- 0.015
depth <- rlnorm(nrow(meta), sdlog = 0.22)
mu <- sweep(mu, 2, depth, "*")
x <- matrix(rnbinom(length(mu), mu = mu, size = 3), nrow = nrow(mu),
            dimnames = list(genes, meta$cell))
# Disjoint technical artifacts / 分别模拟低质量、环境污染和双细胞。
idx <- sample(ncol(x), 120)
x[, idx[1:36]] <- rbinom(nrow(x) * 36, x[, idx[1:36]], 0.1)
x[grep("^MT-", genes), idx[37:60]] <- 30L
x[grep("^Soup", genes), idx[61:72]] <- 20L
for (i in idx[73:120]) {
  j <- sample(which(meta$capture == meta$capture[i] & truth != truth[i]), 1)
  x[, i] <- x[, i] + x[, j]
}
raw <- Matrix::Matrix(x, sparse = TRUE)
# RDS preserves sparsity. Write metadata out of order to test barcode alignment.
# 故意打乱元信息的行序，读回时用条形码对齐。
saveRDS(raw, file.path(out, "counts.rds"))
save_table(meta[sample(nrow(meta)), ], "cells.csv")
save_table(data.frame(cell = meta$cell, simulated = truth,
                      mixed = seq_len(ncol(x)) %in% idx[73:120]), "answer-key.csv")

align_cells <- function(raw, meta) {
  stopifnot(all(c("cell", "donor", "capture", "condition") %in% names(meta)),
            !anyNA(meta), all(nzchar(unlist(meta))), !is.null(colnames(raw)),
            !is.null(rownames(raw)), !anyDuplicated(rownames(raw)),
            !anyDuplicated(colnames(raw)), !anyDuplicated(meta$cell),
            setequal(colnames(raw), meta$cell), all(is.finite(raw@x)),
            all(raw@x >= 0), all(raw@x == round(raw@x)))
  meta <- meta[match(colnames(raw), meta$cell), , drop = FALSE]
  rownames(meta) <- meta$cell
  meta
}

raw <- readRDS(file.path(out, "counts.rds"))
meta <- align_cells(raw, read.csv(file.path(out, "cells.csv"), colClasses = "character"))
stopifnot(identical(meta$cell, colnames(raw)))
