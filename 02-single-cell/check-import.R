# Local integration test using invented 10X-style MEX files / 用模拟 10X 文件做完整测试。
local({
  source("02-single-cell/analyze.R", local = TRUE, encoding = "UTF-8")
  source("02-single-cell/01-input.R", local = TRUE, encoding = "UTF-8")
  root <- tempfile("mex-", tmpdir = out)
  dir.create(root)
  sheet <- design
  sheet$capture <- paste0("lib", seq_len(nrow(sheet)))
  sheet$path <- file.path(root, sheet$capture)
  # Larger captures for stable within-library estimation / 每个通道追加独立模拟计数。
  labels <- data.frame()
  for (i in seq_len(nrow(sheet))) {
    folder <- sheet$path[i]
    dir.create(folder)
    ix <- meta$donor == sheet$donor[i]
    means <- mu[, rep(which(ix), 4)]
    generated <- matrix(rnbinom(length(means), mu = means, size = 3), nrow = nrow(means))
    mixed <- sample(ncol(generated), 24)
    generated[, mixed] <- generated[, mixed] + generated[, sample(ncol(generated), 24)]
    barcodes <- paste0("SIM", seq_len(ncol(generated)), "-1")
    Matrix::writeMM(Matrix::Matrix(generated, sparse = TRUE), file.path(folder, "matrix.mtx"))
    writeLines(paste(genes, genes, sep = "\t"), file.path(folder, "genes.tsv"))
    writeLines(barcodes, file.path(folder, "barcodes.tsv"))
    labels <- rbind(labels, data.frame(cell = paste(sheet$capture[i], barcodes, sep = ":"),
                                       label = rep(truth[ix], 4)))
  }
  manifest <- file.path(root, "samples.csv")
  write.csv(sheet, manifest, row.names = FALSE)
  out_map <- map_captures(manifest, file.path(root, "map"), min_umi = 190,
                          min_genes = 140, max_mt = 5, dbr = 0.04, dbr_sd = 0, pcs = 10)
  template <- read.csv(file.path(out_map, "labels-template.csv"))
  stopifnot(inherits(try(compare_donors(out_map, file.path(out_map, "labels-template.csv"),
                                        "A", "control", "case"), silent = TRUE), "try-error"))
  reviewed <- file.path(root, "reviewed.csv")
  write.csv(labels[labels$cell %in% template$cell, ], reviewed, row.names = FALSE)
  de <- compare_donors(out_map, reviewed, "A", "control", "case")
  stopifnot(sum(startsWith(rownames(de), "Shift") & de$logFC > 0 & de$FDR < 0.05) >= 6)
  message("MEX import and donor comparison OK: ", root)
})
