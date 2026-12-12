# Optional online installation. Keep downloads in an ignored, local R library.
# 可选联网安装。包放在本机的忽略目录，不上传数据。
local({
  stopifnot(file.exists("01-bulk/paired-study.R"))
  lib <- "local/study-library"
  dir.create(lib, recursive = TRUE, showWarnings = FALSE)
  lib <- normalizePath(lib)
  .libPaths(c(lib, .libPaths()))
  old <- options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 600)
  on.exit(options(old))
  pkgs <- c("limma", "edgeR", "SummarizedExperiment", "airway")
  need <- setdiff(pkgs, rownames(installed.packages()))
  if (length(need)) {
    if (!requireNamespace("BiocManager", quietly = TRUE))
      install.packages("BiocManager", lib = lib)
    BiocManager::install(need, lib = lib, ask = FALSE, update = FALSE)
  }
  stopifnot(all(pkgs %in% rownames(installed.packages(noCache = TRUE))))
  print(vapply(pkgs, function(p) as.character(packageVersion(p)), character(1)))
})
