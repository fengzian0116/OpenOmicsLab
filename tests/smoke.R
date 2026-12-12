# Base R only. Check public files, not users' data or downloaded third-party code.
# 仅测试项目文件与模拟数据，不扫描个人数据或已下载的第三方代码。
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
local({
  stopifnot(file.exists("OpenOmicsLab.Rproj"))
  folders <- c("docs", "handoff", "tests", "R", "01-bulk", "02-single-cell", "03-spatial", "04-post-gwas")
  files <- c(list.files(pattern = "\\.(R|md)$"),
             list.files(folders, recursive = TRUE, full.names = TRUE, pattern = "\\.(R|md)$"))
  scripts <- grep("\\.R$", files, value = TRUE)
  for (f in scripts) parse(f, encoding = "UTF-8")
  md <- grep("\\.md$", files, value = TRUE)
  for (f in md) {
    x <- readLines(f, warn = FALSE, encoding = "UTF-8")
    if (any(grepl("\uFFFD", x, fixed = TRUE))) stop("Replacement character in ", f)
    fences <- grepl("^```", x)
    if (sum(fences) %% 2 != 0) stop("Unclosed code in ", f)
    openings <- which(fences)[seq_len(sum(fences)) %% 2L == 1L]
    for (i in openings) {
      if (trimws(x[i]) == "```r") {
        end <- min(which(fences & seq_along(x) > i))
        tryCatch(parse(text = x[(i + 1):(end - 1)]),
                 error = function(e) stop(f, " line ", i, ": ", conditionMessage(e)))
      }
    }
    urls <- unlist(regmatches(x, gregexpr("\\]\\([^)]+\\)", x)))
    urls <- sub("^\\]\\((.*)\\)$", "\\1", urls)
    links <- sub("#.*", "", urls[!grepl("^(https?:|mailto:|#)", urls)])
    paths <- file.path(dirname(f), links)
    if (any(!file.exists(paths))) stop(f, " broken link: ", paste(paths[!file.exists(paths)], collapse = ", "))
  }
  source("lab.R", local = TRUE, encoding = "UTF-8")
  observed <- lab("check", "all", TRUE)
  known <- read.csv("docs/tested-packages.csv")
  stopifnot(setequal(observed$package, known$package),
            inherits(try(lab("run", 9), silent = TRUE), "try-error"))
  source("start.R", local = TRUE, encoding = "UTF-8")
  tab <- read.csv("results/start/effects.csv")
  stopifnot(nrow(tab) == 6, identical(tab$feature[tab$selected], c("Feature_A", "Feature_B")),
            abs(tab$log2FC[1] - 1.046) < 0.002, all(tab$lower < tab$upper),
            file.size("results/start/effects.png") > 1000)
  source("04-post-gwas/external/prepare.R", local = TRUE, encoding = "UTF-8")
  score <- read.delim("results/04-post-gwas/external/expected.tsv")
  stopifnot(nrow(score) == 3, abs(score$Z[1] - 8.406) < .002)
  message("PASS: ", length(scripts), " scripts, ", length(md), " guides, first plot and simulated locus.")
})
