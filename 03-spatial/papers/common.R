# Work from the project root. 从项目根目录启动，仅下载所选案例。
paper_file <- function(id) {
  stopifnot(file.exists("OpenOmicsLab.Rproj"), id %in% 1:3)
  for (p in c("readxl", "digest")) if (!requireNamespace(p, quietly = TRUE))
    stop("Install first / 请先安装 ", p)
  fn <- c("41467_2026_77518_MOESM8_ESM.xlsx", "41467_2026_78453_MOESM7_ESM.xlsx",
          "41467_2026_78923_MOESM6_ESM.zip")[id]
  pmc <- c("PMC13642933.1", "PMC13740319.1", "PMC13848832.1")[id]
  hash <- c("6a1ddacbd9ade7c4d2c90612225c31679708e362c2840a0ca4e29fd2369878ce",
            "80785435aed472b40ad25218a54093356b4a19601beca84cc66d050c0308fc22",
            "748424933065ed3bb06f3bdedba521a2fd5e457439d9cf336321327e1cf6f7c4")[id]
  out <- file.path("results", "03-papers", paste0("case", id))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  path <- file.path(out, fn)
  url <- paste0("https://pmc-oa-opendata.s3.amazonaws.com/", pmc, "/", fn)
  fetch_verified(url, path, hash)
  writeLines(c(url, hash, capture.output(sessionInfo())), file.path(out, "run.txt"))
  path
}

fetch_verified <- function(url, path, hash) {
  if (!file.exists(path)) {
    prev <- options(timeout = max(600, getOption("timeout")))
    on.exit(options(prev))
    temp <- tempfile(tmpdir = dirname(path))
    on.exit(unlink(temp), add = TRUE)
    if (download.file(url, temp, mode = "wb") != 0L ||
        digest::digest(file = temp, algo = "sha256") != hash || !file.rename(temp, path))
      stop("Download or hash check failed / 下载或校验失败 ", url)
  }
  if (digest::digest(file = path, algo = "sha256") != hash)
    stop("Unexpected file. Check source before using / 请检查文件来源 ", path)
  path
}
save_table <- function(x, name, out) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)
