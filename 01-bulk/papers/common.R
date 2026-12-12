# Shared checks. Download only the cited workbooks into ignored local storage.
# 只将清单中的工作簿下载到本地忽略目录，校验成功才读入。
for (p in c("readxl", "digest")) {
  if (!requireNamespace(p, quietly = TRUE)) stop("In R run install.packages(c('readxl','digest'))")
}
root <- "results/01-papers"
cache <- file.path(root, "cache")
dir.create(cache, recursive = TRUE, showWarnings = FALSE)
manifest <- read.csv("01-bulk/papers/sources.csv")
manifest$url <- paste0("https://pmc-oa-opendata.s3.amazonaws.com/", manifest$pmcid,
                       ".1/", manifest$filename)
get_book <- function(i) {
  dest <- file.path(cache, manifest$filename[i])
  matches <- function(path) identical(digest::digest(file = path, algo = "sha256"), manifest$sha256[i])
  if (file.exists(dest)) {
    if (!matches(dest)) stop("SHA-256 mismatch. Review the cached file / 校验不符，请检查文件 ", dest)
    return(dest)
  }
  temp <- tempfile(tmpdir = cache)
  old <- options(timeout = max(300, getOption("timeout")))
  on.exit({ options(old); unlink(temp) })
  for (host in c("s3.amazonaws.com", "s3.us-east-1.amazonaws.com")) {
    u <- sub("s3.amazonaws.com", host, manifest$url[i], fixed = TRUE)
    message("Getting ", u)
    status <- try(utils::download.file(u, temp, mode = "wb", method = "libcurl", quiet = TRUE),
                  silent = TRUE)
    if (isTRUE(status == 0L) && matches(temp)) {
      if (!file.rename(temp, dest)) stop("Cannot save workbook / 写入失败 ", dest)
      return(dest)
    }
  }
  stop("Download or SHA-256 check failed. See README / 下载或校验失败 ", manifest$url[i])
}
start_case <- function(number) {
  here <- file.path(root, paste0("case", number))
  dir.create(here, showWarnings = FALSE, recursive = TRUE)
  i <- which(manifest$case == number)
  paths <- setNames(vapply(i, get_book, character(1)), manifest$supplement[i])
  write.csv(manifest[i, ], file.path(here, "sources.csv"), row.names = FALSE)
  list(out = function(file) file.path(here, file),
       read = function(supplement, sheet, ...) {
         path <- paths[[as.character(supplement)]]
         as.data.frame(readxl::read_excel(path, sheet = sheet, ...))
       })
}
# Main paper results are strict checks. Keep any secondary discrepancy visible separately.
# 主结果逐项比对，次要差异另表保留。
verify <- function(job, observed, expected, tolerance = 0) {
  stopifnot(identical(names(observed), names(expected)), length(observed) > 0)
  checks <- data.frame(quantity = names(observed), expected = unname(expected),
                       observed = unname(observed), tolerance = tolerance)
  checks$match <- is.finite(observed) & abs(observed - expected) <= tolerance
  write.csv(checks, job$out("checks.csv"), row.names = FALSE)
  writeLines(capture.output(sessionInfo()), job$out("session.txt"))
  print(checks, row.names = FALSE)
  if (!all(checks$match)) stop("Result mismatch / 数值未复现 ", job$out("checks.csv"))
  message("PASS | ", job$out("checks.csv"))
}
