# Common download and validation helpers / 仅从原始来源下载并核对文件，不执行外部代码。
start_case <- function(id, pkg) {
  for (p in c(pkg, "digest")) {
    if (!requireNamespace(p, quietly = TRUE))
      stop("Install the missing dependency / 缺少依赖: install.packages('", p, "')")
  }
  out <- file.path("results", "02-papers", id)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out
}

fetch_input <- function(url, sha, out) {
  path <- file.path(out, basename(url))
  if (!file.exists(path)) {
    tmp <- tempfile(tmpdir = out)
    on.exit(unlink(tmp), add = TRUE)
    old <- options(timeout = max(300, getOption("timeout")))
    on.exit(options(old), add = TRUE)
    message("Download / 下载 ", basename(path))
    status <- download.file(url, tmp, mode = "wb", method = "libcurl", quiet = TRUE)
    if (status != 0 || digest::digest(file = tmp, algo = "sha256") != sha)
      stop("Download or SHA-256 check failed / 下载或校验失败")
    if (!file.rename(tmp, path)) stop("Cannot cache input / 无法存入缓存")
  }
  if (digest::digest(file = path, algo = "sha256") != sha)
    stop("Cache differs from verified source / 缓存与核验版本不符: ", path)
  writeLines(c(url, sha), file.path(out, "source.txt"))
  path
}

save_csv <- function(d, file) write.csv(d, file.path(out, file), row.names = FALSE)
check_values <- function(metric, expected, observed, tolerance = 1e-7) {
  stopifnot(length(expected) == length(observed), length(metric) == length(expected))
  data.frame(metric = metric, expected = expected, observed = observed, tolerance = tolerance,
             pass = is.finite(observed) & abs(observed - expected) <= tolerance)
}
finish_case <- function(checks) {
  save_csv(checks, "checks.csv")
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  if (!all(checks$pass)) {
    print(checks[!checks$pass, ])
    stop("Unexpected result. Inspect checks.csv / 数值不符，请检查核对表")
  }
  message(nrow(checks), " checks passed / 核对通过: ", out)
}
