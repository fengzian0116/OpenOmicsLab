# 原始补充表仅在本机缓存，运行前核对字节 / Cache locally and verify every workbook before reading.
paper_input <- function(id) {
  deps <- c("readxl", "digest")
  absent <- deps[!vapply(deps, requireNamespace, logical(1), quietly = TRUE)]
  if (length(absent)) stop('Run install.packages(c("readxl", "digest")) in R first')
  tab <- data.frame(
    code = c("79302-1", "79465-x", "79691-3"),
    esm = c(2, 1, 4),
    date = c("2026-11-04", "2026-11-22", "2026-12-03"),
    sha256 = c("c16039aa2b9617a1c03f809ce2abe0b453d8ec62dfe36157d451d8bb3ebd7dd7",
               "f7710524ded4a1d3f00d3c0e616686821ffa8fec96ac718c074f9abacb42e817",
               "772ee9e9e04d1a3f0895a7589f603d7bd300256177960c5a8efe2d48788686b5"))
  src <- tab[id, ]
  key <- paste0("case", id)
  base <- "results/04-papers"
  out <- file.path(base, key)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  file <- file.path(base, paste0(key, ".xlsx"))
  url <- sprintf(paste0("https://static-content.springer.com/esm/art%%3A10.1038%%2F",
                        "s41467-026-%s/MediaObjects/41467_2026_%s_MOESM%s_ESM.xlsx"),
                 src$code, substr(src$code, 1, 5), src$esm)
  hash_ok <- function(path) {
    file.exists(path) && identical(digest::digest(path, algo = "sha256", file = TRUE), src$sha256)
  }
  if (!file.exists(file)) {
    # 未下载完的文件不能作缓存 / A partial download must never become a cache hit.
    partial <- tempfile(pattern = paste0(key, "-"), tmpdir = base, fileext = ".part")
    old <- options(timeout = max(600, getOption("timeout")))
    on.exit({ options(old); if (file.exists(partial)) unlink(partial) }, add = TRUE)
    message("Downloading / 下载 ", url)
    status <- utils::download.file(url, partial, mode = "wb", method = "libcurl", quiet = TRUE)
    if (status != 0 || !hash_ok(partial)) stop("Download or SHA-256 mismatch / 下载失败或版本变化")
    if (!file.rename(partial, file)) stop("Cache write failed / 缓存写入失败")
  }
  if (!hash_ok(file)) stop("SHA-256 mismatch. Inspect the source before continuing / 文件版本不匹配")
  save_csv <- function(d, name) write.csv(d, file.path(out, paste0(name, ".csv")),
                                           row.names = FALSE, fileEncoding = "UTF-8")
  sheet <- function(name, skip = 1) {
    if (!name %in% readxl::excel_sheets(file)) stop("Missing sheet / 缺少工作表 ", name)
    as.data.frame(readxl::read_excel(file, sheet = name, skip = skip, na = c("", "NA"),
                                     .name_repair = "check_unique"))
  }
  save_csv(data.frame(doi = paste0("10.1038/s41467-026-", src$code), online = src$date,
                      url, sha256 = src$sha256), "source")
  list(out = out, sheet = sheet, save = save_csv)
}

# 按命名指标对照，超出容差时返回非零退出码 / Fail on mismatched named targets.
check_case <- function(io, observed, expected, tol = 0) {
  stopifnot(identical(names(observed), names(expected)), !anyDuplicated(names(expected)))
  audit <- data.frame(metric = names(expected), expected, observed, tolerance = tol,
                      pass = is.finite(observed) & abs(observed - expected) <= tol)
  io$save(audit, "checks")
  print(audit, row.names = FALSE)
  if (!all(audit$pass)) stop("A target failed / 有结果未通过")
  writeLines(capture.output(sessionInfo()), file.path(io$out, "session.txt"))
  message("Checks passed / 核对通过 -> ", io$out)
}

# 只用于独立重算的双侧正态近似 / Independent two-sided normal approximation.
normal_p <- function(b, se) {
  stopifnot(length(b) == length(se), all(is.finite(b)), all(is.finite(se)), all(se > 0))
  2 * pnorm(-abs(b / se))
}
unique_n <- function(x) length(unique(x))
