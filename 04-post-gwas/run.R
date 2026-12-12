# Run from the repository root. Handle inherited POSIX locale names on Windows.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
if (!file.exists("04-post-gwas/packages.csv")) stop("Run from the repository root")
local({
  # 各课独立运行 / Isolate each lesson from the preceding one.
  for (lesson in c("01-mr.R", "02-pwmr.R", "03-sem.R", "04-region.R", "tests.R")) {
    message("04-post-gwas / ", lesson)
    source(file.path("04-post-gwas", lesson), local = new.env(), encoding = "UTF-8")
  }
  writeLines(capture.output(sessionInfo()), "results/04-post-gwas/session.txt")
})
