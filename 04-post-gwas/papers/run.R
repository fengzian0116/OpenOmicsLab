# Run the three paper exercises from the repository root.
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  for (i in 1:3) {
    source(sprintf("04-post-gwas/papers/case%d.R", i), local = TRUE, encoding = "UTF-8")
  }
})
