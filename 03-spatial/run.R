# Run from the repository root / 在仓库根目录运行
local({
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
    previous <- Sys.getlocale("LC_CTYPE")
    Sys.setlocale("LC_CTYPE", "English_United States.utf8")
    on.exit(Sys.setlocale("LC_CTYPE", previous))
  }
  for (lesson in c("01-coordinates", "02-domains", "03-moran", "04-mixtures")) {
    message("03-spatial / ", lesson)
    source(file.path("03-spatial", paste0(lesson, ".R")), local = TRUE, encoding = "UTF-8")
  }
  # Simulator checks only. Validate signal, graph symmetry, missing IDs and constants.
  # 仅检查模拟示例。空间信号、图对称性、缺失条形码和常量基因。
  stopifnot(sum(spatial$I[startsWith(spatial$gene, "Band")] > 0.3) >= 2,
            mean(err) < 0.10,
            setequal(paste(edges$from, edges$to), paste(edges$to, edges$from)),
            inherits(try(align_spots(counts, loc[-1, ]), silent = TRUE), "try-error"),
            inherits(try(moran(rep(1, ncol(s)), edges), silent = TRUE), "try-error"))
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  message("OK: ", out)
})
