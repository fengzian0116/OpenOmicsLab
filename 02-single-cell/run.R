# Run from the repository root / 在仓库根目录运行
local({
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
    previous <- Sys.getlocale("LC_CTYPE")
    Sys.setlocale("LC_CTYPE", "English_United States.utf8")
    on.exit(Sys.setlocale("LC_CTYPE", previous))
  }
  for (lesson in c("01-input", "02-qc", "03-map", "04-pseudobulk")) {
    message("02-single-cell / ", lesson)
    source(file.path("02-single-cell", paste0(lesson, ".R")), local = TRUE, encoding = "UTF-8")
  }
  # Simulator checks only. Independent donors, positive shifts and a broken join.
  # 仅检查模拟示例。确认供者数量、植入信号方向，以及重复条形码会触发错误。
  shifted <- de[rownames(de) %in% paste0("Shift", 1:8), , drop = FALSE]
  broken <- meta
  broken$cell[2] <- broken$cell[1]
  stopifnot(ncol(pb) == 8, sum(pb) == sum(raw[, sel$cell]),
            sum(shifted$logFC > 0 & shifted$FDR < 0.05) >= 6,
            inherits(try(align_cells(raw, broken), silent = TRUE), "try-error"))
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
  message("OK: ", out)
})
