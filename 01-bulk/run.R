# Run from the repository root. / 在仓库根目录运行。
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
manifest <- read.csv("01-bulk/packages.csv")
required <- manifest$package[manifest$required]
missing_pkgs <- setdiff(required, rownames(installed.packages()))
if (length(missing_pkgs)) stop("Install first: ", paste(missing_pkgs, collapse = ", "))
if (packageVersion("GSVA") < "1.50.0") stop("This tutorial needs gsvaParam in GSVA >= 1.50")
steps <- c("00-simulate", "01-read-qc", "02-deseq2", "03-intensities",
           "04-gene-sets", "05-classifiers", "06-network", "checks")
for (step in steps) {
  message(">>> ", step)
  source(file.path("01-bulk", paste0(step, ".R")), local = new.env(), encoding = "UTF-8")
}
writeLines(capture.output(sessionInfo()), "results/01-bulk/session.txt")
message("PASS | results/01-bulk")
