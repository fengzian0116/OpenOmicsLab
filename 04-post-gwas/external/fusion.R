# Run from OpenOmicsLab with the separately obtained upstream code in local/fusion.
# 在仓库根目录运行，需先将上游代码单独放到 local/fusion。
local({
  root <- getwd()
  input <- normalizePath("results/04-post-gwas/external", winslash = "/", mustWork = TRUE)
  path <- function(x) shQuote(file.path(input, x))
  for (p in c("here", "optparse")) {
    if (!requireNamespace(p, quietly = TRUE)) stop("Missing R package: ", p)
  }
  stopifnot(file.exists(file.path(input, "trait.sumstats")),
            file.exists("local/fusion/FUSION.assoc_test.R"),
            file.exists("local/fusion/utils/plink_utils.R"))
  # here() must see the FUSION project, so start another process at that root.
  # 在 FUSION 项目目录启动新进程，以便 here() 找到相应的辅助文件。
  setwd("local/fusion")
  on.exit(setwd(root))
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  rc <- system2(exe, c("--vanilla", "FUSION.assoc_test.R", "--chr", "1",
                       "--sumstats", path("trait.sumstats"), "--ref_ld_chr", path("panel."),
                       "--weights", path("toy.pos"), "--weights_dir", shQuote(input),
                       "--force_model", "toy", "--out", path("twas.tsv")))
  if (rc != 0L) stop("FUSION exited with status ", rc)
})
