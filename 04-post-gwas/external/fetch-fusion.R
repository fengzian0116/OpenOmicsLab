# Optional network step. Download only the two needed sources and the upstream license.
# 可选联网步骤。仅获取所需的两个源文件和原始许可。不会执行下载的代码。
local({
  if (!requireNamespace("digest", quietly = TRUE)) stop("Install digest first.")
  revision <- "9346c1222bffbb34499fa7a8e23c1b701b55cb05"
  base <- paste0("https://raw.githubusercontent.com/gusevlab/fusion_twas/", revision, "/")
  hashes <- c("LICENSE" = "589ed823e9a84c56feb95ac58e7cf384626b9cbf4fda2a907bc36e103de1bad2",
              "FUSION.assoc_test.R" = "ef448b0d1fb7ebebbcf7d7475393b46c42fde8a6c3b7dc5ea0dae6974db1c4ea",
              "utils/plink_utils.R" = "422a0773ad9be478d28ba6c106fd1439fa738dd6d0c7e98ec6f8fa853d716216")
  dir.create("local/fusion/utils", recursive = TRUE, showWarnings = FALSE)
  for (item in names(hashes)) {
    target <- file.path("local/fusion", item)
    file <- if (file.exists(target)) target else tempfile()
    if (file != target) download.file(paste0(base, item), file, mode = "wb")
    if (!identical(digest::digest(file = file, algo = "sha256"), hashes[[item]]))
      stop("Checksum mismatch. Inspect file before proceeding: ", item)
    if (file != target) stopifnot(file.copy(file, target, overwrite = FALSE))
    message("SHA256 OK: ", item)
  }
  if (!file.exists("local/fusion/.here")) stopifnot(file.create("local/fusion/.here"))
})
