# Use from the project root. In R: source("lab.R"); lab("check", 1)
# Command line: Rscript --vanilla lab.R run 1
# 在项目根目录运行。检查和运行均不联网安装包。
lab <- function(action = "check", module = "all", optional = FALSE) {
  chapters <- c("01-bulk", "02-single-cell", "03-spatial", "04-post-gwas")
  module <- as.character(module)
  if (length(module) != 1L || !module %in% c("all", "1", "2", "3", "4", "5"))
    stop("Choose 1–5 or all (R chapters 1–4) / 选择 1–5 或 all（R 章节 1–4）")
  if (length(action) != 1L || !action %in% c("check", "install", "run", "advanced"))
    stop("Use check, install, run or advanced.")
  # Chapter 5 runs Python only on explicit request. Keep existing R-only calls unchanged.
  # 仅选第 5 章时调用专用 Python 环境，保留 all 原有的四章 R 行为。
  if (module == "5") {
    if (!file.exists("R/chemistry.R")) stop("Open the repository root / 请打开仓库根目录")
    source("R/chemistry.R", local = TRUE, encoding = "UTF-8")
    return(invisible(chemistry_lab(action)))
  }
  if (!identical(module, "all")) chapters <- chapters[as.integer(module)]
  if (!all(file.exists(file.path(chapters, "packages.csv"))))
    stop("Open the OpenOmicsLab folder first, then check getwd().")
  if (getRversion() < "4.4.0") warning("Tested on R 4.4.1. Check Bioconductor compatibility.")
  # A Windows terminal can inherit a Unix locale. Change it only for children.
  # Windows 终端有时会继承不支持的区域设置，仅对子进程调整。
  before <- Sys.getenv(c("R_LIBS", "LC_ALL"), unset = NA_character_)
  on.exit(for (key in names(before)) {
    if (is.na(before[[key]])) Sys.unsetenv(key)
    else do.call(Sys.setenv, setNames(list(before[[key]]), key))
  })
  if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) Sys.setenv(LC_ALL = "")
  manifests <- lapply(chapters, function(chapter) {
    x <- read.csv(file.path(chapter, "packages.csv"), stringsAsFactors = FALSE)
    stopifnot(all(c("package", "source", "required") %in% names(x)),
              is.logical(x$required), !anyNA(x), !anyDuplicated(x$package),
              all(x$source %in% c("CRAN", "Bioconductor", "GitHub")))
    x
  })
  deps <- do.call(rbind, manifests)
  if (!optional) deps <- deps[deps$required, ]
  deps <- unique(deps[c("package", "source")])
  # Labs 1-3 use base R alone. Lab 4 needs coloc.
  # 前三个进阶实验只用基础 R，第四个还需要 coloc。
  if (action == "advanced") deps <- deps[deps$package == "coloc", , drop = FALSE]
  stopifnot(!anyDuplicated(deps$package))
  # Check without attaching large packages. / 只读包元数据，避免加载全部依赖。
  inventory <- function() {
    installed <- installed.packages(noCache = TRUE)
    v <- installed[match(deps$package, rownames(installed)), "Version"]
    data.frame(deps, installed = unname(v), row.names = NULL)
  }
  status <- inventory()
  missing <- status[is.na(status$installed), ]
  if (action == "check") {
    print(status, row.names = FALSE)
    if (nrow(missing)) message("Missing / 缺少: ", paste(missing$package, collapse = ", "))
    return(invisible(status))
  }
  if (action == "install" && nrow(missing)) {
    # Prefer the user's R library. Never force a Bioconductor release switch.
    # 优先安装到个人包库，不强制切换 Bioconductor 版本。
    user <- strsplit(Sys.getenv("R_LIBS_USER"), .Platform$path.sep, fixed = TRUE)[[1]][1]
    if (!is.na(user) && nzchar(user) && !identical(user, "NULL")) {
      user <- path.expand(user)
      if (!dir.exists(user)) dir.create(user, recursive = TRUE, showWarnings = FALSE)
      if (file.access(user, 2) == 0) .libPaths(c(user, .libPaths()))
    }
    if (file.access(.libPaths()[1], 2) != 0) stop("Choose a writable R_LIBS_USER library.")
    old <- options(repos = c(CRAN = "https://cloud.r-project.org"),
                   timeout = max(600, getOption("timeout", 60)))
    on.exit(options(old), add = TRUE)
    message("Library / 安装目录: ", .libPaths()[1])
    if (any(missing$source == "Bioconductor")) {
      if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
      BiocManager::install(missing$package[missing$source != "GitHub"],
                           ask = FALSE, update = FALSE)
    } else if (any(missing$source == "CRAN")) {
      install.packages(missing$package[missing$source == "CRAN"])
    }
    if (any(missing$source == "GitHub")) {
      github <- c(GenomicSEM = "GenomicSEM/GenomicSEM@45eebb769bff1744dfc8d3e580b03afd5b01700b")
      if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
      for (pkg in missing$package[missing$source == "GitHub"]) {
        if (!pkg %in% names(github)) stop("No upstream mapping: ", pkg)
        remotes::install_github(github[[pkg]], upgrade = "never", dependencies = NA)
      }
    }
    status <- inventory()
    missing <- status[is.na(status$installed), ]
  }
  if (nrow(missing) && action == "advanced")
    stop("Install coloc first in R: install.packages('coloc')")
  if (nrow(missing)) stop("Missing: ", paste(missing$package, collapse = ", "),
                          ". Try lab(\"install\", \"", module, "\") and check install logs.")
  if (action == "install") {
    message("All requested packages are present / 所选依赖已就绪")
    return(invisible(status))
  }
  # Start each chapter in an independent process. Errors propagate to the shell.
  # 每章单独启动 R。任何一章出错，立即退出。
  Sys.setenv(R_LIBS = paste(.libPaths(), collapse = .Platform$path.sep))
  exe <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  lesson <- if (action == "advanced") "advanced.R" else "run.R"
  output_root <- if (action == "advanced") "results/advanced" else "results"
  for (chapter in chapters) {
    message("\n--- ", chapter, " ---")
    t0 <- proc.time()[3]
    code <- system2(exe, c("--vanilla", shQuote(file.path(chapter, lesson))))
    session <- file.path(output_root, chapter, "session.txt")
    if (code != 0L || !file.exists(session)) stop("Failed: ", chapter, " (", code, ")")
    message(sprintf("OK  %.1f s  -> %s/%s", proc.time()[3] - t0, output_root, chapter))
  }
  invisible(status)
}
if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 3L || (length(args) == 3L && args[3] != "--optional"))
    stop("Usage: Rscript --vanilla lab.R check|install|run|advanced 1|2|3|4|5|all [--optional]")
  lab(if (length(args)) args[1] else "check",
      if (length(args) >= 2L) args[2] else "all", length(args) == 3L)
}
