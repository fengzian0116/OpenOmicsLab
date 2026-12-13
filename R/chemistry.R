# Optional bridge for readers already using lab.R. No R packages are required.
# 从 R 启动独立的 Python 进程。只在首次显式安装时创建环境。
chemistry_lab <- function(action) {
  chapter <- "05-computational-chemistry"
  script <- function(name) file.path(chapter, "scripts", paste0(name, ".py"))
  lock <- file.path(chapter, "requirements.txt")
  if (!all(file.exists(c(lock, script("check_env")))))
    stop("Open the full repository root / 请在完整的仓库根目录运行")
  win <- .Platform$OS.type == "windows"
  default <- if (win) file.path(chapter, ".venv-311") else path.expand("~/.venvs/openomicslab-05")
  override <- Sys.getenv("OPENOMICSLAB_PYTHON")
  # On this Windows build OpenMM failed to discover its CPU plugin in a Chinese venv path.
  # 项目可留在中文目录。Windows 下尽量让虚拟环境的绝对路径只含 ASCII。
  ascii <- function(x) !is.na(iconv(x, to = "ASCII", sub = NA))
  if (win && !nzchar(override) && !ascii(getwd())) {
    base <- Sys.getenv("LOCALAPPDATA")
    if (!nzchar(base) || !ascii(base))
      stop("Set OPENOMICSLAB_PYTHON to an ASCII path / 请指定英文路径里的解释器，见 docs/setup.md")
    default <- file.path(base, "OpenOmicsLab", "venvs", "ch05-311")
    message("Python environment / 独立环境 ", default)
  }
  python <- if (nzchar(override)) path.expand(override) else
    file.path(default, if (win) "Scripts/python.exe" else "bin/python")
  invoke <- function(exe, args) {
    status <- system2(exe, shQuote(args))
    if (status != 0L) stop("Chapter 5 stopped / 第五章运行失败 (", status,
                           "). See 05-computational-chemistry/README.md")
  }
  # Never sync an existing environment or install into a user-specified interpreter.
  # 已有目录或自选解释器只做检查，避免改变其他工作环境。
  if (action == "install" && !file.exists(python) && !nzchar(override)) {
    if (file.exists(default))
      stop("Existing directory / 目录已存在，请按第五章安装说明选择新目录 ", default)
    uv <- Sys.which("uv")
    if (!nzchar(uv)) stop("Install uv first / 请先安装 uv，见 05-computational-chemistry/README.md")
    invoke(uv, c("venv", "--python", "3.11.18", default))
    invoke(uv, c("pip", "sync", "--python", python, "--only-binary", ":all:", lock))
    invoke(uv, c("pip", "check", "--python", python))
  }
  if (!file.exists(python) || dir.exists(python))
    stop("Python missing / 未找到解释器 ", python,
         ". Check OPENOMICSLAB_PYTHON or follow 05-computational-chemistry/README.md")
  run <- function(name, ...) invoke(python, c("-X", "utf8", script(name), ...))
  run("check_env")
  if (action %in% c("check", "install")) return(invisible(python))
  advanced <- action == "advanced"
  if (advanced) run("study", "all") else run("run_all")
  out <- file.path(chapter, "results")
  if (advanced) out <- file.path(out, "study")
  labs <- c("md", "similarity", "h2")
  plots <- if (advanced) rep("figure.png", 3) else paste0(labs, ".png")
  files <- file.path(out, labs, plots)
  expected <- c(files, file.path(out, labs, "summary.json"))
  stopifnot(all(file.exists(expected)), all(file.size(expected) > 0))
  message("Figures / 查看结果\n", paste(files, collapse="\n"))
  invisible(out)
}
