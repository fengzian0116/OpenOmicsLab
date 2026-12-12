# Source in R, then use paper() to browse or paper(1, 3) to run.
# 从根目录加载。paper() 看目录，paper(1, 3) 运行第一章第三篇。
paper <- function(chapter = NULL, case = NULL, geo = FALSE, install = FALSE) {
  if (!file.exists("OpenOmicsLab.Rproj")) stop("Open the project root / 请打开项目根目录")
  index <- read.csv("docs/papers.csv", stringsAsFactors=FALSE)
  valid <- function(x,choices) length(x)==1L && x %in% choices
  if (!is.null(chapter)) {
    if (!valid(chapter,1:4)) stop("Chapter / 章号 1–4")
    index <- index[index$chapter==chapter,]
  }
  if (is.null(case)) {
    print(index[c("chapter","case","author","online","doi")],row.names=FALSE)
    return(invisible(index))
  }
  if (is.null(chapter) || !valid(case,1:3)) stop("Select a chapter and case / 需要章号和案例编号")
  row <- index[index$case==case,]
  stopifnot(nrow(row)==1L, is.logical(geo),length(geo)==1L,!is.na(geo),
            is.logical(install),length(install)==1L,!is.na(install))
  if (geo && row$id!="03-1") stop("The GEO extension is 03-1 / GEO 扩展仅适用于 03-1")
  script <- if (geo) "03-spatial/papers/case1-geo.R" else row$entry
  if (row$id=="03-2")
    message("EndoRISE use restrictions / 仅用于符合条款的内异症研究。See 03-spatial/papers/haney.md")
  deps <- strsplit(row$packages," ",fixed=TRUE)[[1]]
  if (geo) deps <- c(deps,"Matrix","hdf5r","data.table")
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing) && install) {
    install.packages(missing,repos="https://cloud.r-project.org")
    missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  }
  if (length(missing)) stop("Missing / 缺少 ",paste(missing,collapse=", "),
                             ". Run again with install=TRUE / 加上 install=TRUE 安装")
  message(row$author," et al.  https://doi.org/",row$doi)
  # Run in a fresh process. Never source any downloaded code.
  # 每课开启新进程，只执行仓库教学脚本。保留用户的包路径。
  exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  original <- Sys.getenv("R_LIBS",unset=NA_character_)
  on.exit(if (is.na(original)) Sys.unsetenv("R_LIBS") else Sys.setenv(R_LIBS=original),add=TRUE)
  Sys.setenv(R_LIBS=paste(.libPaths(),collapse=.Platform$path.sep))
  status <- system2(exe,c("--vanilla",shQuote(script)))
  if (status!=0L) stop("Exercise failed / 案例未完成 ",script)
  out <- file.path("results",sprintf("%02d-papers",as.integer(chapter)),paste0("case",case))
  if (geo) out <- file.path(out,"geo")
  plot <- file.path(out,if (geo) "marker_maps.pdf" else row$first_plot)
  stopifnot(file.exists(plot),file.size(plot)>1000)
  writeLines(c(row$doi,row$online,script,paste0("R ",getRversion()),
               paste(deps,vapply(deps,function(p)as.character(packageVersion(p)),character(1)))),
             file.path(out,"exercise.txt"))
  message("First plot / 先看图 ",plot)
  invisible(out)
}
if(sys.nframe()==0L) {
  a <- commandArgs(trailingOnly=TRUE)
  flags <- a[startsWith(a,"--")]
  v <- a[!startsWith(a,"--")]
  if(length(v)>2L || !all(flags %in% c("--geo","--install")))
    stop("Rscript --vanilla papers.R [chapter [case]] [--geo] [--install]")
  paper(if(length(v)) v[1] else NULL,if(length(v)>1L) v[2] else NULL,
        geo="--geo" %in% flags,install="--install" %in% flags)
}
