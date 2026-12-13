# Source in R, then use paper() to browse or paper(1, 3) to run.
# 从根目录加载。paper() 看目录，paper(1, 3) 运行第一章第三篇。
paper <- function(chapter = NULL, case = NULL, geo = FALSE, install = FALSE,
                  figures = FALSE, genome = NULL, refit = FALSE, academic_atlas = FALSE) {
  if (!file.exists("OpenOmicsLab.Rproj")) stop("Open the project root / 请打开项目根目录")
  index <- read.csv("docs/papers.csv", stringsAsFactors=FALSE)
  valid <- function(x,choices) length(x)==1L && x %in% choices
  if (!is.null(chapter)) {
    if (valid(chapter, 5)) {
      guides <- c("05-computational-chemistry/docs/README.md",
                  "05-computational-chemistry/docs/papers-2026.md",
                  "05-computational-chemistry/docs/papers-2026.en.md")
      if (!is.null(case) || any(geo, install, figures, refit, academic_atlas, !is.null(genome)))
        stop("Chapter 5 uses separate Python workshops / 第五章用独立的 Python 练习，见 ", guides[1])
      message("Chapter 5 / 第五章 · 3 workshops + 5 further studies / 3 篇应用 + 5 篇选读\n",
              paste(guides, collapse="\n"))
      return(invisible(guides))
    }
    if (!valid(chapter,1:4)) stop("Chapter / 章号 1–4")
    index <- index[index$chapter==chapter,]
  }
  if (is.null(case)) {
    if (isTRUE(geo) || isTRUE(figures) || isTRUE(refit) || isTRUE(academic_atlas) || !is.null(genome))
      stop("Choose a case / 请指定案例")
    print(index[c("chapter","case","author","online","doi")],row.names=FALSE)
    return(invisible(index))
  }
  if (is.null(chapter) || !valid(case,1:3)) stop("Select a chapter and case / 需要章号和案例编号")
  row <- index[index$case==case,]
  stopifnot(nrow(row)==1L, is.logical(geo),length(geo)==1L,!is.na(geo),
            is.logical(figures),length(figures)==1L,!is.na(figures),
            is.logical(refit),length(refit)==1L,!is.na(refit),
            is.logical(academic_atlas),length(academic_atlas)==1L,!is.na(academic_atlas),
            is.logical(install),length(install)==1L,!is.na(install))
  if (sum(geo,figures,refit,academic_atlas,!is.null(genome))>1)
    stop("Choose one extension at a time / 每次选择一种扩展")
  if (geo && row$id!="03-1") stop("The GEO extension is 03-1 / GEO 扩展仅适用于 03-1")
  script <- if (geo) "03-spatial/papers/case1-geo.R" else row$entry
  extra <- character()
  if (academic_atlas) {
    if(row$id!="01-1") stop("Atlas extension only for 01-1 / 仅适用于 01-1")
    message("Academic non-commercial use only / 仅限非商业学术用途 https://www.phenomeatlas.org/wbt/")
    script <- "01-bulk/papers/case1-atlas.R"
    extra <- "--academic"
  }
  if (figures) {
    script <- sub("[.]R$","-figures.R",row$entry)
    if (!file.exists(script)) stop("See the case guide for figure coverage / 逐图范围见对应教程")
  }
  if (refit) {
    script <- sub("[.]R$","-refit.R",row$entry)
    if (!file.exists(script)) stop("No separate refit for this study / 此案例没有单独的重拟合脚本")
  }
  if (!is.null(genome)) {
    if (row$id!="04-1" || !valid(genome,c("chr22","all")))
      stop('For 04-1 use genome="chr22" or "all" / 全基因组扩展仅适用于 04-1')
    script <- "04-post-gwas/papers/case1-genome.R"
    if (genome=="all") extra <- "--full"
  }
  if (row$id=="03-2")
    message("EndoRISE use restrictions / 仅用于符合条款的内异症研究。See 03-spatial/papers/haney.md")
  deps <- strsplit(row$packages," ",fixed=TRUE)[[1]]
  if (figures && row$id=="01-2") deps <- c(deps,"DBI","RSQLite","mixtools")
  if (figures && row$id=="02-1") deps <- c(deps,"data.table","clue","pdftools","fossil","Matrix","MASS")
  if (geo) deps <- c(deps,"Matrix","hdf5r","data.table")
  if (!is.null(genome)) deps <- c(deps,"data.table","R.utils")
  bioc <- character()
  if (refit && row$id=="01-3") {
    bioc <- c("DESeq2","edgeR")
    deps <- c(deps,"cluster","ranger",bioc)
  }
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  if (length(missing) && install) {
    cran <- setdiff(missing,bioc)
    if (length(cran)) install.packages(cran,repos="https://cloud.r-project.org")
    if (length(intersect(missing,bioc))) {
      if (!requireNamespace("BiocManager",quietly=TRUE))
        install.packages("BiocManager",repos="https://cloud.r-project.org")
      BiocManager::install(intersect(missing,bioc),ask=FALSE,update=FALSE)
    }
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
  status <- system2(exe,c("--vanilla",shQuote(script),extra))
  if (status!=0L) stop("Exercise failed / 案例未完成 ",script)
  out <- file.path("results",sprintf("%02d-papers",as.integer(chapter)),paste0("case",case))
  if (geo) out <- file.path(out,"geo")
  if (figures) out <- file.path(out,"figures")
  if (refit) out <- file.path(out,"refit")
  if (academic_atlas) out <- file.path(out,"atlas")
  if (!is.null(genome)) out <- file.path(out,"gwas",genome)
  first <- if (geo) "marker_maps.pdf" else if (figures) "figures.pdf" else
    if (refit) "refit.pdf" else if (academic_atlas) "atlas.pdf" else
    if (!is.null(genome)) "manhattan.pdf" else row$first_plot
  plot <- file.path(out,first)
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
  if(length(v)>2L || !all(flags %in% c("--geo","--install","--figures","--refit","--chr22","--autosomes","--academic-atlas")) ||
     all(c("--chr22","--autosomes") %in% flags))
    stop("Rscript --vanilla papers.R [chapter [case]] [--geo|--figures|--refit|--academic-atlas|--chr22|--autosomes] [--install]")
  paper(if(length(v)) v[1] else NULL,if(length(v)>1L) v[2] else NULL,
        geo="--geo" %in% flags,install="--install" %in% flags,figures="--figures" %in% flags,
        refit="--refit" %in% flags,academic_atlas="--academic-atlas" %in% flags,
        genome=if ("--autosomes" %in% flags) "all" else if ("--chr22" %in% flags) "chr22" else NULL)
}
