# Offline structural checks only. Publication metadata were checked separately.
# 仅测试目录与入口一致性。文献和分区需要单独核实。
local({
  stopifnot(file.exists("OpenOmicsLab.Rproj"))
  a <- read.csv("docs/papers.csv",stringsAsFactors=FALSE)
  chapters <- c("01-bulk","02-single-cell","03-spatial","04-post-gwas")
  dates <- as.Date(a$online)
  stopifnot(nrow(a)==12L,all(table(a$chapter,a$case)==1L),
            identical(a$id,sprintf("%02d-%d",a$chapter,a$case)),
            setequal(a$chapter,1:4),setequal(a$case,1:3),!anyDuplicated(a$doi),
            !anyNA(dates),all(dates>=as.Date("2026-10-01") & dates<=as.Date("2026-12-13")),
            all(a$publisher==paste0("https://www.nature.com/articles/",sub("^10[.]1038/","",a$doi))),
            all(a$entry==file.path(chapters[a$chapter],"papers",paste0("case",a$case,".R"))),
            all(file.exists(a$entry)), all(grepl("^[a-zA-Z-]+[.]pdf$",a$first_plot)),
            all(a$packages %in% c("digest arrow","digest readxl")))
  for (folder in chapters) for (f in c("method-guide","advanced","papers/README")) {
    stopifnot(all(file.exists(file.path(folder,paste0(f,c(".md",".en.md"))))))
  }
  for (f in c("docs/papers.md","docs/papers.en.md")) {
    s <- paste(readLines(f,encoding="UTF-8",warn=FALSE),collapse=" ")
    stopifnot(all(vapply(a$doi,function(x) grepl(x,s,fixed=TRUE),logical(1))))
  }
  source("papers.R",local=TRUE,encoding="UTF-8")
  stopifnot(inherits(try(paper(9,1),silent=TRUE),"try-error"),
            inherits(try(paper(1,4),silent=TRUE),"try-error"),
            inherits(try(paper(1,1,geo=TRUE),silent=TRUE),"try-error"))
  message("PASS: 12 distinct entries, 3 per chapter, bilingual links, invalid inputs rejected.")
})
