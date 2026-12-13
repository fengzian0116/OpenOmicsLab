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
  # Chemistry has its own study guides. Do not pool them with the Q4 cases.
  # 第五章按独立教材索引，不计入前四章的第四季度论文。
  stopifnot(all(file.exists(paper(5))), inherits(try(paper(5, 1), silent=TRUE), "try-error"))
  src <- read.csv("docs/figure-inputs.csv",stringsAsFactors=FALSE)
  stopifnot(all(src$id %in% a$id),!anyDuplicated(src[c("id","attachment")]),
            all(src$bytes>0),all(grepl("^[0-9a-f]{64}$",src$sha256)),
            !anyDuplicated(src$url),all(startsWith(src$url,"https://")))
  for (key in unique(src$id)) {
    script <- sub("[.]R$","-figures.R",a$entry[a$id==key])
    stopifnot(file.exists(script),all(file.exists(file.path(dirname(script),"..","README.md"))))
  }
  files <- read.csv("04-post-gwas/papers/gwas-files.csv",stringsAsFactors=FALSE)
  stopifnot(nrow(files)==132,all(table(files$analysis,files$trait,files$chr)==1),
            sum(files$bytes)==2164227772,sum(files$bytes[files$chr==22])==30683792,
            !anyDuplicated(files$path),all(grepl("^[0-9a-f]{64}$",files$sha256)),
            all(grepl("^[0-9a-f]{40}$",files$git_blob)))
  # Test cross-allele failure detection without network access. 离线检查翻转等位基因是否被发现。
  source("04-post-gwas/papers/genome-functions.R",local=TRUE,encoding="UTF-8")
  raw <- data.frame(MarkerName="22:110:A:C",Allele1="a",Allele2="c",Effect=.2,StdErr=.03,P.value=2e-9)
  ref <- data.frame(Allele1="A",Allele2="C",Effect=.2,SE=.03,P=2e-9)
  ref[["Marker Name"]] <- raw$MarkerName
  ok <- compare_to_paper(raw,ref)
  ref$Allele1 <- "C"
  ref$Allele2 <- "A"
  bad <- compare_to_paper(raw,ref)
  stopifnot(ok$matched==1L,ok$allele_diff==0L,bad$allele_diff==1L,
            inherits(try(compare_to_paper(rbind(raw,raw),ref),silent=TRUE),"try-error"))
  # Tied scores, malformed arrays, zero differences, and absent denominators.
  # 并列分数、损坏的数组、零差及缺失分母都要显式处理。
  source("01-bulk/papers/li-validation.R",local=TRUE,encoding="UTF-8")
  score <- li_measures(0:1,0:1,c(.5,.5))
  stopifnot(score["auc"]==.5,score["lower"]==0,score["upper"]==1,
            inherits(try(li_measures(0:1,1,.8),silent=TRUE),"try-error"),
            inherits(try(li_measures(c(1,1),0:1,c(.7,.8)),silent=TRUE),"try-error"))
  source("01-bulk/papers/barente-models.R",local=TRUE,encoding="UTF-8")
  toy <- data.frame(traits=c("A","B"),prediction_accuracy=c(.5,.8))
  baseline <- transform(toy[1,],cohort="UKB.test",cutoff=-1)
  ratio <- bar_relative(toy,baseline)
  stopifnot(identical(ratio$relative,c(1,NA_real_)),bar_pratt(c(0,0))==1,
            bar_pratt(c(0,1,1,2))==.25,bar_pratt(c(-1,1))==1,
            inherits(try(bar_relative(toy,rbind(baseline,baseline)),silent=TRUE),"try-error"))
  # A singleton is a cluster observed in one sample. Test a zero doubleton denominator.
  # 仅一个样本检出该簇，才算一次。单独检查没有双次检出的情况。
  source("02-single-cell/papers/atlas-richness.R",local=TRUE,encoding="UTF-8")
  richness <- atlas_richness(rbind(c(0,1,1,2),c(1,1,3,4),c(0,0,0,0)))
  stopifnot(all(richness$observed==c(3,4,0)),all(richness$chao==c(5,4,0)),
            all(richness$corrected==c(3.5,5,0)),all(richness$fallback==c(FALSE,TRUE,TRUE)),
            inherits(try(atlas_richness(matrix(c(1,.5))),silent=TRUE),"try-error"),
            inherits(try(atlas_richness(matrix(c(-1,1))),silent=TRUE),"try-error"))
  stopifnot(inherits(try(paper(9,1),silent=TRUE),"try-error"),
            inherits(try(paper(1,4),silent=TRUE),"try-error"),
            inherits(try(paper(4,1,figures=TRUE,genome="chr22"),silent=TRUE),"try-error"),
            inherits(try(paper(4,2,genome="all"),silent=TRUE),"try-error"),
            inherits(try(paper(1,2,academic_atlas=TRUE),silent=TRUE),"try-error"),
            inherits(try(paper(1,3,refit=TRUE,figures=TRUE),silent=TRUE),"try-error"),
            inherits(try(paper(1,1,geo=TRUE),silent=TRUE),"try-error"))
  message("PASS: 12 distinct entries, 3 per chapter, bilingual links, invalid inputs rejected.")
})
