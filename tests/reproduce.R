# Optional local integration checks. Read docs/papers.md before downloading.
# 本机集成测试，请先看 docs/papers.md 的数据条款。云端 CI 不执行联网脚本。
local({
  source("papers.R",local=TRUE,encoding="UTF-8")
  args <- commandArgs(trailingOnly=TRUE)
  stopifnot(all(args %in% c("--geo","--endometriosis")))
  index <- read.csv("docs/papers.csv")
  if (!"--endometriosis" %in% args) {
    message("Omitting 03-2. Read EndoRISE terms / 默认跳过需核查研究用途的 03-2")
    index <- subset(index,id!="03-2")
  }
  out <- "results/reproduction"
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  status <- lapply(seq_len(nrow(index)),function(i){
    row <- index[i,]
    d <- paper(row$chapter,row$case)
    if (row$chapter!=3) {
      tab <- read.csv(file.path(d,"checks.csv"))
      stopifnot(nrow(tab)>0,all(tab[[if(row$chapter==1) "match" else "pass"]]))
    } else if(row$case==1) {
      a <- read.csv(file.path(d,"composition.csv"))
      stopifnot(nrow(a)==13,abs(a$percentage_points[a$ecotype=="CC2"]-10.773856)<1e-5)
    } else if(row$case==2) {
      a <- read.csv(file.path(d,"caption_audit.csv"))
      stopifnot(all(a$recomputed>a$caption),all(abs(a$recomputed-a$notebook)<5e-5))
    } else {
      a <- read.csv(file.path(d,"partition_scores.csv"))
      stopifnot(nrow(a)==24,abs(a$ARI[a$panel==4 & a$subset=="annotated" & a$method=="L-STAR"]-.60724)<1e-5)
    }
    # Do not conflate script success with every paper claim matching.
    # 运行通过只表示脚本与已记录的比较相符，正文和表的差异保留在各案例中。
    data.frame(id=row$id,doi=row$doi,ran=TRUE,plot=file.path(d,row$first_plot))
  })
  if ("--geo" %in% args) {
    g <- paper(3,1,geo=TRUE)
    a <- read.csv(file.path(g,"qc.csv"))
    stopifnot(sum(a$included)==29290,sum(a$n_columns)==62592)
    status[[length(status)+1L]] <- data.frame(id="03-1-GEO",doi=index$doi[index$id=="03-1"],
                                              ran=TRUE,plot=file.path(g,"marker_maps.pdf"))
  }
  r <- do.call(rbind,status)
  write.csv(r,file.path(out,"runs.csv"),row.names=FALSE)
  message("Completed exercises / 运行完成 ",nrow(r))
})
