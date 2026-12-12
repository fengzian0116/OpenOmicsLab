# Opt-in real data tests. Pass paper IDs, or --all for all registered figure workbooks.
# 联网逐图测试。传入案例编号，或 --all 运行所有列入清单的逐图工作簿。
source("papers.R",encoding="UTF-8")
local({
  ids <- unique(read.csv("docs/figure-inputs.csv",stringsAsFactors=FALSE)$id)
  args <- commandArgs(trailingOnly=TRUE)
  if(identical(args,"--all")) args <- ids
  if(length(args)==0 || !all(args %in% ids) || anyDuplicated(args))
    stop("Choose an exercise / 请选案例 ",paste(ids,collapse=" "))
  for(id in args) {
    key <- as.integer(strsplit(id,"-",fixed=TRUE)[[1]])
    out <- paper(key[1],key[2],figures=TRUE)
    checks <- read.csv(file.path(out,"checks.csv"))
    stopifnot(nrow(checks)>1,all(checks$pass),file.exists(file.path(out,"session.txt")))
  }
})
