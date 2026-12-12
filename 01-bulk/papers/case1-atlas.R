if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  # Optional, academic non-commercial use only. No executable or model is opened.
  # 仅限符合网站条款的非商业学术用途。仅读取两份文本和一份表格。
  if(!"--academic" %in% commandArgs(TRUE))
    stop("Review https://www.phenomeatlas.org/wbt/ first / 请先核对图谱网站使用条款")
  source("01-bulk/papers/li-contrasts.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("01-1",c(5,9,11),section="atlas")
  portal <- "https://www.phenomeatlas.org/wbt/"
  url <- "https://service9009.cloudxomics.com/download/all"
  hash <- "8b068fd5ef89f457d7df2c452bca307b2b8345028baf96467d3600f1cf0f883b"
  dest <- "results/01-papers/cache/wbtatlas_data.zip"
  valid <- function(f) file.exists(f) && file.size(f)==311009343 &&
    identical(digest::digest(file=f,algo="sha256"),hash)
  acquire <- function(){
    part <- tempfile(tmpdir=dirname(dest))
    old <- options(timeout=max(1200,getOption("timeout")))
    on.exit({options(old);unlink(part)})
    download.file(url,part,mode="wb",method="libcurl",quiet=TRUE)
    stopifnot(valid(part),file.rename(part,dest))
  }
  if(!file.exists(dest)) acquire()
  if(!valid(dest)) stop("Portal archive changed / 下载包指纹已改变，请核对来源")
  lab$save(data.frame(portal,url,sha256=hash,terms="Academic non-commercial use only"),"portal")
  chosen <- c("differential_expression_genes_vs_healthy.txt.txt","enriched_pathway.txt",
              "shap_genes_in_models.xlsx")
  files <- unzip(dest,files=chosen,exdir=tempdir())
  stopifnot(identical(basename(files),chosen))
  read_tab <- function(f) read.delim(f,quote="",na.strings="",check.names=FALSE,comment.char="")
  df <- read_tab(files[1])
  stopifnot(!anyNA(df),all((df$padj<.05)==(df$DEG_type!="Not DEG")),
    all((df$log2FoldChange>0 & df$padj<.05)==(df$DEG_type=="Up regulated")))
  by_disease <- split(seq_len(nrow(df)),df$disease)
  compare <- function(label,z){
    h <- df[by_disease[[label]],]
    idx <- match(z$gene_id,h$gene_id)
    stopifnot(!anyNA(idx),!anyDuplicated(h$gene_id),nrow(z)==nrow(h),
      max(abs(z$log2FoldChange-h$log2FoldChange[idx]))<1e-9,
      max(abs(log(z$padj)-log(h$padj[idx])))<1e-9)
  }
  a <- lab$read(11,"Fig.2A",.name_repair="minimal")
  contrasts <- li_contrasts(lab,a,compare)
  stopifnot(sum(contrasts$tab$tested)==nrow(df))
  # How do 1,595 portal results become 509 points in the figure?
  # 从网站的 1,595 行出发，找出图中的 509 个点。
  chart <- a[102:nrow(a),]
  p <- read_tab(files[2])
  p$term <- trimws(p$ID)
  stopifnot(all(p$p.adjust<.05),!anyDuplicated(p[c("term","disease")]))
  p$shown <- p$term %in% trimws(chart[[1]])
  key <- paste(trimws(chart[[1]]),chart[[4]])
  i <- match(key,paste(p$term,p$disease))
  stopifnot(!anyNA(i),!anyDuplicated(key),sum(p$shown)==length(i),
            max(abs(p$NES[i]-as.numeric(chart[[2]])))<1e-10,
            max(abs(log(p$p.adjust[i])-log(as.numeric(chart[[3]]))))<1e-9)
  # Recover the two percentages. One denominator is pathway size, the other is ranked list size.
  # 分别以基因集大小和排序列表长度为分母，重建两种百分数。
  tag_n <- lengths(strsplit(p$core_enrichment,"/",fixed=TRUE))
  list_n <- lengths(by_disease)[p$disease]
  pct <- function(s)as.numeric(sub(paste0(".*",s,"=([0-9]+)%.*"),"\\1",p$leading_edge))
  stopifnot(all(round(100*tag_n/p$setSize)==pct("tags")),
            all(round(100*p$rank/list_n)==pct("list")))
  summary <- aggregate(cbind(positive,negative,shown)~term,
    transform(p,positive=NES>0,negative=NES<0),sum)
  lab$save(summary,"coverage")
  x <- as.data.frame(readxl::read_excel(files[3],sheet="RNA"))
  r <- lab$read(9,1)
  idx <- match(paste(x[[1]],x[[4]]),paste(r[[1]],r[[4]]))
  stopifnot(!anyNA(idx),!anyDuplicated(idx),nrow(x)==nrow(r),
    max(abs(as.numeric(x[[2]])-as.numeric(r[[2]][idx])),
        abs(as.numeric(x[[3]])-as.numeric(r[[3]][idx])))<1e-8)
  figure_pdf(lab,"atlas",{
    par(mfrow=c(1,2))
    counts <- sort(summary$negative+summary$positive,decreasing=TRUE,index.return=TRUE)
    barplot(counts$x,border=NA,col=ifelse(summary$shown[counts$ix]>0,"#126D71","#BBCED4"),
            xlab="Pathways sorted by frequency",ylab="Conditions with adjusted P < 0.05",
            main="Selection for Figure 2A")
    legend("topright",c("Shown","Other"),fill=c("#126D71","#BBCED4"),bty="n")
    plot(100*p$rank/list_n,100*tag_n/p$setSize,pch=16,cex=.55,col="#126D7160",
         xlab="Percent of ranked list reached",ylab="Percent of pathway in leading edge",
         main="Two denominators")
  })
  lab$finish(c(DE=nrow(df),terms=n_distinct(p$term),released=nrow(p),shown=sum(p$shown),
    negative=sum(p$NES<0),SHAP=nrow(x)),c(DE=1424038,terms=47,released=1595,shown=509,
    negative=502,SHAP=280))
})
