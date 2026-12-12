# GWAS summary statistics only. 只读公开汇总统计量，无需个体基因型。
read_gwas_input <- function(record, cache) {
  base <- paste0("https://raw.githubusercontent.com/XingyiGuo/IBD_genetics/",
                 "021c4064c371887f8ffbb0d5f3995e061eb0df75/")
  url <- paste0(base,record$path)
  path <- file.path(cache,basename(record$path))
  matches <- function(p) file.exists(p) && file.size(p)==record$bytes &&
    identical(digest::digest(file=p,algo="sha256"),record$sha256)
  # Protect a checked input from partial downloads. 并不覆盖校验异常的旧文件。
  if(!file.exists(path)) {
    part <- tempfile(tmpdir=cache)
    opt <- options(timeout=max(600,getOption("timeout")))
    on.exit({options(opt);unlink(part)})
    if (download.file(url,part,mode="wb",quiet=TRUE)!=0L || !matches(part) || !file.rename(part,path))
      stop("Download failed or unexpected file / 下载失败或校验不符 ",url)
  }
  if(!matches(path)) stop("Check input and version / 核对文件和版本 ",path)
  keep <- c("CHR","BP","MarkerName","P.value","Allele1","Allele2","Effect","StdErr")
  raw <- data.table::fread(path,select=keep,nThread=2L,showProgress=FALSE,data.table=FALSE)
  stopifnot(identical(names(raw),keep),all(raw$CHR==record$chr),all(raw$BP>0),!anyNA(raw$MarkerName))
  raw
}

read_published_hits <- function(io,analysis) {
  a <- io$sheet(if(analysis=="EUR") "SD4" else "SD5")
  stopifnot(nrow(a)==if (analysis=="EUR") 64248 else 83008,
            !anyDuplicated(a[c("Disease","Marker Name")]),all(a$P<5e-8))
  a
}

# Match genetic variants by recorded alleles and coordinates. Do not join on an rsID alone.
# 对齐 GRCh38 位点和等位基因定义的键，再核对方向。rsID 可能缺失。
compare_to_paper <- function(hit,ref) {
  stopifnot(!anyDuplicated(hit$MarkerName),!anyDuplicated(ref[["Marker Name"]]))
  idx <- match(ref[["Marker Name"]],hit$MarkerName)
  keep <- !is.na(idx)
  a <- hit[idx[keep],,drop=FALSE]
  b <- ref[keep,,drop=FALSE]
  close <- function(x,y,tolerance) is.finite(x) & is.finite(y) & abs(x-y)<=tolerance
  error <- data.frame(alleles=!((toupper(a$Allele1)==toupper(b$Allele1)) &
                                   (toupper(a$Allele2)==toupper(b$Allele2))),
                      effect=!close(a$Effect,b$Effect,1e-8),se=!close(a$StdErr,b$SE,1e-8),
                      p=!close(a$P.value,b$P,1e-8*pmax(a$P.value,b$P)))
  data.frame(published=nrow(ref),matched=sum(keep),absent=sum(!keep),
             additional=sum(!hit$MarkerName %in% ref[["Marker Name"]]),
             allele_diff=sum(error$alleles),effect_diff=sum(error$effect),se_diff=sum(error$se),
             p_diff=sum(error$p))
}

# Keep every point above threshold. Below the line, record which display cells are occupied.
# 阈值以上全部保留。阈值以下记录绘图网格是否有观测，统计仍在完整表上进行。
draw_coordinates <- function(x,chromosome,whole) {
  selected <- x$P.value<5e-8
  step <- if(whole) 500000 else 8000
  bg <- unique(data.frame(mb=floor(x$BP[!selected]/step)*step/1e6,
                          score=round(-log10(x$P.value[!selected]),1)))
  signals <- data.frame(mb=x$BP[selected]/1e6,score=-log10(x$P.value[selected]))
  z <- rbind(bg,signals)
  z$chr <- chromosome
  z$is_hit <- c(rep(FALSE,nrow(bg)),rep(TRUE,nrow(signals)))
  z
}

# Compare all three traits within each of two analyses, with explicit plotting limits.
# 每页三个性状，不同分析分开绘制。极端 P 值只在图上截顶。
plot_gwas <- function(points_by_group,leads,whole,out) {
  pdf(file.path(out,"manhattan.pdf"),width=12,height=9,useDingbats=FALSE)
  on.exit(dev.off())
  palette <- c("#30647D","#688B83")
  for (pop in c("EUR","EASEUR")) {
    par(mfrow=c(3,1),mar=c(3.3,4.2,2,1.4),mgp=c(2.1,.65,0))
    for(trait in c("IBD","CD","UC")) {
      d <- points_by_group[[paste(pop,trait)]]
      mx <- tapply(d$mb,d$chr,max)
      offset <- c(0,head(cumsum(mx+3),-1))
      names(offset) <- names(mx)
      x <- d$mb+offset[as.character(d$chr)]
      at <- offset+mx/2
      y <- pmin(d$score,30)
      plot(x,y,type="n",xaxt="n",xlab=if(whole) "Chromosome" else "Chromosome 22 (Mb)",
           ylab="-log10(P)",main=paste(pop,trait,"| GRCh38"),
           ylim=c(0,31),xaxs="i",xlim=range(x)+c(-.5,.5))
      if(whole) axis(1,at=at,labels=names(mx),cex.axis=.8) else axis(1)
      points(x,y,pch=16,cex=ifelse(d$is_hit,.4,.20),col=palette[1+d$chr%%2])
      abline(h=-log10(5e-8),lty=2,col="#9A4A34")
      a <- leads[leads$analysis==pop & leads$Disease==trait & leads$confirmed,]
      if(nrow(a)) points(a$BP/1e6+offset[as.character(a$Chr)],pmin(-log10(a$P),30),
                         pch=1,col="#CA451A",lwd=1.3,cex=1.2)
      mtext("Open circles mark SD3 leads. Display capped at 30.",
            side=3,line=.1,adj=1,cex=.58,col="#6D382C")
    }
  }
}
