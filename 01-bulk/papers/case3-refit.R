# Lou et al. 10.1038/s41467-026-78387-y. Actual count model fits plus two sensitivity analyses.
# 三次实际计数建模、共识聚类与固定特征面板的独立训练。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  for(f in c("lou-source.R","lou-assays.R","lou-scores.R","lou-refit.R"))
    source(file.path("01-bulk/papers",f),local=TRUE,encoding="UTF-8")
  deps <- c("cluster","ranger","edgeR","DESeq2")
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  if(length(missing)) stop("Install packages / 请先安装 ",paste(missing,collapse=", "))
  lab <- figure_lab("01-3",c(3,5,6,7,9,10,15),section="refit")
  book <- lou_source(lab$file(15))
  lab$read_source <- function(i) {
    as.data.frame(readxl::read_excel(book,sheet=i,col_names=FALSE,col_types="text",.name_repair="minimal"))
  }
  message("1/3 | Seven features, 48 validation samples / 七特征与 48 份验证样本")
  forest <- lou_forest(lab)
  message("2/3 | Three consensus analyses / 三种方法筛选蛋白，再做共识聚类")
  stability <- lou_consensus(lab)
  invisible(gc())
  message("3/3 | Read 60,708 genes and refit three contrasts / 读入 60,708 个基因，重新拟合三组比较")
  z <- lou_counts(book,lou_endpoints(lab$file(3)))
  rna <- lou_deseq(z,lab)
  rm(z)
  s <- rna$table
  figure_pdf(lab,"refit",{
    par(mfrow=c(1,3),mar=c(4.6,4.3,3,1.2),cex.main=.95)
    for(i in seq_along(rna$results)) {
      d <- rna$results[[i]]
      plot(d$effect,pmin(d$score,40),col=ifelse(d$selected,"#BE512E","#9CB1BE65"),
           pch=16,cex=.54,main=s$contrast[i],xlab="log2 fold change",ylab="-log10(BH), cap 40")
      abline(h=-log10(.05),v=c(-1,1)*log2(1.5),lty=3,col="#576A72")
      legend("topright",paste(s$up[i]+s$down[i],"selected"),pch=16,bty="n",col="#BE512E")
    }
    par(mfrow=c(1,2),mar=c(5.5,4.5,3,1.2))
    barplot(stability$ARI,names.arg=paste0(100*stability$top_fraction,"%"),ylim=c(0,1.05),
            col="#27767F",border=NA,xlab="Fraction of proteins retained",ylab="Adjusted Rand index",
            main="Agreement with published labels")
    plot(seq_len(nrow(forest)),forest$AUC,pch=16,col="#267874",xaxt="n",ylim=c(.85,1),
         main="Ranger refit on a fixed panel",xlab="Random seed",ylab="Validation AUC")
    axis(1,seq_len(nrow(forest)),forest$seed)
    abline(h=.96180556,col="#BE512E",lty=2)
    legend("bottomleft","Published scores",col="#BE512E",lty=2,bty="n",cex=.85)
  },width=11,height=5.1)
  # The seed series is an independent result. Do not tune it to a paper's AUC.
  # 新模型不以论文 AUC 为验收门槛，保留每一次结果。
  stopifnot(all(forest$AUC>=0 & forest$AUC<=1),all(is.finite(stability$ARI)))
  observed <- c(genes=s$genes,up=s$up,down=s$down,changed=sum(s$changed),
                protein_sets=stability$features,forests=nrow(forest))
  expected <- c(genes=c(45399,27218,27219),up=c(49,35,10),down=c(85,48,137),changed=0,
                protein_sets=c(124,165,657),forests=5)
  lab$finish(observed,expected)
})
