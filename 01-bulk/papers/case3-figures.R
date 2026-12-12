# Lou et al. 10.1038/s41467-026-78387-y. Original arithmetic and figures from public inputs.
# 原始计数重拟合见 case3-refit.R。此处复算三组检验、图 1–4 的统计量与外部评分。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/lou-source.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/lou-assays.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/lou-scores.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("01-3",c(3,5,7,8,9,10,11,15))
  book <- lou_source(lab$file(15))
  lab$read_source <- function(i) {
    as.data.frame(readxl::read_excel(book,sheet=i,col_names=FALSE,col_types="text",.name_repair="minimal"))
  }
  meta <- lou_endpoints(lab$file(3))
  assays <- lou_assays(lab,book,meta)
  scores <- lou_score_audit(lab)
  # Fig. 1. Preserve all nine testing families and their original eligibility masks.
  # 九组检验分别校正。保留原筛选掩码，RNA 的独立过滤另由重拟合核对。
  analyze <- function(i) {
    d <- lab$read(7,i)
    type <- (i-1)%%3+1
    key <- c("Metabolite","RNA","Protein")[type]
    raw <- d[[c(3,6,4,3,5,4,3,6,4)[i]]]
    given <- d[[c(4,7,5,4,6,5,4,7,5)[i]]]
    effect <- d[[c(6,3,3,6,2,3,6,3,3)[i]]]
    use <- is.finite(given)
    adj <- rep(NA_real_,length(raw))
    adj[use] <- p.adjust(raw[use],"BH")
    pass <- use & adj<.05 & abs(effect)>log2(1.5)
    if(type==1) pass <- pass & d$VIP>1
    stopifnot(max(abs(adj[use]-given[use]))<1e-10,!anyNA(pass))
    data.frame(contrast=ceiling(i/3),assay=key,rows=nrow(d),eligible=sum(use),
               FDR05=sum(adj[use]<.05),up=sum(pass & effect>0),down=sum(pass & effect<0),
               selected=sum(pass))
  }
  tests <- do.call(rbind,lapply(1:9,analyze))
  lab$save(tests,"families")
  heat1 <- lab$read_source("fig1A")
  heat2 <- lab$read_source("fig1C")
  stopifnot(sum(heat1[[1]]=="Metabolome")==tests$selected[1],
            sum(heat1[[1]]=="Transcriptome")==tests$selected[2],
            nrow(heat2)-1==tests$selected[5])

  # Understand the GO and pathway background. Recompute upper tails from the two fractions.
  # 从命中比例与背景比例恢复四个整数。截选词表不用于重算全库 FDR。
  ratio <- function(x) {
    a <- do.call(rbind,lapply(strsplit(x,"/",fixed=TRUE),as.numeric))
    stopifnot(ncol(a)==2,all(is.finite(a)),all(a>=0),all(a[,1]<=a[,2]))
    a
  }
  terms <- do.call(rbind,lapply(1:6,function(i) {
    d <- if(i<=5) lab$read(8,i) else lab$read(10,"Pathway result")
    a <- ratio(d$GeneRatio)
    b <- ratio(d$BgRatio)
    calculated <- phyper(a[,1]-1,b[,1],b[,2]-b[,1],a[,2],lower.tail=FALSE)
    stopifnot(all(a[,1]==d$Count),max(abs(calculated/d$pvalue-1))<1e-10)
    # Fisher's two-sided test sums tables with probability no larger than the observed one.
    # 用相同边际合计做双侧 Fisher，比较与单侧上尾数值的区别。
    two <- vapply(seq_len(nrow(a)),function(j) {
      k <- a[j,1]
      n <- a[j,2]
      M <- b[j,1]
      N <- b[j,2]
      fisher.test(matrix(c(k,n-k,M-k,N-M-n+k),2))$p.value
    },numeric(1))
    data.frame(set=i,terms=nrow(d),same_two_sided=sum(abs(two/d$pvalue-1)<1e-7),
               max_relative_error=max(abs(calculated/d$pvalue-1)),
               reported_BH05=sum(d$p.adjust<.05))
  }))
  lab$save(terms,"enrichment")
  # Figs. 2 and 4. Count the supplied predictors with explicit dictionaries.
  # 确认两个特征表真正进入建模的列数。真实预测表现另用外部评分计算。
  protein_names <- lab$read(7,3)$pro
  metabolite_names <- lab$read(7,1)$Metabolites
  panels <- do.call(rbind,lapply(c("fig2A_235Features","fig4A"),function(page) {
    d <- lab$read_source(page)
    headers <- unlist(d[1,],use.names=FALSE)
    label <- which(headers=="label")
    names <- headers[-c(1,label)]
    stopifnot(length(label)==1,!anyNA(names),!anyDuplicated(names))
    if(page=="fig4A") {
      ix <- match(d[-1,1],meta$key)
      stopifnot(!anyNA(ix),all(meta$month12[ix]!=0),
                all(as.numeric(d[-1,label])==(meta$month12[ix]<0)))
    }
    data.frame(panel=page,samples=nrow(d)-1,features=length(names),
               protein=sum(names %in% protein_names),metabolite=sum(names %in% metabolite_names),
               transcript=sum(startsWith(names,"ENSG")))
  }))
  stopifnot(all(rowSums(panels[4:6])==panels$features))
  lab$save(panels,"predictors")
  selection <- lab$read_source("fig2B")
  votes <- matrix(as.numeric(as.matrix(selection[-1,2:4])),ncol=3)
  stopifnot(all(rowSums(votes)==as.numeric(selection[-1,5])),all(rowSums(votes)>=5))
  # The public lists contain reported importances only. Do not call these new fits.
  importance <- do.call(rbind,lapply(c("fig4B&C","fig4D&E"),function(j) {
    d <- lab$read_source(j)
    values <- as.numeric(d[-1,2])
    stopifnot(all(is.finite(values)))
    data.frame(panel=j,features=length(values),max=max(values),total=sum(values))
  }))
  lab$save(importance,"importance")
  figure_pdf(lab,"figures",{
    pal <- c("#23697B","#B64D2A","#774C85","#579357")
    par(mfrow=c(1,2),mar=c(6,4.3,3,1))
    m <- matrix(tests$selected,nrow=3,dimnames=list(tests$assay[1:3],c("Groups","Follow-up","Episode")))
    barplot(m,beside=TRUE,col=pal[1:3],ylab="Selected features",border=NA,
            main="Three contrasts",ylim=c(0,195))
    legend("topleft",rownames(m),fill=pal[1:3],bty="n",cex=.77)
    barplot(t(votes),names.arg=paste0("F",1:nrow(votes)),col=pal[1:3],border=NA,
            main="Fig. 2B | selection frequency",ylab="Selections in 15 fits",ylim=c(0,21))
    legend("topleft",c("RFE","Boruta","BoostRFE"),fill=pal[1:3],bty="n",cex=.77)
    for(j in c(1,3)) {
      plot(0:1,0:1,type="n",xlab="False positive rate",ylab="True positive rate",
           main=if(j==1) "Validation | case classification" else "Validation | follow-up")
      abline(0,1,col="#ADB4B5",lty=2)
      for(i in j:(j+1)) lines(scores$curves[[i]],col=pal[i],lwd=2)
      label <- if(j==1) c("vs NC","vs DC") else c("G | multi","H | RNA")
      legend("bottomright",paste(label,sprintf("%.4f",scores$auc[j:(j+1)])),
             col=pal[j:(j+1)],lwd=2,bty="n")
    }
    d <- assays$cluster
    plot(d$log2FC,-log10(d$bh),col=ifelse(d$bh<.05 & abs(d$log2FC)>log2(1.5),pal[1],"#A2B4BA"),
         pch=16,cex=.7,xlab="log2(cluster 1 / cluster 2)",ylab="-log10(BH adjusted P)",
         main="Fig. 3A | two effect cutoffs")
    abline(v=c(-1,1),lty=2,col=pal[2])
    abline(v=c(-1,1)*log2(1.5),lty=3,col=pal[1])
    abline(h=-log10(.05),lty=3)
    f <- assays$fisher
    barplot(-log10(f),border=NA,col=pal[1],main="Fig. 3B | Fisher tests",
            ylab="-log10(P)",names.arg=c("6 months","12 months","Episode"))
    abline(h=-log10(.05),lty=2,col=pal[2])
  })
  target <- c(diagnostic=c(61,134,0),followup=c(1,83,0),episode=c(30,147,14),
              enrichment=661,panel=c(235,2227),votes=7,validation_rows=15,
              rounded_matches=13,correct=40,importance=c(21,12),AUC=c(.96180556,.74013158,.84722222,.85185185))
  observed <- c(tests$selected,sum(terms$terms),panels$features,nrow(votes),nrow(scores$audit),
                sum(scores$audit$agrees),scores$correct,importance$features,scores$auc)
  lab$finish(setNames(observed,names(target)),target,c(rep(0,length(target)-4),rep(1e-7,4)))
})
