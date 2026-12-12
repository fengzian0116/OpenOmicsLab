# Fragoso-Bargas et al. 10.1038/s41467-026-79465-x. See case2.R for the Fig. 5 forest plots.
# 从各年龄点的汇总结果开始。图 5 的遗传相关和 MR 森林图见 case2.R。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("04-2",c(1,5))
  tab <- function(i,...) lab$read(1,paste0("S_",i),skip=if(i==26) 3 else 2,...)
  # Fig. 1. Use time as a key, never alphabetical order. 按真实时间顺序对齐。
  age <- c("birth","6w","3m","6m","8m","1y","16m","2y","3y","5y","7y","8y")
  descriptive <- tab(1)
  h <- tab(2,n_max=14)
  cojo <- tab(4)
  independent <- tab(5)
  moba <- descriptive[descriptive$Cohort=="MoBa" & !is.na(descriptive$Cohort),]
  stopifnot(identical(moba[[2]],h$GWAS[1:12]),setequal(age,cojo[["Time point"]]),
            !anyDuplicated(independent$SNP))
  lead <- table(factor(cojo[["Time point"]],levels=age))
  marginal <- table(factor(cojo[["Time point"]][cojo$P<5e-8],levels=age))
  stopifnot(all(lead==as.numeric(h[[4]][1:12])))
  sizes <- data.frame(time=age,n=moba$N,conditional=as.integer(lead),
                      marginal_pass_among_selected=as.integer(marginal),
                      h2=h[[2]][1:12],se=h[[3]][1:12])
  lab$save(sizes,"timepoints")
  labs <- as.data.frame(table(independent$Cluster))
  lab$save(labs,"cluster_counts")
  # LDSC estimates can exceed 1. Keep the values and flag them.
  # 无约束的抽样估计可能越过 1。原样标出，比静默截断更易发现问题。
  rg <- tab(3)
  order14 <- unique(rg[[1]])
  stopifnot(length(order14)==14,!anyDuplicated(rg[1:2]),setequal(order14,rg[[2]]))
  r <- matrix(NA_real_,14,14)
  r[cbind(match(rg[[1]],order14),match(rg[[2]],order14))] <- rg$rg
  stopifnot(!anyNA(r),max(abs(r-t(r)))<1e-6,all(diag(r)==1))
  lab$save(rg[abs(rg$rg)>1 & match(rg[[1]],order14)<match(rg[[2]],order14),1:6],"rg_outside_bounds")
  # Fig. 1e and Fig. 2. Read aggregate R-squared and the two extreme decile means.
  # 队列时间轴不同，绝不将同一行号视作同一年龄。
  variance <- tab(8)
  score <- tab(13)
  stopifnot(!anyDuplicated(variance[c(1,5,6)]),!anyDuplicated(score[c(1,5,6)]),
            all(variance$R2>=0 & variance$R2<=1),all(score$R2>=0 & score$R2<=1))
  mean_data <- lab$read(5,"Figure 2 c and d",skip=2)
  stopifnot(!anyDuplicated(mean_data[1:2]),all(table(mean_data$decile)==12))
  gaps <- do.call(rbind,lapply(c("girls","boys"),function(sex) {
    low <- mean_data[mean_data$decile==paste("1st decile",sex),]
    high <- mean_data[mean_data$decile==paste("10th decile",sex),]
    lo <- low$mean_height_decile[match(age,low$time_point)]
    hi <- high$mean_height_decile[match(age,high$time_point)]
    data.frame(sex,time=age,low=lo,high=hi,difference_cm=hi-lo)
  }))
  stopifnot(!anyNA(gaps),all(gaps$difference_cm>0))
  lab$save(gaps,"deciles")

  # Fig. 3. Compare nested models where reported N is the same. Check sample IDs in a raw-data study.
  # 比较嵌套模型时先查人数相同。拿到个体资料后还要核对是否为同一批人。
  models <- tab(14)
  rhs <- sub("^.*~ ","",models$Model)
  vars <- c("PRS + mother_height + father_height + sex","mother_height + father_height + sex",
            "mother_height + sex","father_height + sex","PRS + sex")
  key <- paste(models[[1]],rhs)
  get_mat <- function(column) sapply(vars,function(v) column[match(paste(age,v),key)])
  mat <- get_mat(models$R2)
  n <- get_mat(models$N)
  stopifnot(!anyNA(mat),!anyDuplicated(key),all(n[,1]==n[,2]))
  lab$save(data.frame(time=age,n=n[,1],both=mat[,1],parents=mat[,2],
                       difference=mat[,1]-mat[,2],partial=(mat[,1]-mat[,2])/(1-mat[,2])),"increment")
  # Fig. 4. Verify numerators from gene lists. Only use the reported FDR on truncated term lists.
  # 从各通路的实际标签数重建分子。候选词表经过截取，保留原全量检验的 FDR。
  terms <- do.call(rbind,lapply(15:20,function(i) {
    d <- tab(i)
    genes <- strsplit(d[[7]],"[,;]")
    k <- vapply(genes,function(z) n_distinct(trimws(z)),integer(1))
    stopifnot(all(k==d$Overlap),max(abs(k/d$Size-d$Ratio))<1e-7)
    data.frame(table=i,terms=nrow(d),FDR_below_05=sum(d$FDR<.05),
               largest_ratio=max(k/d$Size),minimum_FDR=min(d$FDR))
  }))
  lab$save(terms,"enrichment")

  # Fig. 6. Exclude worksheet footnotes. R treats some age intervals as dates in these files.
  # 仅跳过已确认的尾注。将年龄区间列作为文本读入，不把 Excel 日期当成实测年龄。
  tables <- c(25,28,30,31,32,33)
  fits <- setNames(lapply(tables,function(i) {
    count <- if(i %in% 32:33) 7 else 9
    d <- tab(i,col_types=c("text",rep("guess",count-1)))
    d <- d[!is.na(d$N),]
    stopifnot(all(is.finite(d$pvalue)),all(d$pvalue>=0 & d$pvalue<=1),!anyNA(d$FDR))
    d$bh <- p.adjust(d$pvalue,"BH")
    d
  }),tables)
  families <- do.call(rbind,lapply(names(fits),function(j) {
    d <- fits[[j]]
    data.frame(table=j,tests=nrow(d),nominal=sum(d$pvalue<.05),published=sum(d$FDR<.05),
               recalculated=sum(d$bh<.05),max_abs_error=max(abs(d$FDR-d$bh)),
               decisions_changed=sum((d$FDR<.05)!=(d$bh<.05)))
  }))
  stopifnot(!any(families$decisions_changed),all(families$max_abs_error<2e-6))
  lab$save(families,"families")
  # For selected proteins compare the published adjusted regression, preserving the smaller N.
  # 已筛中过的蛋白并非独立复现集。检查调整后样本量、符号和名义 P 值变化。
  sensitivity <- do.call(rbind,lapply(32:33,function(i) {
    d <- fits[[as.character(i)]]
    f <- d[d$bh<.05,]
    a <- tab(i+2,col_types=c("text",rep("guess",8)))
    a <- a[!is.na(a$N),]
    stopifnot(!anyDuplicated(a$Protein),!anyDuplicated(f$Protein),setequal(a$Protein,f$Protein))
    z <- a[match(f$Protein,a$Protein),]
    stopifnot(max(abs(f$beta-z$beta_original))<1e-7)
    data.frame(table=i,proteins=nrow(f),original_n_min=min(f$N),adjusted_n_min=min(z$N),
               sign_kept=sum(sign(f$beta)==sign(z$beta_adj)),adjusted_nominal=sum(z$pvalue_adj<.05))
  }))
  lab$save(sensitivity,"adjustment")
  rep <- tab(27)
  rep <- rep[!is.na(rep$n),]
  stopifnot(!anyDuplicated(rep[1:4]),all(rep$se>0))
  rep$lo <- rep$beta-qnorm(.975)*rep$se
  rep$hi <- rep$beta+qnorm(.975)*rep$se
  lab$save(rep,"replication")
  figure_pdf(lab,"figures",{
    palette <- c("#086E73","#955436","#655C90","#5D7931","#364D6E")
    time_plot <- function(x,label,ylab) {
      plot(seq_along(x),x,type="o",pch=16,col=palette[1],xaxt="n",
           main=label,xlab="Visit",ylab=ylab)
      axis(1,at=seq_along(x),labels=age,cex.axis=.78)
    }
    par(mfrow=c(2,1),mar=c(3.8,4.8,2.3,1))
    time_plot(sizes$n/1000,"MoBa sample size","N (thousands)")
    time_plot(sizes$conditional,"Conditional signals across visits","Signals")
    points(1:12,sizes$marginal_pass_among_selected,pch=1,col=palette[2],cex=1.25)
    legend("topright","Open circles also pass marginal P < 5e-8",pch=1,col=palette[2],bty="n",cex=.82)
    par(mfrow=c(1,2),mar=c(5.5,4.5,3,1.5))
    lab14 <- c(age,"10y*","Adult")
    plot(1:14,h[[2]],pch=16,ylim=c(0,.5),xaxt="n",xlab="",ylab="Estimate +/- SE",
         col=palette[1],main="SNP heritability")
    segments(1:14,h[[2]]-h[[3]],1:14,h[[2]]+h[[3]],col=palette[1])
    axis(1,1:14,lab14,las=2)
    mtext("*UKB age 10 proxy",side=1,line=3.7)
    image(1:14,1:14,r,axes=FALSE,xlab="",ylab="",col=hcl.colors(40,"YlGnBu",rev=TRUE),
          main="Genetic correlation")
    axis(1,1:14,lab14,las=2)
    axis(2,1:14,lab14,las=1)
    text(row(r),col(r),sprintf("%.2f",r),cex=.52,col=ifelse(r>.83,"white","#19303C"))
    par(mfrow=c(2,1),mar=c(3.4,4.5,2.4,1.6))
    v <- variance[variance$Sex=="All",]
    t <- unique(v[[1]])
    vals <- sapply(unique(v$Cluster),function(z) v$R2[match(paste(t,z),paste(v[[1]],v$Cluster))])
    matplot(vals*100,type="o",lty=1,pch=16,col=palette[1:4],xaxt="n",xlab="",
            ylab="R-squared (%)",main="ALSPAC | visit and cluster")
    axis(1,seq_along(t),t,cex.axis=.69)
    legend("topleft",unique(v$Cluster),col=palette[1:4],lty=1,bty="n",horiz=TRUE,cex=.82)
    for(cohort in c("ALSPAC","MoBa")) {
      d <- score[score$Cohort==cohort & score$Sex %in% c("All","Both"),]
      plot(d$R2*100,type="o",pch=16,col=palette[1],xaxt="n",main=paste(cohort,"| adult PGS"),
           ylab="R-squared (%)",xlab="")
      axis(1,seq_len(nrow(d)),if(cohort=="ALSPAC") t else age,cex.axis=.68)
    }
    time_plot(gaps$difference_cm[1:12],"Difference between top and bottom deciles","Difference (cm)")
    lines(1:12,gaps$difference_cm[13:24],col=palette[2],type="o",pch=17)
    legend("topleft",c("Girls","Boys"),col=palette[1:2],lty=1,pch=c(16,17),bty="n",horiz=TRUE)
    matplot(mat*100,type="o",lty=1,pch=16,col=palette,xaxt="n",xlab="",ylab="R-squared (%)",
            main="MoBa | five sets of predictors (all include sex)")
    axis(1,1:12,age)
    legend("topleft",c("PGS + parents","Parents","Mother","Father","PGS"),
           col=palette,lty=1,cex=.79,bty="n",ncol=2)
    barplot(terms$FDR_below_05,main="Enrichment among reported terms",col=rep(palette[1:2],each=3),
            names.arg=paste0("S",terms$table),border=NA,ylab="FDR < 0.05")
    par(mfrow=c(1,1),mar=c(4.5,12,3,1))
    u <- rep[rep[[2]]=="Childhood PRS",]
    label <- paste(u[[1]],ifelse(startsWith(u$Cohort,"HOL"),"HOLBAEK",u$Cohort),u[[4]])
    y <- rev(seq_len(nrow(u)))
    plot(u$beta,y,pch=16,xlim=range(u$lo,u$hi),yaxt="n",ylab="",xlab="Beta and pointwise 95% interval",
         main="Childhood PGS | different cohorts and ages",col=palette[1])
    segments(u$lo,y,u$hi,y,col=palette[1])
    abline(v=0,lty=2)
    axis(2,y,label,cex.axis=.8,tick=FALSE)
    par(mfrow=c(1,2),mar=c(4.3,4.4,2.5,1))
    for(j in c("32","33")) {
      d <- fits[[j]]
      plot(d$beta,-log10(d$pvalue),pch=16,col=ifelse(d$bh<.05,palette[2],"#90ABB4"),cex=.7,
           xlab="Beta",ylab="-log10(P)",main=if(j=="32") "Mass spectrometry" else "Olink")
      legend("topright",paste(sum(d$bh<.05),"BH discoveries"),pch=16,col=palette[2],bty="n")
    }
  },width=11,height=6.5)
  obs <- c(visits=nrow(sizes),conditional=sum(lead),marginal=sum(marginal),
           representative=nrow(independent),clusters=unname(labs$Freq),outside=sum(abs(r)>1)/2,
           decile_means=nrow(mean_data),models=nrow(models),terms=sum(terms$terms),
           child_adult_tests=nrow(rep),MS=sensitivity$proteins[1],Olink=sensitivity$proteins[2],
           sign_kept=sum(sensitivity$sign_kept),nominal_after_adjustment=sum(sensitivity$adjusted_nominal))
  target <- c(visits=12,conditional=548,marginal=538,representative=179,clusters=c(60,71,48),
              outside=2,decile_means=48,models=60,terms=174,child_adult_tests=24,MS=82,Olink=16,
              sign_kept=98,nominal_after_adjustment=88)
  lab$finish(obs,target)
})
