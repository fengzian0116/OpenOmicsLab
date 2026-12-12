if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/li-contrasts.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/li-tables.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/li-validation.R",local=TRUE,encoding="UTF-8")
  # Li et al. (2026). https://doi.org/10.1038/s41467-026-78440-w
  lab <- figure_lab("01-1",c(5,6,7,8,9,10,11))
  fig <- function(k) lab$read(11,paste0("Fig.",k),.name_repair="minimal")
  message("Reading figure data / 读取主图数据")
  a <- fig("1A")
  stopifnot(!anyDuplicated(a$ID),n_distinct(a$disease_level2)==98,
            n_distinct(a$disease_level1)==15)
  demographics <- as.data.frame(table(age_bin=pmin(8,a$age%/%10),sex=a$sex))
  lab$save(demographics,"fig1-demographics")
  c1 <- fig("1C")
  e1 <- fig("1E")
  stopifnot(n_distinct(c1$gene)==500,!anyDuplicated(c1[1:2]),all(table(c1$factor)==500),
            n_distinct(e1$Gene)==32,max(abs(e1$log_expression-log1p(e1$Mean_Expression)))<1e-8)
  lab$save(aggregate(eta_squared~factor,c1,median),"fig1-eta")
  # The nine displayed enrichment hits are a subset, so do not correct only those nine.
  # 这里只显示九个通路结果，不在入选的九行上重做多重校正。
  f1 <- fig("1F")
  stopifnot(nrow(f1)==9,max(abs(f1$Combined.Score+log(f1$P.value)*f1$Odds.Ratio))<.002)
  a2 <- fig("2A")
  contrast <- li_contrasts(lab,a2)
  gsea <- a2[102:nrow(a2),]
  stopifnot(max(abs(log10(as.numeric(gsea[[3]]))+as.numeric(gsea[[5]])))<1e-10)
  lab$save(aggregate(cbind(positive,negative)~term,
    data.frame(term=gsea[[1]],positive=as.numeric(gsea[[2]])>0,
               negative=as.numeric(gsea[[2]])<0),sum),"fig2-gsea")
  b2 <- fig("2B")
  mat <- as.matrix(b2[,-1])
  stopifnot(identical(b2[[1]],colnames(mat)),isSymmetric(unname(mat)),all(diag(mat)==1))
  # Our own ordering of a released similarity matrix. 展示用排序，保留原始相似度。
  tree <- hclust(as.dist(1-mat),method="average")
  enriched <- lab$read(6,1)$spec_category
  cell <- li_cell_tables(lab,fig)
  net <- li_networks(lab,fig)
  shannon <- li_diversity(lab,fig("6E"))
  changed <- sum((shannon$bh_others<.05)!=(shannon$bh_healthy<.05),na.rm=TRUE)

  # Rebuild both summaries from class precision, recall and support.
  # 分别计算各类别等权、按类别人数加权的平均值。
  report <- fig("7A")
  y <- report[1:30,]
  harmonic <- function(p,r) ifelse(p+r==0,0,2*p*r/(p+r))
  stopifnot(max(abs(y[[4]]-harmonic(y$precision,y$recall)))<1e-10)
  macro <- colMeans(y[2:4])
  weighted <- colSums(y[2:4]*y$support)/sum(y$support)
  stopifnot(max(abs(macro-as.numeric(report[32,2:4])),
                abs(weighted-as.numeric(report[33,2:4])),
                abs(weighted[2]-report$recall[31]))<1e-10)
  lab$save(data.frame(metric=names(macro),macro,weighted),"fig7-class-metrics")
  b7 <- fig("7B")
  key <- function(x) paste(x$Disease,sub(" features$","",x$topN))
  for(i in 1:3){
    ref <- lab$read(10,i+1)
    subset <- b7[b7$type==c("transcirpt","protein","transcirpt+protein")[i],]
    j <- match(key(subset),key(ref))
    stopifnot(!anyDuplicated(key(ref)),!anyDuplicated(key(subset)),setequal(key(ref),key(subset)),
              all(subset$BestModel==ref$BestModel[j]),all(subset$Test_Acc==ref$Test_Acc[j]))
  }
  lab$save(aggregate(Test_Acc~type+topN,b7,mean),"fig7-feature-size")
  cd <- fig("7CD")
  labels <- paste(cd$Disease,cd$type)
  stopifnot(!anyDuplicated(cd[c("Disease","type","category")]))
  values <- function(k) cd$scores[match(unique(labels),ifelse(cd$category==k,labels,NA))]
  stopifnot(max(abs(harmonic(values("Precison"),values("Recall"))-values("F1 score")))<1e-10)
  ext <- li_validation(lab,fig("7E"),fig("7F"))
  # Recover mean absolute and signed SHAP values by (feature, condition).
  # 使用特征和分组组成的复合键，不能只用基因名匹配。
  features <- do.call(rbind,lapply(1:2,function(i){
    z <- fig(c("8A","8B")[i])
    v <- lab$read(9,i)
    makekey <- function(d) paste(d[[1]],d[[4]])
    j <- match(makekey(z),makekey(v))
    weight <- as.numeric(z[[2]])
    contribution <- as.numeric(z[[3]])
    stopifnot(!anyDuplicated(makekey(z)),!anyDuplicated(makekey(v)),!anyNA(j),
      nrow(z)==nrow(v),all(table(z[[4]])==10),
      max(abs(weight-as.numeric(v[[2]][j])),abs(contribution-as.numeric(v[[3]][j])))<1e-8,
      all(abs(contribution)<=weight+1e-8))
    times <- table(z[[1]])
    data.frame(layer=c("RNA","protein")[i],listed=nrow(z),unique_features=length(times),
               once=sum(times==1),reused=sum(times>1),largest_recurrence=max(times))
  }))
  lab$save(features,"fig8-signature-reuse")

  # New aggregate plots only. 原创汇总图。点或方块的单位见坐标轴。
  teal <- "#126D71"
  orange <- "#B75226"
  t <- contrast$tab
  figure_pdf(lab,"figures",{
    par(mfrow=c(1,2),mar=c(4.6,4.6,3.8,1.3))
    freq <- xtabs(Freq~sex+age_bin,demographics)
    barplot(freq,border=NA,col=c(teal,"#A1C5CA"),names.arg=c(10*(0:7),"80+"),
            main="1   Age and sex",xlab="Lower age bound (years)",ylab="Participants")
    legend("topright",rownames(freq),fill=c(teal,"#A1C5CA"),bty="n")
    boxplot(eta_squared~factor,c1,names=c("Age","BMI","Status","Sex"),outline=FALSE,
            col="#A1C5CA",main="1   Variance fractions",ylab="Eta squared",xlab="500 selected genes")
    plot(t$down,t$up,pch=16,col=adjustcolor(teal,.7),xlab="Downregulated",ylab="Upregulated",
         main="2   One dot per comparison",xlim=range(c(0,t$up,t$down)),ylim=range(c(0,t$up,t$down)))
    abline(0,1,lty=2,col=orange)
    image(mat[tree$order,rev(tree$order)],col=hcl.colors(40,"YlGnBu",rev=TRUE),
          axes=FALSE,main="2   98-condition similarity",xlab="Average-linkage ordering",
          ylab="Darker means closer")
    r <- cell$paired[order(cell$paired$pearson),]
    par(mar=c(4.5,9,3.5,1))
    plot(r$pearson,seq_len(nrow(r)),xlim=c(-.1,1),pch=16,col=teal,
         ylab="",yaxt="n",xlab="Pearson r across 98 conditions",main="3   Reference agreement")
    axis(2,at=seq_len(nrow(r)),labels=r$cell,cex.axis=.78)
    abline(h=seq_len(nrow(r)),lty=3,col="#E1EBEB")
    points(r$pearson,seq_len(nrow(r)),pch=16,col=teal)
    abline(v=cell$all,lty=2,col=orange)
    par(mar=c(4.6,4.6,3.8,1.3))
    barplot(net$r4$pearson,names.arg=net$r4$module,ylim=c(0,1),border=NA,col=teal,
            main="4   Modules and cell fractions",ylab="Pearson r across conditions",
            xlab="B cells, NK cells and monocytes")
    plot(net$jac$down,net$jac$up,pch=16,col=teal,main="5   Overlap of RNA and protein",
         xlab="Jaccard for decreases",ylab="Jaccard for increases")
    u <- shannon[!is.na(shannon$bh_healthy),]
    discord <- (u$bh_healthy<.05)!=(u$bh_others<.05)
    plot(-log10(u$bh_others),-log10(u$bh_healthy),pch=16,col=ifelse(discord,orange,teal),
         xlab="-log10 BH, versus other groups",ylab="-log10 BH, versus healthy",
         main="6   Changing the comparator")
    abline(h=-log10(.05),v=-log10(.05),lty=2,col="grey50")
    legend("top",c("Changed","Same"),pch=16,col=c(orange,teal),bty="n")
    sel <- ext[ext$features=="selected",]
    full <- ext[ext$features=="all",]
    align <- function(x)paste(x$cohort,x$condition)
    full <- full[match(align(sel),align(full)),]
    plot(full$auc,sel$auc,pch=c(RNA=16,protein=17)[sel$assay],col=teal,xlim=c(.25,1),
         ylim=c(.25,1),xlab="Recomputed AUC, all features",ylab="Recomputed AUC, selected",
         main="7   External classification")
    abline(0,1,lty=2,col=orange)
    legend("bottomright",c("RNA","Protein"),col=teal,pch=c(16,17),bty="n")
    barplot(rbind(features$once,features$reused),col=c(teal,orange),border=NA,ylim=c(0,345),
            main="8   Top-ten features",names.arg=features$layer,ylab="Unique features")
    legend("top",c("One condition","Multiple conditions"),fill=c(teal,orange),bty="n",horiz=TRUE)
  },width=11,height=5.4)
  observed <- c(participants=nrow(a),tested=sum(t$tested),rows=sum(t$hits),up=sum(t$up),
    distinct=contrast$distinct,at_1pct=sum(t$at_one_percent),
    specific=sum(enriched %in% c("enhanced","enriched","group enriched")),
    reactions_pass=cell$metabolic,adjustment_changes=cell$changes,
    modules=net$modules,pairs=net$pairs,diversity=nrow(shannon),comparator_changes=changed,
    multiclass=sum(y$support),binary=nrow(b7),external=nrow(ext),auc_matches=sum(abs(ext$auc_gap)<1e-10),
    RNA=features$unique_features[1],protein=features$unique_features[2])
  lab$finish(observed,c(participants=4444,tested=1424038,rows=465046,up=243399,
    distinct=14924,at_1pct=328294,specific=4266,reactions_pass=257683,adjustment_changes=6,
    modules=21,pairs=3514,diversity=56,comparator_changes=18,multiclass=891,binary=324,
    external=28,auc_matches=26,RNA=264,protein=244))
})
