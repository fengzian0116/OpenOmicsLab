# Fresh model fits. All participants are de-identified within the exercise.
# 独立拟合。只有汇总信息可以从本练习输出。
lou_deseq <- function(z,lab) {
  v <- z$counts
  stopifnot(nrow(v)==60708,ncol(v)==130,sum(v)==4072062610)
  cases <- z$group=="MD"
  # For follow-up comparisons, screen by the sum across 90 cases before splitting.
  # 两个病例内对比先在 90 例中按总计数 > 90 筛行，再在实际对比中剔除全零行。
  within_case <- rowSums(v[,cases])>sum(cases)
  stopifnot(sum(within_case)==27219)
  results <- lapply(1:3,function(i) {
    if(i==1) {
      x <- v
      positive <- cases
    } else {
      use <- cases
      if(i==2) use[cases] <- z$follow$month12[cases]!=0
      x <- v[within_case,use]
      positive <- if(i==2) z$follow$month12[use]<0 else z$follow$episode[use]=="+"
    }
    x <- x[rowSums(x)>0,,drop=FALSE]
    annotation <- data.frame(condition=factor(ifelse(positive,"yes","no"),levels=c("no","yes")),
                             row.names=colnames(x))
    stopifnot(identical(colnames(x),rownames(annotation)),!anyNA(annotation))
    # Keep the default independent filter at alpha=.1, then apply the paper's .05 decision rule.
    # 独立过滤沿用 results() 默认目标 alpha=.1，最终按校正 P < .05 筛选。
    model <- DESeq2::DESeqDataSetFromMatrix(x,annotation,design=~condition)
    model <- DESeq2::DESeq(model,quiet=TRUE)
    d <- as.data.frame(DESeq2::results(model,contrast=c("condition","yes","no"),alpha=.1))
    ref <- lab$read(7,c(2,5,8)[i])
    # Never drop the pseudoautosomal suffix. Truncating at the first underscore creates six collisions.
    # 保留 _PAR_Y 后缀。首次遇到下划线就截断会把不同基因合并。
    key <- sub("^(ENSG[0-9]+(_PAR_Y)?).*","\\1",ref[[1]],perl=TRUE)
    stopifnot(!anyDuplicated(key),setequal(key,rownames(d)))
    d <- d[match(key,rownames(d)),]
    delta <- function(field) {
      a <- d[[field]]
      b <- ref[[field]]
      stopifnot(identical(is.na(a),is.na(b)))
      max(abs(a-b),na.rm=TRUE)
    }
    pass <- is.finite(d$padj) & d$padj<.05 & abs(d$log2FoldChange)>log2(1.5)
    down <- pass & d$log2FoldChange<0
    up <- pass & d$log2FoldChange>0
    result <- data.frame(contrast=c("Case vs control","Worse vs improved","Episode vs none")[i],
                         positive=sum(positive),negative=sum(!positive),genes=nrow(d),
                         eligible=sum(is.finite(d$padj)),BH05=sum(d$padj<.05,na.rm=TRUE),
                         up=sum(up),down=sum(down),max_lfc=delta("log2FoldChange"),
                         max_se=delta("lfcSE"),max_p=delta("pvalue"),max_bh=delta("padj"),
                         changed=sum((up!=(ref$sig_fc1.5 %in% "Up")) | (down!=(ref$sig_fc1.5 %in% "Down"))))
    # Compare direction and scale without exporting participant rows.
    # 仅保留绘图所需的特征级统计量。
    list(table=result,effect=d$log2FoldChange,score=-log10(d$padj),selected=pass)
  })
  summary <- do.call(rbind,lapply(results,"[[","table"))
  lab$save(summary,"deseq")
  stopifnot(all(summary$changed==0),all(summary$max_lfc<1e-6),all(summary$max_p<1e-4),
            all(summary$max_bh<1e-4),all(summary$max_se<1e-5))
  list(table=summary,results=results)
}

# Independently refit the disclosed seven-variable model in R and measure seed sensitivity.
# 用公开的七个特征在 R 中独立重拟合。保留所有种子的结果，不能挑最好的报。
lou_forest <- function(lab) {
  mat <- lab$read_source("fig2A_235Features")
  labels <- as.integer(mat[-1,2])
  keys <- mat[-1,1]
  seven <- lab$read_source("fig2B")[-1,1]
  ix <- match(seven,unlist(mat[1,],use.names=FALSE))
  stopifnot(length(seven)==7L,!anyNA(ix),!anyDuplicated(ix),sum(labels==1)==90)
  train <- matrix(as.numeric(as.matrix(mat[-1,ix])),ncol=7)
  scored <- lab$read(9,"Omics")
  test_keys <- scored[[1]]
  stopifnot(nrow(scored)==48L,!anyDuplicated(test_keys),!any(test_keys %in% keys))
  # Study-specific scaling. It uses the distribution of the validation batch. It is not deployable.
  # 遵循研究的数据变换，在验证批次内部计算极值。不能直接用于未来单例。
  scale01 <- function(x) {
    stopifnot(all(is.finite(x)),diff(range(x))>0)
    (x-min(x))/diff(range(x))
  }
  m <- lab$read(6,"Validation_Metabolites")
  mr <- match(seven[-1],m[[2]])
  stopifnot(!anyNA(mr),all(test_keys %in% names(m)))
  metabolites <- apply(as.matrix(m[mr,test_keys]),1,scale01)
  # Upper-quartile library normalization and log-CPM. Keep the 48 matched samples only.
  # 只读所需样本，先上四分位标准化，再对 CPM 加一取 log2。
  header <- names(lab$read(6,"Validation_Genes",n_max=1))
  types <- ifelse(header %in% test_keys,"numeric","skip")
  types[1] <- "text"
  r <- lab$read(6,"Validation_Genes",col_types=types)
  stopifnot(!anyDuplicated(r[[1]]),setequal(names(r)[-1],test_keys))
  x <- as.matrix(r[test_keys])
  rownames(x) <- r[[1]]
  x <- x[rowSums(x)>length(test_keys),]
  stopifnot(nrow(x)==24606L,all(x>=0),!anyNA(x))
  expr <- edgeR::calcNormFactors(edgeR::DGEList(counts=x),method="upperquartile")
  g <- sub("_.*$","",seven[1])
  # For one gene, z-standardization before min-max gives exactly the same min-max values.
  # 对同一基因先做 Z 标准化再做极差缩放，与直接极差缩放等价。
  rna <- scale01(log2(1+edgeR::cpm(expr)[g,]))
  test <- cbind(rna,metabolites)
  stopifnot(all(train>=0 & train<=1),all(test>=0 & test<=1),nrow(test)==length(test_keys))
  colnames(train) <- colnames(test) <- paste0("feature",1:7)
  # This additional R implementation fixes the panel. It does not reconstruct upstream selection.
  # 七个特征预先固定。未在这一步重新运行所有特征选择。
  outcome <- factor(labels,levels=0:1)
  estimates <- do.call(rbind,lapply(c(42L,101L,202L,303L,404L),function(seed) {
    fit <- ranger::ranger(x=train,y=outcome,probability=TRUE,num.trees=100L,mtry=2L,
                          max.depth=5L,min.node.size=1L,splitrule="gini",seed=seed,num.threads=1L)
    pred <- predict(fit,data=test,num.threads=1L)$predictions[,"1"]
    data.frame(seed,AUC=lou_auc(scored$Actual,pred),correct=sum((pred>=.5)==scored$Actual),
               mean_abs_score_difference=mean(abs(pred-scored$Score)))
  }))
  lab$save(estimates,"forest_sensitivity")
  estimates
}

# An independent PAM consensus check at fixed k=2. No clinical endpoint is used in clustering.
# 固定 k=2 的独立 PAM 共识聚类。结局不参与分簇，只用来做事后比较。
lou_consensus <- function(lab,repeats=1000L) {
  tab <- lou_matrix(lab$read(5,"Discovery_Proteins",col_names=FALSE,col_types="text",
                             .name_repair="minimal"))
  labels <- lab$read(10,"Cluster result")
  names <- gsub("-2|_1|_2","",sub("^PT","P",colnames(tab$x)))
  idx <- match(labels[[1]],names)
  stopifnot(!anyNA(idx),!anyDuplicated(idx),all(tab$group[idx]=="MD"))
  x <- lou_fill(tab$x[rowMeans(is.na(tab$x))<=.5,idx],2)
  cv <- apply(x,1,sd)/rowMeans(x)
  supplied <- lab$read(10,1)[[1]]
  stopifnot(setequal(rownames(x)[cv>=quantile(cv,.80)],supplied))
  ari <- function(a,b) {
    n <- table(a,b)
    pairs <- sum(choose(n,2))
    r <- sum(choose(rowSums(n),2))
    c <- sum(choose(colSums(n),2))
    expect <- r*c/choose(sum(n),2)
    (pairs-expect)/((r+c)/2-expect)
  }
  consensus <- function(fraction) {
    retain <- cv>=quantile(cv,1-fraction)
    distances <- as.matrix(dist(t(x[retain,])))
    n <- ncol(x)
    same <- together <- matrix(0,n,n)
    set.seed(20261213)
    for(i in seq_len(repeats)) {
      j <- sort(sample.int(n,floor(.8*n),replace=FALSE))
      cl <- cluster::pam(as.dist(distances[j,j]),k=2,diss=TRUE,cluster.only=TRUE)
      together[j,j] <- together[j,j]+1
      same[j,j] <- same[j,j]+outer(cl,cl,"==")
    }
    stopifnot(all(together>0))
    co <- same/together
    k <- cutree(hclust(as.dist(1-co),method="average"),k=2)
    data.frame(top_fraction=fraction,features=sum(retain),repeats,
               smaller=min(table(k)),larger=max(table(k)),ARI=ari(k,labels[[2]]),
               mean_ambiguity=mean(co[upper.tri(co)]>.1 & co[upper.tri(co)]<.9))
  }
  summary <- do.call(rbind,lapply(c(.15,.20,.80),consensus))
  lab$save(summary,"cluster_sensitivity")
  summary
}
