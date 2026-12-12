# Metrics for two partitions. No relabeling is required. 无需用编号一一配对。
partition_scores <- function(a,b) {
  stopifnot(length(a)==length(b),length(a)>1L,!anyNA(a),!anyNA(b))
  tab <- table(as.character(a),as.character(b))
  r <- rowSums(tab)
  c <- colSums(tab)
  n <- sum(tab)
  # Remove pairs that agree by chance under fixed margins. 固定边际，扣除随机期望。
  pairs <- function(x) sum(x*(x-1)/2)
  expected <- pairs(r)*pairs(c)/pairs(n)
  scale <- (pairs(r)+pairs(c))/2
  ari <- if(scale==expected) 1 else (pairs(tab)-expected)/(scale-expected)
  # Mutual information. Ignore zero cells because 0 log(0) has limit zero.
  # 对数用自然底，零频格的贡献取极限 0。
  keep <- tab>0
  mi <- sum(tab[keep]/n*log(tab[keep]*n/outer(r,c)[keep]))
  entropy <- function(x) -sum((x/n)*log(x/n))
  # aricode uses a maximum-entropy denominator. Compare the arithmetic-mean variant.
  # 分母选择会改变结果。两者都保存，明确报告采用的约定。
  h <- max(entropy(r),entropy(c))
  h_mean <- (entropy(r)+entropy(c))/2
  # Expected MI under random label permutations with fixed cluster sizes.
  # 固定每个簇大小。每个格子的人数服从超几何分布，逐格累加期望。
  emi <- 0
  for(i in r) for(j in c) {
    count <- seq.int(max(1,i+j-n),min(i,j))
    mass <- dhyper(count, i, n-i, j)
    emi <- emi + sum(mass*count/n*log(count*n/(i*j)))
  }
  nmi <- if(h==0) 1 else mi/h
  ami <- if(abs(h-emi)<1e-12) 1 else (mi-emi)/(h-emi)
  c(ARI=ari,AMI=ami,NMI=nmi,
    AMI_mean=if(abs(h_mean-emi)<1e-12) 1 else (mi-emi)/(h_mean-emi),
    NMI_mean=if(h_mean==0) 1 else mi/h_mean)
}

star_labels <- function(fig,out) {
  # Small invariance tests verify the implementation. 同一个分区改编号不改变指标。
  x <- c(1,1,2,2)
  stopifnot(all(abs(partition_scores(x,3-x)-1)<1e-12),
            abs(partition_scores(x,c(1,2,1,2))[["ARI"]]+.5)<1e-12,
            inherits(try(partition_scores(x,c(1,NA,1,2)),silent=TRUE),"try-error"))
  draw <- function(dat,file) {
    pdf(file,width=10,height=8,useDingbats=FALSE)
    on.exit(dev.off())
    par(mfrow=c(2,2),mar=c(1,1,2.5,1))
    for(i in 4:7) {
      # Arbitrary cluster IDs. Compare boundaries, never match groups by color.
      # 颜色仅区分同一图内的类别，跨图看边界。
      fac <- factor(dat[[i]])
      pal <- grDevices::hcl.colors(nlevels(fac),"Dynamic")
      plot(dat$x,-dat$y,asp=1,pch=16,cex=if(nrow(dat)<10000) .52 else .26,
           col=pal[as.integer(fac)],axes=FALSE,xlab="",ylab="",main=names(dat)[i])
    }
  }
  score <- function(dat,panel,subset) {
    stopifnot(!anyNA(dat), !anyDuplicated(dat[[1]]))
    z <- do.call(rbind,lapply(5:7,function(i) {
      t <- partition_scores(dat[[4]],dat[[i]])
      if (requireNamespace("aricode",quietly=TRUE) && requireNamespace("mclust",quietly=TRUE)) {
        a <- as.integer(factor(dat[[4]]))
        b <- as.integer(factor(dat[[i]]))
        pkg <- c(mclust::adjustedRandIndex(a,b),aricode::AMI(a,b),aricode::NMI(a,b,variant="max"))
        stopifnot(max(abs(t[1:3]-pkg))<1e-7)
      }
      data.frame(panel=panel,subset=subset,method=names(dat)[i],n=nrow(dat),
                 n_reference=length(unique(dat[[4]])),n_clusters=length(unique(dat[[i]])),
                 ARI=t[[1]], AMI=t[[2]],NMI=t[[3]],AMI_mean=t[[4]],NMI_mean=t[[5]])
    }))
    z
  }
  # 4 and 5. Use original two bounding boxes to quantify local changes.
  # 在原作者框选的两个区域内单独计算。区域由作者选择，不能视为独立验证集。
  result <- lapply(c("4","5"),function(p) {
    dat <- fig(p,if(p=="4") "A14:G3653" else "A14:G19430")
    stopifnot(nrow(dat)==if(p=="4") 3639L else 19416L)
    draw(dat,file.path(out,paste0("domains_",p,".pdf")))
    full <- score(dat,p,"all")
    sub <- lapply(c(upper="A4:D5",lower="A9:D10"),function(region){
      bounds <- as.numeric(fig(p,region)[1,])
      selected <- dat$x>=bounds[1] & dat$x<=bounds[2] & dat$y>=bounds[3] & dat$y<=bounds[4]
      stopifnot(sum(selected)>1)
      score(dat[selected,],p,if(region=="A4:D5") "upper" else "lower")
    })
    # The literal string "NA" is a missing annotation. Low quality is a named class.
    # 保留全量结果，并分别报告去掉未标注点或去掉低质量类别的敏感性结果。
    alt <- if (p=="4") {
      stopifnot(sum(dat[[4]]=="NA")==28L)
      score(dat[dat[[4]]!="NA",],p,"annotated")
    } else score(dat[dat[[4]]!="Low quality",],p,"drop_low_quality")
    if(p=="4"){
      lab <- fig("6c","A15:F3654")
      stopifnot(!anyDuplicated(lab[[1]]),setequal(dat[[1]],lab[[1]]))
      lab <- lab[match(dat[[1]],lab[[1]]),]
      stopifnot(all(dat[[4]]==lab[[4]]), all(dat[[5]]==lab[[6]]))
      cross <- as.data.frame(table(reference=lab[[4]],predicted=lab[[5]]))
      save_table(cross,"labels_crosswalk",out)
    }
    rbind(full,sub$upper,sub$lower,alt)
  })
  metrics <- do.call(rbind,result)
  save_table(metrics,"partition_scores",out)
  print(subset(metrics, (panel=="4" & subset=="annotated") | (panel=="5" & subset=="all")))
  invisible(metrics)
}
