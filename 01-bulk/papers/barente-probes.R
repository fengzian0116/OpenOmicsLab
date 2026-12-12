# Reconstruct study-by-study comparisons and examine dependence of repeated probe panels.
# 重建图 1 的比较矩阵，再检查同一队列重复提供多个平台组合的影响。
bar_probes <- function(lab,sdtab,ref){
  x <- sdtab(1)
  key <- function(x) paste(x[["Olink ID"]],x[["SomaSeq ID"]])
  pair <- key(x)
  d <- data.frame(pair,study=x$Study,rho=x[[6]])
  d$cohort <- sub("^Kirsher .*","Kirsher",d$study)
  grp <- split(d$rho,d$pair)
  k <- match(names(grp),key(ref))
  stopifnot(!anyNA(k),!anyDuplicated(k),length(grp)==nrow(ref),all(lengths(grp)==ref[[5]][k]))
  med <- vapply(grp,median,numeric(1))
  spread <- vapply(grp,sd,numeric(1))
  n <- tapply(d$cohort,d$pair,n_distinct)[names(grp)]
  pos <- vapply(grp,function(v)all(v>0),logical(1))
  neg <- vapply(grp,function(v)all(v<0),logical(1))
  eligible <- n>=5
  good <- eligible & med>.6 & spread<.2
  strict <- eligible & med>.6 & spread<.1
  stopifnot(max(abs(med-ref[[7]][k]))<1e-10,all(n==ref[[6]][k]),
            all(strict==(ref[[10]][k]=="VERY HIGH QUALITY")),
            all(good==(ref[[10]][k] %in% c("VERY HIGH QUALITY","HIGH QUALITY"))))
  lab$save(data.frame(sd_below=c(.1,.2),article=c(431,757),from_data=c(sum(strict),sum(good))),
           "fig1-quality")
  # One median per observed pair and study to avoid a many-to-many join.
  # 相同探针对和研究有多行时先取中位数，再对齐矩阵，防止多对多连接。
  reduced <- aggregate(rho~pair+study,d,median)
  wide <- matrix(NA_real_,nrow=length(grp),ncol=n_distinct(d$study),
                 dimnames=list(names(grp),sort(unique(d$study))))
  wide[cbind(match(reduced$pair,rownames(wide)),match(reduced$study,colnames(wide)))] <- reduced$rho
  comparisons <- cor(wide,use="pairwise.complete.obs")
  shared <- crossprod(!is.na(wide))
  coverage <- rowSums(!is.na(wide))
  stopifnot(nrow(d)-nrow(reduced)==6,all(diag(comparisons)==1))
  lab$save(as.data.frame(table(comparisons=coverage)),"fig1-coverage")
  idx <- which(upper.tri(comparisons),arr.ind=TRUE)
  lab$save(data.frame(left=colnames(wide)[idx[,1]],right=colnames(wide)[idx[,2]],
    common_pairs=shared[idx],pearson=comparisons[idx]),"fig1-agreement")
  by_cohort <- aggregate(rho~pair+cohort,d,median)
  alt <- tapply(by_cohort$rho,by_cohort$pair,median)[names(grp)]
  stopifnot(!anyNA(alt))
  cuts <- c(.3,.4,.6)
  compare <- do.call(rbind,lapply(cuts,function(t){
    data.frame(cutoff=t,all_rows=sum(med>t),one_vote=sum(alt>t),
               lost=sum(med>t & alt<=t),gained=sum(med<=t & alt>t))
  }))
  lab$save(compare,"fig1-cohort-weighting")
  # Sensitivity to removing one cohort at a time. Restrict to pairs in at least five cohorts.
  # 逐次拿掉一个队列。只比较原先至少由五个队列支持的探针对。
  loo <- do.call(rbind,lapply(unique(d$cohort),function(cohort){
    subset <- d[d$cohort!=cohort,]
    values <- tapply(subset$rho,subset$pair,median)[names(grp)[eligible]]
    stopifnot(!anyNA(values))
    data.frame(excluded=cohort,n=length(values),above_06=sum(values>.6),
               changed=sum((values>.6)!=(med[eligible]>.6)))
  }))
  lab$save(loo,"fig1-leave-one-out")
  normalize <- sdtab(2)
  shift <- normalize[[5]]-normalize[[4]]
  stopifnot(max(abs(shift-normalize[[6]]))<1e-10)
  lab$save(aggregate(shift~Study,transform(normalize,shift=shift),median),"fig1-normalization")
  # Refit the two-component nonparametric mixture, retaining each distinct value above -0.25.
  # 沿用原文分析代码的截取与去重规则。后验较高的成分标签只用于描述。
  set.seed(9090)
  vals <- unique(ref[[7]][ref[[7]]>-.25])
  fit <- mixtools::npEM(vals,mu0=matrix(c(0,.6)),maxiter=200,bw=.01,verb=FALSE)
  means <- apply(fit$posteriors,2,function(w)weighted.mean(vals,w))
  prob <- fit$posteriors[,which.max(means)]
  bounds <- c(max(vals[prob<.5]),min(vals[prob>=.5]))
  stopifnot(all(bounds>.35 & bounds<.4))
  lab$save(data.frame(n=length(vals),low_mean=min(means),high_mean=max(means),
    lower=bounds[1],upper=bounds[2],iterations=length(fit$loglik)),"fig1-mixture")
  rr <- ref[ref[[7]]>.4,]
  lab$save(data.frame(level=c("pairs","Olink","SomaScan"),text=c(1394,1160,1377),
    from_table=c(nrow(rr),n_distinct(rr[[3]]),n_distinct(rr[[4]]))),"fig1-distinct")
  list(r=med,other=alt,mat=comparisons,pairs=length(grp),positive=sum(pos & eligible),
       negative=sum(neg & eligible),strong=sum(strict),high=sum(good),
       one_vote=sum(alt>.6),switched=sum((alt>.6)!=(med>.6)),freq=sum(coverage>=12),
       values=vals,prob=prob)
}

bar_dispersion <- function(lab,sdtab){
  quant <- sdtab(4)
  # An ordered percentile sequence is required before it can be used as a reference.
  # 分位数应单调不减。异常行保留并标记，不猜测缺失的中位数。
  valid <- apply(quant[3:7],1,function(x)all(diff(x)>=0))
  lab$save(data.frame(quant[1:2],ordered=valid,median_equals_p10=quant[[5]]==quant[[3]]),
           "fig2-quantile-audit")
  q <- sdtab(5)
  by_cohort <- do.call(rbind,lapply(split(q,q$cohort),function(z)
    data.frame(cohort=z$cohort[1],records=nrow(z),distinct=nrow(unique(z)),
      pair_keys=nrow(unique(z[1:2])),min_n=min(z$n),max_n=max(z$n))))
  lab$save(by_cohort,"fig2-covariates")
  d <- sdtab(6)
  ref <- sdtab(7)
  # Distinguish the measure inside a probe pair from the across-pair association.
  # 先选探针对内部相关的定义，再跨探针对计算 SD 与相关系数的 Pearson 相关。
  out <- list()
  for(k in c("Pearson","Spearman")) {
    z <- d[d[[4]]==k,]
    r <- z[[3]]
    for(i in 1:2) for(j in 1:3){
      take <- list(rep(TRUE,length(r)),r>.3,r<=.3)[[j]]
      a <- z[[4+i]][take]
      b <- r[take]
      test <- cor.test(a,b,method="pearson")
      row <- (i-1)*3+j
      col <- if(k=="Pearson")3 else 5
      out[[length(out)+1L]] <- data.frame(platform=c("Olink","SomaScan")[i],
        pair_stat=k,subset=ref[[2]][row],pairs=length(a),
        estimate=unname(test$estimate),p=test$p.value,reported=ref[[col]][row],
        reported_p=ref[[col+1]][row],outer_spearman=cor(a,b,method="spearman"))
    }
  }
  audit <- do.call(rbind,out)
  audit$diff <- audit$estimate-audit$reported
  audit$matches <- abs(audit$diff)<=.0005 & abs(log(audit$p/audit$reported_p))<.01
  lab$save(audit,"fig2-dispersion")
  list(violations=sum(!valid),stats=audit,agree=sum(audit$matches))
}
