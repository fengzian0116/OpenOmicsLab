# Independent arithmetic using the 11 supplementary workbooks.
# 逐项核验均值、排名及敏感性。不会联网调用模型，也不产生推理费用。
star_supplement <- function(fig, metrics, main_tab, out) {
  sup <- function(panel, cells=NULL) {
    n <- sub("[a-z]$","",panel)
    f <- file.path(out,paste0("Supplementary Figure ",n,".xlsx"))
    as.data.frame(readxl::read_excel(f,paste("Supplementary Figure",panel),range=cells,skip=2))
  }
  check_mean <- function(s,r1,r2) {
    expected <- sup(s,r1)
    values <- sup(s,r2)
    stopifnot(!anyDuplicated(values[1:2]),all(table(values[[2]])==6L))
    avg <- tapply(values[[3]],values[[2]],mean)
    y <- as.numeric(avg[as.character(expected[[1]])])
    stopifnot(max(abs(y-expected[[2]]))<1e-9)
    data.frame(panel=s,setting=as.character(expected[[1]]),mean=y)
  }
  settings <- rbind(check_mean("1","A4:B7","A11:C29"),
                    check_mean("2","A4:B9","A13:C43"),
                    do.call(rbind,lapply(c("3c","3d","7a","7b","7c"),function(s)
                      check_mean(s,"A4:B19","A23:C113"))))
  save_table(settings,"additional_benchmarks",out)
  # S3. Recheck both other random-recall references as well as the two rankings.
  alt_recall <- do.call(rbind,lapply(c("3a","3b"),function(s) {
    ref <- sup(s,"A4:J9")
    vals <- sup(s,"A13:C25013")
    do.call(rbind,lapply(1:5,function(k) {
      y <- vals[vals$k==k,3]
      t <- t.test(y,mu=ref[k,2])
      stopifnot(length(y)==5000L,abs(mean(y)-ref[k,3])<1e-10,abs(t$statistic-ref[k,6])<1e-7)
      data.frame(panel=s,k=k,observed=ref[k,2],mean=mean(y),
                 tail_p=(1+sum(y>=ref[k,2]-1e-12))/(1+length(y)))
    }))
  }))
  save_table(alt_recall,"additional_recall",out)
  am <- sup("3c","A23:C113")
  nm <- sup("3d","A23:C113")
  ranks <- function(d,s) {
    rank <- sup(s)
    d$recomputed <- ave(-d[[3]],d$Dataset,FUN=function(v)match(v,sort(unique(v))))
    same <- merge(rank,d,by=c("Dataset","Method"))
    stopifnot(nrow(same)==90,all(same$Rank==same$recomputed))
  }
  ranks(am,"3e")
  ranks(nm,"3f")
  # Raw metrics from the labels must agree after a positive linear rescaling.
  # 三个方法不足以还原完整基准的最大最小值。只检验三者的相对间距。
  rescale <- function(x) (x-min(x))/diff(range(x))
  refs <- list(ARI=main_tab,AMI=am,NMI=nm)
  intervals <- do.call(rbind,lapply(c("4","5"),function(p) {
    ds <- if(p=="4") "Human DLPFC" else "Mouse Embryo (SeqFISH)"
    alternatives <- if(p=="4") c("annotated","all") else c("all","drop_low_quality")
    do.call(rbind,lapply(alternatives,function(x) {
      z <- metrics[metrics$panel==p & metrics$subset==x,]
      do.call(rbind,lapply(names(refs),function(m){
        d <- refs[[m]]
        d <- d[d$Dataset==ds,]
        v <- d[match(z$method,d$Method),3]
        data.frame(panel=p,subset=x,metric=m,
                   max_abs_gap=max(abs(rescale(z[[m]])-rescale(v))))
      }))
    }))
  }))
  save_table(intervals,"normalization_check",out)
  print(intervals)
  # S4-6. Confirm that the main keyword grid is contained in the expanded one.
  # 重算已公布的运行记录，不把历史费用作为现行价格。
  main <- fig("6a","A3:C123")
  all <- sup("5")
  words <- merge(main,all,by=c("Dataset","Keyword"))
  stopifnot(nrow(words)==120,nrow(all)==300,
            max(abs(words$Proportion.x-words$Proportion.y))<1e-10)
  share <- aggregate(Proportion~Keyword,all,mean)
  share$in_main <- share$Keyword %in% main$Keyword
  save_table(share[order(-share$Proportion),],"keywords",out)
  cost <- sup("6a","A4:C16")
  time <- sup("6b","A4:C16")
  budget <- merge(cost,time,by=c("Dataset","Mode"))
  names(budget)[3:4] <- c("USD","seconds")
  budget$hours <- budget$seconds/3600
  stopifnot(nrow(budget)==12,all(table(budget$Mode)==6L))
  b <- aggregate(cbind(USD,hours)~Mode,budget,mean)
  save_table(b,"historical_cost",out)
  print(b)
  # S8-11. Repeated palettes and run pairs are not extra independent datasets.
  # 先在数据集内汇总，避免把 30 次运行产生的 435 对比较当独立研究。
  detail <- do.call(rbind,lapply(c("4","8b","8c","8d","9a","9b","9c","10a","10b","11"),function(s){
    d <- sup(s)
    stopifnot(length(unique(d[[1]]))==6L)
    if(s=="10a") stopifnot(all(table(d[[1]])==choose(30,2)))
    if(s=="11") stopifnot(all(table(d[[1]])==15L))
    columns <- if(s=="4") 2:3 else ncol(d)
    do.call(rbind,lapply(columns,function(j){
      do.call(rbind,lapply(split(d[[j]],d[[1]]),function(x) {
        data.frame(panel=s,variable=names(d)[j],n=length(x),mean=mean(x),median=median(x),
                   min=min(x),max=max(x))
      })) |> transform(dataset=sort(unique(d[[1]])))
    }))
  }))
  stopifnot(nrow(sup("8a"))==7L)
  save_table(detail,"robustness_by_dataset",out)
  delta <- sup("10c","A9:B15")[[2]]
  compare <- t.test(delta,mu=0)
  expected <- unlist(sup("10c","A4:G5"),use.names=FALSE)
  verify <- c(mean(delta),compare$conf.int,compare$p.value,length(delta),compare$statistic,compare$parameter)
  stopifnot(max(abs(verify-expected))<1e-9)
  save_table(data.frame(mean=mean(delta),lower=compare$conf.int[1],upper=compare$conf.int[2],
                        p=compare$p.value,n=length(delta)),"difference_interval",out)
  invisible(intervals)
}
