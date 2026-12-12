# Barente et al. SD9–17. A trait-specific denominator is needed for relative performance.
# 同一结局的 UKB 未筛选测试成绩才可以当作相对表现的分母。
bar_key <- function(z,columns=c("traits","cohort","platform","cutoff"))do.call(paste,z[columns])
bar_relative <- function(d,base){
  stopifnot(!anyDuplicated(base$traits),all(base$prediction_accuracy>0),
            all(base$cohort=="UKB.test" & base$cutoff==-1))
  d$denominator <- base$prediction_accuracy[match(d$traits,base$traits)]
  d$relative <- d$prediction_accuracy/d$denominator
  d
}
bar_peak <- function(d){
  # Deterministic rule for a tie. An observed peak in held-out outcomes is exploratory.
  # 最高分并列时取较小阈值，验证集上事后选出的峰只能用于探索。
  groups <- split(d,bar_key(d,c("traits","cohort","platform")))
  ans <- do.call(rbind,lapply(groups,function(x) {
    ordered <- order(-x$prediction_accuracy,x$cutoff)
    x[ordered[1],]
  }))
  rownames(ans) <- NULL
  ans
}
bar_models <- function(lab,sdtab){
  pheno <- sdtab(9)
  binary <- !is.na(pheno$N_cases)
  stopifnot(all(pheno$N[binary]==(pheno$N_cases+pheno$N_controls)[binary]))
  available <- sdtab(10)
  cutoffs <- as.numeric(sub(" .*","",available[[1]]))
  reference <- sdtab(13)
  sparsity <- do.call(rbind,lapply(1:2,function(i){
    w <- sdtab(10+i)
    stopifnot(!anyDuplicated(w[c("phenotype","cutoff","OlinkID_3072")]),
              all(is.finite(w$weight) & w$weight!=0))
    # Count all nonzero fitted coefficients from the weight files. SD13 contains two blocks.
    # 按性状与阈值从系数表数非零项，与附表 13 的两块矩阵逐格核对。
    freq <- table(w$phenotype,w$cutoff)
    columns <- if(i==1)2:12 else 13:22
    traits <- reference[[1]][-1]
    levels <- as.numeric(reference[1,columns])
    row <- freq[traits,match(levels,as.numeric(colnames(freq))),drop=FALSE]
    supplied <- matrix(as.numeric(as.matrix(reference[-1,columns])),nrow=length(traits))
    stopifnot(all(row==supplied))
    summary <- expand.grid(trait=traits,cutoff=levels,stringsAsFactors=FALSE)
    summary$selected <- as.vector(row)
    summary$eligible <- available[[2]][match(summary$cutoff,cutoffs)]
    summary$strategy <- if(i==1)"filtered" else "random"
    summary$share <- summary$selected/summary$eligible
    stopifnot(all(summary$share>0 & summary$share<=1))
    summary
  }))
  lab$save(sparsity,"fig3-nonzero")
  full <- sdtab(14)
  random <- sdtab(15)
  within <- sdtab(16)
  late <- sdtab(17)
  for(z in list(full,random,within,late)){
    stopifnot(!anyDuplicated(bar_key(z)),!anyNA(z),all(z$cutoff %in% cutoffs),
              all(is.finite(z[[4]])))
  }
  # Align by keys even when two sheets appear to have the same row order.
  # 即使工作表看似同序，也要按复合键匹配。
  base <- full[full$cutoff==-1 & full$cohort=="UKB.test",]
  full <- bar_relative(full,base)
  early <- full[full$cohort %in% c("FinnGen","G&H"),]
  late <- bar_relative(late,base)
  compare <- match(bar_key(early),bar_key(late))
  stopifnot(!anyNA(compare),nrow(early)==nrow(late))
  late <- late[compare,]
  stopifnot(all(early$prediction_accuracy[early$cutoff==-1]==late$prediction_accuracy[late$cutoff==-1]))
  j <- match(bar_key(random),bar_key(full))
  stopifnot(!anyNA(j))
  random$gain_of_filter <- full$prediction_accuracy[j]-random$prediction_accuracy
  lab$save(random,"fig3-filter-vs-random")
  # Count possible denominators before summarizing. First within each cohort, then by platform.
  # 汇总之前先数能匹配的分母，防止静默丢掉性状。
  keys <- early[early$cutoff==-1 & early$platform=="olink",c("traits","cohort","denominator")]
  keys$in_SD9 <- paste(keys$cohort,keys$traits) %in% paste(pheno$Cohort,toupper(pheno$Phenotype))
  keys$in_UKB_test <- !is.na(keys$denominator)
  stopifnot(all(keys$in_SD9))
  lab$save(keys,"fig3-denominators")
  summarize <- function(z){
    do.call(rbind,lapply(split(z,bar_key(z,c("cohort","platform","cutoff"))),function(g){
      r <- g$relative[is.finite(g$relative)]
      data.frame(g[1,c("cohort","platform","cutoff")],available=nrow(g),used=length(r),
                 mean_ratio=mean(r),sd_ratio=sd(r),median_ratio=median(r),
                 decline_pct=100*(1-mean(r)))
    }))
  }
  tbl <- summarize(full)
  lab$save(tbl,"fig3-relative")
  lab$save(full[full$traits %in% c("AGE","BMI","I10"),],"fig4-curves")
  # SD16 labels training and two testing curves. Compare on matched thresholds.
  # 附表 16 在每个队列、结局和阈值内配对训练与测试表现。
  id <- function(z) bar_key(z,c("traits","cohort","cutoff"))
  gap <- within[within$platform=="soma.train",c("traits","cohort","cutoff","R2")]
  names(gap)[4] <- "train"
  for(p in c("soma.test","olink.test")){
    v <- within[within$platform==p,]
    gap[[p]] <- v$R2[match(id(gap),id(v))]
  }
  gap$within_gap <- gap$train-gap$soma.test
  gap$cross_gap <- gap$train-gap$olink.test
  stopifnot(!anyNA(gap))
  lab$save(gap,"fig5-train-test")
  peaks <- rbind(transform(bar_peak(early),strategy="filter_first"),
                 transform(bar_peak(late),strategy="fit_first"))
  lab$save(peaks,"fig6-observed-peaks")
  lab$save(aggregate(relative~platform+strategy,peaks,
    function(x)c(n=length(x),mean=mean(x),sd=sd(x))),"fig6-relative-at-peaks")
  # New diagnostic. Freeze a cutoff using one external cohort, inspect the other.
  # 新增练习。用一个队列选定阈值，在另一队列照搬，和事后最高点比较。
  paired <- do.call(rbind,lapply(split(peaks,bar_key(peaks,c("strategy","platform","traits"))),function(y){
    if(nrow(y)!=2) return(NULL)
    z <- if(y$strategy[1]=="filter_first") early else late
    target <- y
    target$cutoff <- rev(y$cutoff)
    value <- z$prediction_accuracy[match(bar_key(target),bar_key(z))]
    data.frame(y,chosen_elsewhere=target$cutoff,at_frozen_cutoff=value,
               apparent_advantage=y$prediction_accuracy-value)
  }))
  stopifnot(all(paired$apparent_advantage>=0))
  lab$save(paired,"fig6-frozen-cutoff")
  bar_effects(lab,early,late,random)
  list(full=full,early=early,late=late,summary=tbl,peaks=peaks,paired=paired,keys=keys,
       gap=gap,nonzero=sparsity,random_wins=sum(random$gain_of_filter>0))
}

bar_pratt <- function(d){
  stopifnot(length(d)>0,all(is.finite(d)))
  # Rank all absolute differences including zero. Only nonzero ranks can exchange signs.
  # 零差也参与绝对值排序，只有非零差的秩可以变号。乘 2 以保留半秩。
  r <- as.integer(2*rank(abs(d)))
  obs <- sum(r[d>0])
  dist <- 1
  for(w in r[d!=0]) {
    pad <- numeric(w)
    dist <- (c(dist,pad)+c(pad,dist))/2
  }
  events <- seq_along(dist)-1L
  center <- (length(dist)-1)/2
  sum(dist[abs(events-center)>=abs(obs-center)])
}

bar_effects <- function(lab,early,late,random){
  key <- function(x)bar_key(x,c("traits","cohort","platform"))
  early_best <- bar_peak(early)
  late_best <- bar_peak(late)
  base <- early[early$cutoff==-1,]
  # For a percentage change, divide by the comparator on that same trait and cohort.
  # 每个性状、队列和平台都使用自己的比较对象作分母。
  summarize <- function(label,a,b){
    stopifnot(length(a)==length(b),all(is.finite(a)),all(b>0))
    x <- (a-b)/b
    data.frame(contrast=label,n=length(x),zeros=sum(x==0),
      mean_percent=100*mean(x),p_exact=bar_pratt(x),
      p_normal_no_correction=if(any(x==0)) NA_real_ else
        wilcox.test(x,exact=FALSE,correct=FALSE)$p.value)
  }
  filtered <- early_best[early_best$platform=="soma",]
  matched <- base$prediction_accuracy[match(key(filtered),key(base))]
  tests <- summarize("soma_peak_vs_all",filtered$prediction_accuracy,matched)
  for(assay in c("olink","soma")){
    a <- early_best[early_best$platform==assay,]
    b <- late_best$prediction_accuracy[match(key(a),key(late_best))]
    tests <- rbind(tests,summarize(paste0(assay,"_filter_first_vs_fit_first"),a$prediction_accuracy,b))
  }
  # Repeated cutoffs within a trait are dependent. These checks replicate the stated summaries.
  # 同一性状的多个阈值彼此相关，以下只复核报告数值。
  r <- random[random$platform=="soma",]
  direct <- early$prediction_accuracy[match(bar_key(r),bar_key(early))]
  baseline <- base$prediction_accuracy[match(key(r),key(base))]
  tests <- rbind(tests,summarize("soma_random_vs_filtered",r$prediction_accuracy,direct),
    summarize("soma_filter_vs_all",direct,baseline),
    summarize("soma_random_vs_all",r$prediction_accuracy,baseline))
  lab$save(tests,"fig3-6-paired-effects")
  stopifnot(max(abs(tests$mean_percent[1:4]-c(10.9078,.7431,2.9950,-13.1381)))<.001,
    all(abs(tests$p_exact[1:3]/c(9.5e-7,.058,8.5e-4)-1)<.01),
    abs(tests$p_normal_no_correction[4]/1.7e-27-1)<.02)
  # First average relative changes within each trait-cohort as a grouping sensitivity check.
  # 先按性状和队列汇总每个阈值的相对变化，再把 21 个均值当作描述单位。
  by_unit <- aggregate(change~traits+cohort,
    transform(r,change=(prediction_accuracy-direct)/direct),mean)
  lab$save(by_unit,"fig3-random-collapsed")
  by_unit
}
