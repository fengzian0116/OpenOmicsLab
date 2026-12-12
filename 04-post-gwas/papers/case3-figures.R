# Francis et al. 10.1038/s41467-026-79691-3. Figures 1–4 and fine-mapping.
# 从各队列统计量重算逆方差加权合并、可信集合、比例区间和 MR 判断。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("04-3",c(4,6))
  read_tab <- function(i,...) {
    nm <- readxl::excel_sheets(lab$file(4))
    nm <- nm[startsWith(nm,paste0("S",i,"."))]
    stopifnot(length(nm)==1L)
    lab$read(4,nm,skip=if(i %in% c(11:13,22,23,25,40,41)) 2 else 1,
             na=c("","NA"),.name_repair="unique_quiet",...)
  }
  # Fig. 1. Case/control imbalance changes the effective sample size.
  # 病例与对照严重失衡会降低有效样本量。用两组人数重算并核对合并口径。
  cohort <- read_tab(10)
  n <- do.call(rbind,strsplit(gsub(",","",cohort[[4]]),":",fixed=TRUE))
  cases <- as.numeric(n[,1])
  controls <- as.numeric(n[,2])
  effective <- 4/(1/cases+1/controls)
  stopifnot(all(cases+controls==cohort$Ntotal),max(abs(effective-cohort[[5]]))<.05,
            sum(cohort$Ntotal[1:3])==cohort$Ntotal[4])
  lab$save(data.frame(cohort=cohort$Cohort,cases,controls,effective,
                      reported=cohort[[5]],loss=1-effective/cohort$Ntotal),"cohorts")

  # Fig. 2c. Percentages are rounded. Compare presentation-level errors without guessing case counts.
  # 百分数已舍入。仅核查区间与分母，避免从百分数倒推并虚构精确病例数。
  c2 <- lab$read(6,"Fig. 2c",skip=1,.name_repair="minimal")
  pop <- c("EUR","AA","HIS")
  by_age <- do.call(rbind,lapply(1:3,function(i) {
    k <- 2+(i-1)*5
    p <- c2[[k+1]]/100
    se <- 100*sqrt(p*(1-p)/c2[[k]])
    data.frame(cohort=pop[i],age=seq_along(p),n=c2[[k]],percent=100*p,
               estimated_se=se,published_se=c2[[k+2]],low=c2[[k+3]],high=c2[[k+4]])
  }))
  by_age$max_delta <- with(by_age,pmax(abs(percent-1.96*published_se-low),
                                       abs(percent+1.96*published_se-high)))
  stopifnot(max(by_age$max_delta)<.1,max(abs(by_age$estimated_se-by_age$published_se))<.003)
  lab$save(by_age,"by_age")
  summed <- as.numeric(tapply(by_age$n,factor(by_age$cohort,levels=pop),sum))
  lab$save(data.frame(cohort=pop,age_sum=summed,reported=cohort$Ntotal[1:3],
                      difference=summed-cohort$Ntotal[1:3]),"denominators")

  # Fig. 2d. Work back from cohort-specific betas and SE, rather than trusting the meta-analysis column.
  # 从每队列已对齐的效应和标准误重建固定效应分析。仅覆盖已发表位点。
  meta <- function(j) {
    a <- read_tab(j)
    groups <- c(pop,if(j==23) "UKB")
    num <- function(x) {
      z <- trimws(as.character(x))
      z[z %in% c("","NA")] <- NA_character_
      as.numeric(z)
    }
    b <- sapply(a[paste0("BETA_",groups)],num)
    se <- sapply(a[paste0("SE_",groups)],num)
    stopifnot(identical(unname(is.na(b)),unname(is.na(se))),all(se[!is.na(se)]>0),
              all(rowSums(is.finite(se))>=2),!anyDuplicated(a$LocusID))
    w <- 1/se^2
    total <- rowSums(w,na.rm=TRUE)
    fixed <- rowSums(w*b,na.rm=TRUE)/total
    error <- sqrt(1/total)
    q <- rowSums(w*(b-fixed)^2,na.rm=TRUE)
    df <- rowSums(is.finite(se))-1
    # The log tail remains finite even if an extremely small P was printed as zero.
    # 直接算对数尾概率，避免极小的 P 在普通浮点数中下溢为 0。
    lp <- -(log(2)+pnorm(-abs(fixed/error),log.p=TRUE))/log(10)
    result <- data.frame(table=j,id=a$LocusID,chr=a$CHR,bp=a$BP,k=df+1,
                         fixed,error,neglog10_p=lp,heterogeneity=pchisq(q,df,lower.tail=FALSE),
                         beta_diff=fixed-num(a$BETA_FE),se_diff=error-num(a$SE_FE),
                         same_direction=sign(fixed)==sign(num(a$BETA_FE)),flag=a[[9]])
    stopifnot(all(is.finite(lp)),all(result$same_direction),all(lp> -log10(5e-8)))
    result
  }
  pooled <- rbind(meta(22),meta(23))
  lab$save(pooled,"meta")
  # The 240 count spans discovery scans. The joint analysis alone has 230 novelty flags.
  # 新位点数跨越多个发现分析，不能把 240 当作联合分析表中标记的位点数。
  extra <- read_tab(26)
  novel <- sum(pooled$flag[pooled$table==23]==1)
  stopifnot(!anyDuplicated(extra$SNP),!any(extra$SNP %in% read_tab(23)$SNP),
            all(extra[[13]]<5e-8),all(is.na(extra[[14]]) | extra[[14]]>=5e-8))
  lab$save(data.frame(joint=novel,other_analyses=nrow(extra),total=novel+nrow(extra),
                      missing_joint_p=sum(is.na(extra[[14]]))),"novelty")

  # Recalculate all 56 numerators in S25. The supplemental files already orient the effects.
  # 复算 S25 的 56 个计数。使用附表已统一编码的效应，不再人为翻转 BBJ 方向。
  reference <- read_tab(25)
  comparison <- do.call(rbind,lapply(1:4,function(i) {
    j <- c(11,22,22,23)[i]
    d <- read_tab(j)
    first <- as.numeric(d[[c(12,18,18,17)[i]]])
    second <- as.numeric(d[[c(24,53,59,59)[i]]])
    p <- as.numeric(d[[c(27,56,61,61)[i]]])
    stopifnot(identical(is.na(p),is.na(second)),!anyNA(first))
    do.call(rbind,lapply(c(FALSE,TRUE),function(only_new) {
      keep <- !is.na(p) & (!only_new | d[[if(j==11) 6 else 9]]==1)
      n_pass <- vapply(c(.05,.01,.001,1e-5,5e-8),function(t) sum(p[keep]<t),integer(1))
      observed <- c(sum(keep),sum(first[keep]*second[keep]>0),n_pass)
      reported <- as.integer(sub("[ /].*$","",as.character(reference[i,if(only_new) 10:16 else 3:9])))
      data.frame(source=j,replication=if(i<=2) "UKB" else "BBJ",only_new,
                 metric=c("available","concordant","p05","p01","p001","p1e-5","p5e-8"),
                 observed,reported)
    }))
  }))
  lab$save(comparison,"replication")
  stopifnot(all(comparison$observed==comparison$reported))
  lab$save(do.call(rbind,lapply(split(pooled,pooled$table),function(d)
    data.frame(table=d$table[1],loci=nrow(d),flagged=sum(d$flag==1),
               beta_diff_above_1e_minus6=sum(abs(d$beta_diff)>1e-6),
               se_diff_above_1e_minus6=sum(abs(d$se_diff)>1e-6),
               max_abs_beta_diff=max(abs(d$beta_diff)),max_abs_se_diff=max(abs(d$se_diff))))),"meta_errors")

  # A credible set is indexed by region AND component. Check its mass and the last included variant.
  # 同一信号编号可以跨区域重复。联合区域名与编号，检查删去最小概率后是否仍达 95%。
  cs <- do.call(rbind,lapply(14:16,function(j) {
    z <- read_tab(j,col_types=c(rep("guess",6),rep("skip",6)))
    stopifnot(!anyNA(z),all(z$cs_specific_prob>0 & z$cs_specific_prob<=1))
    groups <- split(z$cs_specific_prob,list(z$region,z$cs),drop=TRUE)
    data.frame(cohort=pop[j-13],size=lengths(groups),mass=vapply(groups,sum,numeric(1)),
               last=vapply(groups,min,numeric(1)),maximum=vapply(groups,max,numeric(1)))
  }))
  stopifnot(all(cs$mass>=.95),all(cs$mass<=1+1e-9),all(cs$mass-cs$last<.95))
  lab$save(cs,"credible_sets")
  annotation <- read_tab(30)
  stopifnot(max(abs(annotation$prop/annotation$ref.prop-annotation$enrichment))<1e-10)
  tissue <- read_tab(29)
  tissue$bonf <- p.adjust(tissue$P,"bonferroni")
  lab$save(tissue[c("VARIABLE","P","bonf")],"tissues")

  # Fig. 3. An ancestry-stratified diagnostic, not a rerun of haplotype inference.
  # 比较两种模型的膨胀因子。原始局部祖源和单倍型无法从这些统计量还原。
  inflation <- read_tab(28)[,1:3]
  names(inflation) <- c("chromosome","conventional","tract")
  inflation$change <- inflation$tract-inflation$conventional
  lab$save(inflation,"inflation")
  autosomes <- inflation[match(as.character(1:22),inflation$chromosome),]
  stopifnot(!anyNA(autosomes),which.max(autosomes$conventional)==20)

  # Fig. 4a. Reconstruct Wilson score intervals directly from successes and totals.
  # 用分层病例数和人数计算 Wilson 区间，再交叉核对 R 的无连续性校正得分检验。
  f <- lab$read(6,"Fig. 4a")
  stopifnot(!anyDuplicated(f[1:3]),all(table(f[[1]],f[[2]],f[[3]])==1),
            all(f$n_total>0),all(f$n_mLOY>=0 & f$n_mLOY<=f$n_total))
  z <- qnorm(.975)
  p <- f$n_mLOY/f$n_total
  center <- (p+z^2/(2*f$n_total))/(1+z^2/f$n_total)
  radius <- z*sqrt(p*(1-p)/f$n_total+z^2/(4*f$n_total^2))/(1+z^2/f$n_total)
  lo <- 100*(center-radius)
  hi <- 100*(center+radius)
  ci_check <- vapply(seq_len(nrow(f)),function(i)
    prop.test(f$n_mLOY[i],f$n_total[i],correct=FALSE)$conf.int*100,numeric(2))
  interval_delta <- pmax(abs(hi-f$ci_upper_pct),abs(lo-f$ci_lower_pct))
  stopifnot(max(abs(100*p-f$pct_mLOY))<1e-9,max(abs(rbind(lo,hi)-ci_check))<1e-8,
            sum(interval_delta>1e-8)==2,max(interval_delta)<1e-5)
  strat <- data.frame(decile=f[[1]],age=f[[2]],bmi=f[[3]],n=f$n_total,percent=100*p,lo,hi,
                      max_interval_error_pp=interval_delta)
  lab$save(strat,"wilson")

  # Fig. 4b. Keep all 32 tests in either direction and report each decision separately.
  # 正反向各保留 32 项。逐列记录随机效应 IVW、截距诊断和加权中位数结果。
  mr <- function(i) {
    a <- read_tab(i)
    stopifnot(nrow(a)==32,all(a[[11]]>0),identical(names(a)[c(10,11,12,21,25)],
              c("BETA IVW (RE)","SE IVW (RE)","P IVW (RE)","P EGGER INTERCEPT","P MEDIAN-BASED")))
    p <- 2*pnorm(-abs(a[[10]]/a[[11]]))
    stopifnot(max(abs(p-a[[12]]))<1e-10)
    data.frame(direction=if(i==40) "forward" else "reverse",exposure=a[[2]],outcome=a[[3]],
               nsnp=a[[7]],F_statistic=a[[9]],beta=a[[10]],se=a[[11]],
               lo=a[[10]]-z*a[[11]],hi=a[[10]]+z*a[[11]],p=p,ivw=p<.05/32,
               fixed=a[[15]]<.05/32,Q_p=a[[16]],egger_intercept=a[[21]],median_p=a[[25]],
               retained=p<.05/32 & a[[21]]>.05)
  }
  forward <- mr(40)
  reverse <- mr(41)
  lab$save(rbind(forward,reverse),"mr")
  # Summary-effect statistics are sufficient for these two-sided t tests, not instrument-level re-fitting.
  # 两个暴露，残差自由度为工具数减二。用发布的系数与 SE 复核 t 检验。
  mv <- read_tab(42)
  for(k in c(12,16)) {
    statistic <- mv[[k]]/mv[[k+1]]
    stopifnot(max(abs(2*pt(-abs(statistic),mv$NSNP-2)-mv[[k+3]]))<1e-7)
  }
  both <- mv[mv$Outcome=="mLOY",]
  critical <- qt(.975,both$NSNP-2)
  adjusted <- data.frame(exposure=both[[1]],beta=both[[12]],lo=both[[12]]-critical*both[[13]],
                         hi=both[[12]]+critical*both[[13]],p=both[[15]],
                         F1=both[[8]],F2=both[[9]],Q_p=both[[11]])
  lab$save(adjusted,"adjusted")
  figure_pdf(lab,"figures",{
    cols <- c("#186C78","#A84F25","#736398","#547028")
    par(mfrow=c(1,2),mar=c(4.8,4.4,3.5,1.1))
    plot(c(1,7),range(by_age$low,by_age$high),type="n",xaxt="n",
         xlab="Age group",ylab="mLOY (%)",main="Study groups and age")
    axis(1,1:7,c("<40","40s","50s","60s","70s","80s","90+"),cex.axis=.8)
    for(i in 1:3) {
      a <- by_age[by_age$cohort==pop[i],]
      lines(a$age,a$percent,type="o",pch=16,col=cols[i])
      segments(a$age,a$low,a$age,a$high,col=cols[i])
    }
    legend("topleft",pop,col=cols,lty=1,bty="n")
    boxplot(log10(size)~factor(cohort,levels=pop),data=cs,col=cols[1:3],ylab="log10(set size)",
            main="95% credible sets",xlab="Study group")
    par(mfrow=c(2,1),mar=c(4,5,3,1))
    for(j in 22:23) {
      a <- pooled[pooled$table==j,]
      x <- as.numeric(factor(a$chr,levels=c(as.character(1:22),"X","23")))
      if(anyNA(x)) stop("Unexpected chromosome label")
      plot(x,a$neglog10_p,pch=16,cex=.77,col=ifelse(a$flag==1,cols[2],cols[1]),
           xaxt="n",ylab="-log10(P)",xlab="Chromosome",
           main=if(j==22) "MVP | selected loci only" else "MVP + UKB | selected loci only")
      axis(1,1:22)
      if(any(x>22)) axis(1,max(x),"X")
      abline(h=-log10(5e-8),lty=2)
    }
    par(mfrow=c(1,1))
    matplot(1:22,autosomes[,2:3],type="o",col=cols[1:2],lty=1,pch=c(16,17),
            main="Diagnostic by chromosome",xlab="Autosome",ylab="Inflation factor")
    abline(h=1,lty=2)
    legend("topleft",c("Conventional","Tract meta-analysis"),col=cols[1:2],lty=1,bty="n")
    par(mfrow=c(2,2),mar=c(3.7,4.4,2.5,1))
    bmi <- c("< 25","25-30","30-35","> 35")
    for(g in sort(unique(strat$age))) {
      a <- strat[strat$age==g,]
      plot(c(.7,10.3),range(a$lo,a$hi),type="n",xlab="PRS decile",ylab="mLOY (%)",
           main=paste("Age",g))
      for(i in 1:4) {
        d <- a[a$bmi==bmi[i],]
        d <- d[order(d$decile),]
        x <- d$decile+.08*(i-2.5)
        segments(x,d$lo,x,d$hi,col=cols[i])
        lines(x,d$percent,type="o",pch=16,col=cols[i],cex=.72)
      }
      legend("topleft",bmi,col=cols,lty=1,cex=.67,bty="n",ncol=2)
    }
    par(mfrow=c(1,1),mar=c(4.5,18,3,1.3))
    keep <- forward[forward$retained,]
    adj <- adjusted[match(keep$exposure,adjusted$exposure),]
    y <- rev(seq_len(nrow(keep)))
    plot(exp(keep$beta),y+.13,yaxt="n",ylim=c(0,max(y)+1),
         xlim=range(exp(c(keep$lo,keep$hi,adj$lo,adj$hi)),na.rm=TRUE),
         ylab="",xlab="Odds ratio and pointwise 95% interval",pch=16,col=cols[1],
         main="Forward MR with sensitivity checks")
    abline(v=1,lty=2)
    axis(2,y,keep$exposure,cex.axis=.76,tick=FALSE)
    segments(exp(keep$lo),y+.13,exp(keep$hi),y+.13,col=cols[1])
    segments(exp(adj$lo),y-.13,exp(adj$hi),y-.13,col=cols[2])
    points(exp(adj$beta),y-.13,pch=15,col=cols[2])
    legend("bottomright",c("IVW","With smoking"),col=cols[1:2],pch=c(16,15),bty="n",cex=.8)
  },width=11,height=7)
  obs <- c(MVP=sum(cohort$Ntotal[1:3]),with_UKB=cohort$Ntotal[8],age_gap=sum(cohort$Ntotal[1:3]-summed),
           MVP_loci=sum(pooled$table==22),joint_loci=sum(pooled$table==23),beta_delta=sum(abs(pooled$beta_diff)>1e-6),
           novel_total=novel+nrow(extra),replication_counts=nrow(comparison),
           sets=nrow(cs),tissues=sum(tissue$bonf<.05),strata=nrow(strat),strata_n=sum(strat$n),
           forward_ivw=sum(forward$ivw),forward_checked=sum(forward$retained),
           plus_median=sum(forward$retained & forward$median_p<.05),reverse_checked=sum(reverse$retained),
           MVMR=nrow(mv))
  target <- c(MVP=544112,with_UKB=749123,age_gap=2,MVP_loci=239,joint_loci=380,beta_delta=11,
              novel_total=240,replication_counts=56,sets=397,tissues=3,strata=160,strata_n=323264,
              forward_ivw=14,forward_checked=13,
              plus_median=12,reverse_checked=6,MVMR=19)
  lab$finish(obs,target)
})
