# An independent rerun of the Figure 2 design with documented replacement inputs.
# 图 2 的独立模拟，保留已知参数并明确记录替代输入。绝不把模拟当作真实观测。
atlas_population <- function(abundance,seed=892L){
  set.seed(seed)
  n <- ncol(abundance)
  stopifnot(n==20,all(abundance>=0),all(colSums(abundance)>0))
  # Use the settings from the 5-trillion branch of the authors' archived simulation.
  # 按作者归档中的五万亿分支设置。只在取对数时给零计数一个小正值。
  sd_factor <- sqrt(expm1(apply(log(pmax(abundance,1e-5)),2,var)))
  random_factor <- matrix(rnorm(n*n,6.448077,4.967736),n,n)
  raw <- random_factor*cor(abundance)*outer(sd_factor,sd_factor)
  diag(raw) <- apply(abundance,2,var)/sd_factor^2
  latent <- log1p(pmax(raw,0))
  latent <- (latent+t(latent))/2
  stopifnot(all(is.finite(latent)))
  # Rounding and nonlinear transformations do not preserve the exact empirical correlations.
  # 近正定修正、指数变换与取整都可能改变原相关结构，因此另存误差。
  fixed <- Matrix::nearPD(latent,maxit=1000)
  stopifnot(fixed$converged)
  location <- rnorm(n,-9,.5)
  latent_draw <- MASS::mvrnorm(1500,location,as.matrix(fixed$mat))
  raw_count <- round(exp(latent_draw))
  raw_count <- raw_count[rowSums(raw_count)>0,,drop=FALSE]
  population <- round(raw_count/sum(raw_count)*5e12)
  stopifnot(all(colSums(population)>0))
  delta <- abs(cor(abundance)-cor(population))
  info <- data.frame(seed,nonempty=nrow(population),cells=sum(population),
    mean_abs_r_error=mean(delta[lower.tri(delta)]),max_abs_r_error=max(delta),
    frobenius_adjustment=fixed$normF)
  list(population=population,info=info)
}

atlas_simulate <- function(lab,abundance){
  # Parameter uncertainty is separate from repeated sampling within one population.
  # 分别记录不同总体种子的变动和同一固定总体内的重复抽样波动。
  variants <- lapply(c(892L,1181L,2261L),function(seed)atlas_population(abundance,seed))
  lab$save(do.call(rbind,lapply(variants,"[[","info")),"fig2-populations")
  pop <- variants[[1]]$population
  occupied <- pop>0
  summary <- data.frame(organ=seq_len(ncol(pop)),cells=colSums(pop),types=colSums(occupied),
    unique=colSums(occupied[rowSums(occupied)==1,,drop=FALSE]))
  lab$save(summary,"fig2-simulated-organs")
  lab$save(data.frame(organ=summary$organ,cor(pop)),"fig2-simulated-correlations")
  # Six independent samples at each fraction, ten runs per condition.
  # 直接抽多项分布计数，避免在内存中生成数十亿行虚拟细胞。
  set.seed(738L)
  design <- expand.grid(organ=c(9L,20L,2L),fraction=10^(-11:-4),iteration=1:10)
  trial <- function(i){
    mass <- pop[,design$organ[i]]
    positive <- mass[mass>0]
    target <- length(positive)
    size <- floor(sum(positive)*design$fraction[i])
    # Preserve zero-cell strata as unestimable. Never silently increase a prescribed depth.
    # 不足一个细胞的设计格原样标为无法估计，不能擅自提高抽样深度。
    if(size<1) return(data.frame(organ=design$organ[i],percent=100*design$fraction[i],
      iteration=design$iteration[i],cells_per_sample=0,truth=target,
      estimator=c("observed","Chao2","ICE","Jack1","Jack2","Fig3_rule"),
      estimate=NA_real_,valid=FALSE,error_percent=NA_real_))
    seen <- rmultinom(6,size=size,prob=positive)>0
    # Each row is an observed species. A column is one sample with presence/absence entries.
    # 保留至少出现一次的类别。每列对应一个样本，数值仅表示该类是否被检出。
    inc <- 1L*seen[rowSums(seen)>0,,drop=FALSE]
    ch <- atlas_richness(matrix(rowSums(inc),nrow=1))
    values <- c(observed=nrow(inc),Chao2=fossil::chao2(inc),ICE=fossil::ICE(inc),
                Jack1=fossil::jack1(inc,abund=FALSE),Jack2=fossil::jack2(inc,abund=FALSE),
                Fig3_rule=ch$chao)
    finite <- is.finite(values)
    values[!finite] <- NA_real_
    data.frame(organ=design$organ[i],percent=100*design$fraction[i],
      iteration=design$iteration[i],cells_per_sample=size,truth=target,
      estimator=names(values),estimate=unname(values),valid=finite,
      error_percent=100*(unname(values)-target)/target)
  }
  runs <- do.call(rbind,lapply(seq_len(nrow(design)),trial))
  stopifnot(all(runs$truth>0),all(runs$error_percent[runs$estimator=="observed" & runs$valid]<=0))
  lab$save(runs,"fig2-trials")
  key <- interaction(runs$organ,runs$percent,runs$estimator,drop=TRUE)
  report <- do.call(rbind,lapply(split(runs,key),function(z){
    valid <- z$error_percent[z$valid]
    data.frame(organ=z$organ[1],percent=z$percent[1],estimator=z$estimator[1],
        n=nrow(z),valid=length(valid),median_error=if(length(valid))median(valid) else NA_real_,
        median_abs_error=if(length(valid))median(abs(valid)) else NA_real_)
  }))
  lab$save(report,"fig2-estimation")
  # LOESS is descriptive. Show pointwise normal-approximation intervals for the fitted mean.
  # 只在可用网格上平滑，区间描述拟合均值的逐点不确定性。
  ok <- runs[runs$valid & runs$estimator!="Fig3_rule",]
  smooth <- do.call(rbind,lapply(split(ok,interaction(ok$organ,ok$estimator,drop=TRUE)),function(d){
    x <- log10(d$percent)
    if(n_distinct(x)<5) return(NULL)
    fit <- loess(error_percent~x,data=data.frame(x,error_percent=d$error_percent),
                 degree=1,span=.9)
    xx <- seq(min(x),max(x),length.out=65)
    pred <- predict(fit,newdata=data.frame(x=xx),se=TRUE)
    data.frame(organ=d$organ[1],estimator=d$estimator[1],log10_percent=xx,
      fit=pred$fit,low=pred$fit-1.96*pred$se.fit,high=pred$fit+1.96*pred$se.fit)
  }))
  lab$save(smooth,"fig2-smoothing")
  list(summary=summary,runs=runs,estimates=report,smooth=smooth)
}
