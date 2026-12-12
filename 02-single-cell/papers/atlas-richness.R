# Fig. 3E. Reproduce the authors' Q2==0 convention and keep a second formula visible.
# 图 3E。保留作者对 Q2=0 的处理，另列一种偏差校正估计。
atlas_richness <- function(frequencies){
  stopifnot(is.matrix(frequencies),all(is.finite(frequencies)),all(frequencies>=0),
            all(frequencies==floor(frequencies)))
  S <- rowSums(frequencies>0)
  q1 <- rowSums(frequencies==1)
  q2 <- rowSums(frequencies==2)
  # Frequencies count samples with a cluster, never the number of cells in the cluster.
  # 频数是检出某簇的样本数，不能换成该簇的细胞数。
  classic <- S
  ok <- q2>0
  classic[ok] <- S[ok]+q1[ok]^2/(2*q2[ok])
  data.frame(observed=S,Q1=q1,Q2=q2,chao=classic,
    corrected=S+q1*(q1-1)/(2*(q2+1)),fallback=!ok)
}

atlas_subsets <- function(lab,incidence){
  stopifnot(is.logical(incidence),identical(dim(incidence),c(17L,30L)))
  # Every bit in a 17-bit integer indicates whether one sample was included.
  # 二进制数的每一位决定是否抽入对应样本。每一种组合只出现一次。
  masks <- 0:(2^17-1)
  selected <- vapply(0:16,function(b)bitwAnd(masks,bitwShiftL(1L,b))!=0,logical(length(masks)))
  n <- rowSums(selected)
  observed <- atlas_richness(selected[n>=3,,drop=FALSE] %*% incidence)
  n <- n[n>=3]
  stopifnot(all(as.numeric(table(n))==choose(17,3:17)))
  set.seed(22)
  # The R source uses 100 draws at each depth, sampling without replacement within each draw.
  # 每个样本量抽 100 次，每次无放回抽样。列顺序按图，不假定与作者对象顺序相同。
  results <- do.call(rbind,lapply(3:17,function(size){
    d <- observed[n==size,]
    draws <- replicate(100,colSums(incidence[sample.int(17,size),,drop=FALSE]))
    m <- atlas_richness(t(draws))
    data.frame(samples=size,combinations=nrow(d),observed_mean=mean(d$observed),
      observed_sd=if(nrow(d)>1)sd(d$observed) else 0,chao_mean=mean(d$chao),
      chao_sd=if(nrow(d)>1)sd(d$chao) else 0,corrected_mean=mean(d$corrected),
      p_all=mean(d$observed==30),p_no_doubleton=mean(d$fallback),
      p_single_no_doubleton=mean(d$Q1>0 & d$fallback),
      draw_observed=mean(m$observed),draw_chao=mean(m$chao),draw_sd=sd(m$chao))
  }))
  lab$save(results,"fig3-saturation")
  # Independent check using a hypergeometric non-detection probability.
  # 第二条核对路径。各簇在给定抽样量下从未抽中的概率可用超几何分布计算。
  expected <- vapply(3:17,function(k)sum(1-choose(17-colSums(incidence),k)/choose(17,k)),0.0)
  stopifnot(max(abs(results$observed_mean-expected))<1e-10)
  rare <- colSums(incidence)
  rarest <- min(rare)
  prob <- do.call(rbind,lapply(3:17,function(k){
    data.frame(samples=k,found_in=0:rarest,p=dhyper(0:rarest,rarest,17-rarest,k))
  }))
  lab$save(prob,"fig3-rarest")
  lab$save(as.data.frame(table(samples_detected=rare)),"fig3-occurrence")
  list(stats=results,rare=prob,full=atlas_richness(matrix(rare,nrow=1)))
}
