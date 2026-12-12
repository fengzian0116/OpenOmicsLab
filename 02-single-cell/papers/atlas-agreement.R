# Fig. 3F. Maximize total cross-connectivity, allowing unequal numbers of clusters.
# 图 3F。使配对的跨图连通度总和最大。两侧簇数可以不同。
atlas_assignment <- function(w){
  stopifnot(is.matrix(w),min(dim(w))>=1,all(w>=0),all(is.finite(w)))
  if(nrow(w)<=ncol(w)) {
    col <- as.integer(clue::solve_LSAP(w,maximum=TRUE))
    return(cbind(row=seq_len(nrow(w)),col=col))
  }
  row <- as.integer(clue::solve_LSAP(t(w),maximum=TRUE))
  cbind(row=row,col=seq_len(ncol(w)))
}

atlas_agreement <- function(lab){
  z <- as.data.frame(arrow::read_parquet(lab$file(3)))
  stopifnot(nrow(z)==1991060L,!anyNA(z$sample))
  z$sample <- match(z$sample,sort(unique(z$sample),method="radix"))
  # An iteration belongs to exactly one sample and depth. Never join by cluster numbers alone.
  # 样本、抽样深度和轮次一起构成一次实验。不能仅按簇编号连接。
  z$run <- as.integer(interaction(z$sample,z$N,z$iter,drop=TRUE))
  a <- z[z$kind=="assign",]
  b <- z[z$kind=="inter",]
  diag <- z[z$kind=="full" & z$row==z$col,]
  rm(z)
  stopifnot(!anyDuplicated(a[c("run","row")]),!anyDuplicated(a[c("run","col")]),
            !anyDuplicated(b[c("run","row","col")]),!anyDuplicated(diag[c("run","row")]))
  ia <- split(seq_len(nrow(a)),a$run)
  ib <- split(seq_len(nrow(b)),b$run)
  stopifnot(identical(names(ia),names(ib)))
  # Use one-based indices only for indexing the R matrix. Original labels start at zero.
  # 原作者从 0 编号。只有在对 R 矩阵取下标时才加一。
  audit <- t(vapply(seq_along(ia),function(i){
    u <- ia[[i]]
    v <- ib[[i]]
    rows <- b$row[v]+1L
    cols <- b$col[v]+1L
    w <- matrix(NA_real_,max(rows),max(cols))
    w[cbind(rows,cols)] <- b$value[v]
    published <- cbind(a$row[u]+1L,a$col[u]+1L)
    stopifnot(nrow(published)==min(dim(w)))
    fit <- atlas_assignment(w)
    chosen <- (fit[,1]-1)*ncol(w)+fit[,2]
    original <- (published[,1]-1)*ncol(w)+published[,2]
    c(run=a$run[u[1]],sample=a$sample[u[1]],depth=a$N[u[1]],
      reference=nrow(w),candidate=ncol(w),matched=length(u),
      same_pairs=as.integer(setequal(chosen,original)),
      objective_gap=sum(w[fit])-sum(w[published]),
      max_reference=max(a$row[u]),max_candidate=max(a$col[u]))
  },numeric(10)))
  runs <- as.data.frame(audit)
  stopifnot(max(abs(runs$objective_gap))<1e-9)
  # A different optimum with a tied score can still change individual pairs. Use released
  # assignments below to address the exact plotted claim, then change the denominator.
  # 总分相同的最优匹配可以有多解。先沿用论文匹配复算，再把未配对的参照簇计作零。
  a$between <- b$value[match(paste(a$run,a$row,a$col),paste(b$run,b$row,b$col))]
  a$within <- diag$value[match(paste(a$run,a$row),paste(diag$run,diag$row))]
  stopifnot(!anyNA(a$between),!anyNA(a$within))
  eps <- mean(c(min(a$between[a$between>0]),min(a$within[a$within>0])))
  a$CA <- pmin(1,pmin(1,a$between+eps)/pmin(1,a$within+eps))
  runs$score <- as.numeric(rowsum(a$CA,a$run)[as.character(runs$run),1])
  runs$coverage <- runs$matched/runs$reference
  runs$CA <- runs$score/runs$matched
  runs$CA_zero <- runs$score/runs$reference
  stopifnot(all(runs$CA_zero<=runs$CA),all(runs$coverage<=1))
  # Replicate the published seven samples by ordinal position in the pinned file.
  # 依固定指纹文件的排序选取论文中的七个样本，不输出原始样本 ID。
  focus <- runs[runs$sample %in% c(2,3,5,6,8,9,12),]
  per_sample <- do.call(rbind,lapply(split(focus,interaction(focus$sample,focus$depth,drop=TRUE)),
    function(x){
      # max(label) differs from a count when labels start at zero or some rows are unmatched.
      # 以 0 开始或有未配对簇时，最大编号与元素数量不同。
      data.frame(depth=x$depth[1],iterations=nrow(x),CA=sum(x$score)/sum(x$matched),
        CA_zero=sum(x$score)/sum(x$reference),equal_runs=mean(x$CA),sd_runs=sd(x$CA),
        label_ratio=pmin(1,max(x$max_candidate)/max(x$max_reference)),
        mean_coverage=mean(x$coverage),sd_coverage=sd(x$coverage))
    }))
  depth <- do.call(rbind,lapply(split(per_sample,per_sample$depth),function(q)
    data.frame(depth=q$depth[1],samples=nrow(q),median_CA=median(q$CA),min_CA=min(q$CA),
      median_CA_zero=median(q$CA_zero),equal_runs=median(q$equal_runs),
      mean_sd=mean(q$sd_runs),median_label_ratio=median(q$label_ratio),
      min_label_ratio=min(q$label_ratio),mean_coverage=mean(q$mean_coverage),
      min_coverage=min(q$mean_coverage),mean_sd_coverage=mean(q$sd_coverage))))
  depth <- depth[order(depth$depth),]
  lab$save(depth,"fig3-stability")
  lab$save(data.frame(experiments=nrow(runs),pairs=sum(runs$matched),same=sum(runs$same_pairs),
    alternative=sum(1-runs$same_pairs),max_objective_gap=max(abs(runs$objective_gap)),
    offset=eps),"fig3-matching")
  list(table=depth,runs=nrow(runs),same=sum(runs$same_pairs),pairs=sum(runs$matched))
}
