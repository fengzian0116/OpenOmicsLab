# Miihkinen et al., Fig. 1A,D and 3D. Read quantitative marks in the pinned PDF.
# 从核对过版本的 PDF 读取有限的数值标记。只写计算结果，不保存源图或页面。
atlas_grid <- function(path,scale=4){
  stopifnot(scale %in% c(3,4,6))
  page <- function(i){
    bitmap <- pdftools::pdf_render_page(path,page=i,dpi=72*scale,antialias=TRUE)
    stopifnot(abs(dim(bitmap)[2]/scale-595.276)<1,abs(dim(bitmap)[3]/scale-790.866)<1)
    # Coordinates are in PDF points from the displayed top left. A pixel has 4 channels.
    # 坐标从页面左上角起，用 PDF 点作单位。先选颜色通道，再取横、纵坐标。
    function(x,y,channel=1L)outer(x,y,function(i,j){
      index <- cbind(channel,floor(i*scale)+1L,floor(j*scale)+1L)
      as.integer(bitmap[index])
    })
  }
  p <- page(3)
  # Fig. 1D. Read unit midpoints and stop at the first gap before the legend.
  # 图 1D。按每个单位的中点取色，遇到空白就停止，避免右侧图例混入。
  x <- 105.59+1.7225*((1:34)-.5)
  y <- seq(321.08,471.10,length.out=20)
  red <- p(x,y)
  green <- p(x,y,2L)
  filled <- apply(red<216,2,cumprod)==1
  organs <- c("Heart","Kidney","Tongue","Liver","Uterus","Mammary","Bone_Marrow","Pancreas",
              "Bladder","Large_Intestine","Spleen","Small_Intestine","Skin","Prostate","Trachea",
              "Salivary_Gland","Lymph_Node","Thymus","Eye","Lung")
  counts <- data.frame(organ=organs,total=colSums(filled),unique=colSums(filled & green<120))
  counts$fraction <- counts$unique/counts$total
  # Fig. 1A. Sample slightly off-center to avoid vertical connecting lines.
  # 图 1A。特意偏离中心以避开连线。首条有折断轴，只从印刷标注读 18。
  xv <- seq(107.097,344.009,length.out=40)
  hits <- p(xv+.79,seq(178.18,265.863,length.out=20))<145
  colnames(hits) <- c("Heart","Kidney","Tongue","Liver","Uterus","Mammary","Bone_Marrow",
                     "Pancreas","Bladder","Large_Intestine","Spleen","Small_Intestine",
                     "Skin","Prostate","Trachea","Salivary_Gland","Lymph_Node","Thymus","Eye","Lung")
  # Require three points in each bar unit to reject text above the bars.
  # 一个单位内三处都着色才计数，避免将柱顶文字误作柱高。
  heights <- rowSums(Reduce(`&`,lapply(c(.18,.52,.87),function(shift)
    p(xv,174.007-8.285*((1:10)-shift))<150)))
  heights[1] <- 18L
  stopifnot(all(rowSums(hits)>=1),all(heights>=1))
  singles <- rowSums(hits)==1
  observed <- colSums(hits[singles,,drop=FALSE]*heights[singles])
  counts$unique_panel_A <- as.numeric(observed)
  stopifnot(setequal(names(observed)[observed!=counts$unique],c("Salivary_Gland","Lymph_Node")),
            sum(heights)==114)
  # The displayed intersections are a subset. Compute a lower bound on organ memberships.
  # 图中只画了一部分交集，不能用它们直接推断完整 Jaccard 矩阵。
  lower <- colSums(hits*heights)
  counts$shown_membership <- as.numeric(lower)
  stopifnot(all(lower<=counts$total))
  # Fig. 1F. Only estimate bars longer than two PDF points. Shorter bars have poor resolution.
  # 图 1F。按 0.0003% 刻度换算，只读超过两个 PDF 点的长条，极短条不当成零。
  ybar <- seq(333.1,445.18,length.out=14)
  bar <- p(seq(383.8,426,by=1/scale),ybar)
  width <- colSums(bar<105)/scale
  tissue <- c("Bone_Marrow","Liver","Skin","Small_Intestine","Spleen","Large_Intestine",
              "Pancreas","Heart","Uterus","Thymus","Prostate","Trachea","Bladder","Tongue")
  counts$approx_percent_F <- NA_real_
  counts$approx_percent_F[match(tissue,counts$organ)] <- ifelse(width>2,width*.0003/9.81,NA_real_)
  # Fig. 1E. Match color against the embedded legend. Values are only visual estimates.
  # 图 1E。以同页色标校准，仅供读图近似比较，不当成原始相关系数。
  pos <- 342.261+((1:200)-.5)*.63317
  colors <- sapply(1:3,function(channel)as.vector(p(317,pos,channel)))
  centers <- sapply(1:3,function(channel)
    as.vector(p(186.65+((1:20)-.5)*6.332,342.261+((1:20)-.5)*6.332,channel)))
  cell <- matrix(NA_real_,20,20)
  keep <- lower.tri(cell)
  cell[keep] <- apply(centers[as.vector(keep),,drop=FALSE],1,function(rgb){
    delta <- rowSums((colors-matrix(rgb,nrow=200,ncol=3,byrow=TRUE))^2)
    1-(mean(which(delta==min(delta)))-.5)/100
  })
  cell[upper.tri(cell)] <- t(cell)[upper.tri(cell)]
  rm(p)
  # Fig. 3D. Dark squares mark presence, pale centers mark absence.
  # 图 3D。按图中横轴顺序读取 17 列。纵轴由下至上是簇 0 到 29。
  p <- page(6)
  tile <- p(seq(306.466,395.44,length.out=17),seq(462.082,300.804,length.out=30))
  stopifnot(all(tile<120 | tile>215))
  incidence <- tile<160
  colnames(incidence) <- 0:29
  stopifnot(all(colSums(incidence)[c("28","26","29")]==c(11,14,11)),sum(incidence)==396)
  list(organs=counts,shown=sum(heights),incidence=incidence,display_r=cell)
}

atlas_organs <- function(lab,grid) {
  # Tabula Sapiens Consortium, Science 376, eabl4896 (2022), Figshare v5.
  # 只读器官与类型，不需要表达矩阵、供者编号或身份字段。
  d <- data.table::fread(lab$file(1),select=c("organ_tissue","cell_ontology_class"),
                         data.table=FALSE,showProgress=FALSE)
  stopifnot(nrow(d)==483152,n_distinct(d$organ_tissue)==24,!anyNA(d))
  # Order follows the simulation code. The displayed bars use a different order.
  # 模拟采用原分析的器官顺序，图中另有排序，必须按名称匹配。
  organs <- c("Eye","Bladder","Heart","Kidney","Large_Intestine","Bone_Marrow","Liver",
    "Salivary_Gland","Lung","Lymph_Node","Mammary","Pancreas","Prostate","Skin",
    "Small_Intestine","Spleen","Thymus","Tongue","Trachea","Uterus")
  stopifnot(setequal(organs,grid$organs$organ))
  d <- d[d$organ_tissue %in% organs,]
  abundance <- as.matrix(table(d$cell_ontology_class,factor(d$organ_tissue,levels=organs)))
  dimnames(abundance) <- unname(dimnames(abundance))
  present <- abundance>0
  common <- crossprod(present)
  union <- outer(diag(common),diag(common),"+")-common
  jac <- common/union
  stopifnot(all(diag(jac)==1),isSymmetric(jac))
  rho <- cor(abundance)
  # Pearson correlation over the full zero-filled matrix and over jointly observed types.
  # 比较全部类别补零与仅保留共同检出类别的 Pearson 相关。
  jk <- which(upper.tri(jac),arr.ind=TRUE)
  shared_cor <- apply(jk,1,function(pair){
    block <- abundance[,pair,drop=FALSE]
    kept <- block[rowSums(block>0)==2,,drop=FALSE]
    if(nrow(kept)<3 || min(apply(kept,2,sd))==0) return(NA_real_)
    cor(kept)[1,2]
  })
  lab$save(data.frame(left=organs[jk[,1]],right=organs[jk[,2]],overlap=common[jk],
    union=union[jk],jaccard=jac[jk],r_zero=rho[jk],r_shared=shared_cor,
    r_from_figure_approx=round(grid$display_r[jk],2)),"fig1-similarities")
  counts <- grid$organs[match(organs,grid$organs$organ),]
  counts$metadata_total <- colSums(present)
  counts$metadata_unique <- colSums(present[rowSums(present)==1,,drop=FALSE])
  counts$metadata_fraction <- counts$metadata_unique/counts$metadata_total
  counts$cells <- colSums(abundance)
  # A fitted distribution changes the null distribution of a KS statistic.
  # 同一数据还估计了参数，因此每次模拟后都重新估计参数再计算距离。
  distance <- function(log_counts) {
    z <- sort(log_counts)
    expected <- pnorm(z,mean(z),sqrt(mean((z-mean(z))^2)))
    max(seq_along(z)/length(z)-expected,expected-(seq_along(z)-1)/length(z))
  }
  set.seed(810)
  ks <- t(apply(abundance,2,function(col){
    values <- log(col[col>0])
    stat <- distance(values)
    null <- replicate(499,distance(rnorm(length(values))))
    c(KS=stat,bootstrap_p=(sum(null>=stat)+1)/500)
  }))
  lab$save(cbind(counts,ks),"fig1-organ-comparison")
  list(counts=counts,abundance=abundance,jaccard=jac,r=rho)
}
