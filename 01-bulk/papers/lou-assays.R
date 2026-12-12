# Only use de-identified measurements from the cited study. Do not export participant-level data.
# 从论文的匿名测量值重做组间检验。仅导出汇总结果。
lou_matrix <- function(tab) {
  groups <- unlist(tab[2,-1],use.names=FALSE)
  mat <- matrix(as.numeric(as.matrix(tab[-(1:2),-1])),nrow=nrow(tab)-2,
                dimnames=list(tab[-(1:2),1],unlist(tab[1,-1],use.names=FALSE)))
  stopifnot(!anyDuplicated(colnames(mat)),!anyNA(groups),length(groups)==ncol(mat))
  list(x=mat,group=groups)
}

# The axis matters. Margin 1 fills within each molecule. Margin 2 fills within each sample.
# 按行使用同一分子的最小值，按列使用同一样本的最小值。两种方法请分别核对。
lou_fill <- function(x,margin) {
  stopifnot(margin %in% c(1L,2L))
  value <- apply(x,margin,min,na.rm=TRUE)/5
  stopifnot(all(is.finite(value)),all(value>0))
  missing <- which(is.na(x),arr.ind=TRUE)
  x[missing] <- value[missing[,margin]]
  x
}

# Compare group means on the original scale. Welch's test may use a log scale.
# 倍数在原始尺度比较均值，检验使用的尺度单独指定。
lou_contrast <- function(x,positive,logged=FALSE) {
  stopifnot(!anyNA(x),!anyNA(positive),all(x>0),length(positive)==ncol(x),
            min(table(positive))>=2,length(unique(positive))==2L)
  log_ratio <- log2(rowMeans(x[,positive,drop=FALSE])/rowMeans(x[,!positive,drop=FALSE]))
  if(logged) x <- log2(x)
  p <- apply(x,1,function(row) t.test(row[positive],row[!positive],var.equal=FALSE)$p.value)
  data.frame(log2FC=log_ratio,p=p,bh=p.adjust(p,method="BH"))
}

lou_assays <- function(lab,book,meta) {
  read_raw <- function(tab) lou_matrix(lab$read_source(tab))
  # Protein eligibility uses the original 204 columns. The public plot matrix has 190 columns.
  # 在排除 14 列之前筛选蛋白。若把 50% 缺失规则移到后面，得到的名单会变。
  full <- lou_matrix(lab$read(5,"Discovery_Proteins",col_names=FALSE,col_types="text",
                              .name_repair="minimal"))
  pro <- read_raw("fig2A_Discovery_Proteins")
  met <- read_raw("fig2A_Discovery_Metbolites")
  eligible <- rowMeans(is.na(full$x))<=.5
  k <- match(colnames(pro$x),colnames(full$x))
  stopifnot(ncol(full$x)==204,ncol(pro$x)==190,!anyNA(k),sum(eligible)==821,
            sum(rowMeans(is.na(pro$x))<=.5)==813,identical(full$group[k],pro$group))
  p0 <- full$x[eligible,k,drop=FALSE]
  # The figure file has a repeated row. Match unique names after applying the published eligibility.
  # 源图表含重复行，先用完整表的缺失过滤确定名单，再逐行核查测量值。
  ref <- pro$x[match(rownames(p0),rownames(pro$x)),]
  stopifnot(!anyDuplicated(rownames(p0)),identical(is.na(p0),is.na(ref)),
            max(abs(p0-ref),na.rm=TRUE)<1e-7)
  px <- lou_fill(p0,2)
  px_alternative <- lou_fill(p0,1)
  m0 <- met$x[rowMeans(is.na(met$x))<=.5,]
  stopifnot(nrow(m0)==898,!anyDuplicated(rownames(m0)))
  # The published protein keys vary by assay. Confirm uniqueness after normalization.
  # 对齐同一研究不同平台的匿名键。若标准化后键冲突，立即停止。
  keys <- sub("^PT","P",colnames(px))
  keys <- gsub("-2|_1|_2","",keys)
  case_p <- match(meta$key,keys)
  case_m <- match(meta$key,colnames(m0))
  stopifnot(!anyDuplicated(keys),!anyNA(case_p),!anyNA(case_m),
            all(pro$group[case_p]=="MD"),all(met$group[case_m]=="MD"))
  contrast <- c("Case vs control","Worse vs improved","Episode vs none")
  compare <- function(i) {
    # Keep the 38 stable participants out of the selected outcome contrast.
    # 随访对比排除 38 名稳定者。插补所用的样本范围与检验范围分别记录。
    if(i==1) {
      in_p <- pro$group %in% c("MD","NC")
      in_m <- met$group %in% c("MD","NC")
      mask_p <- pro$group[in_p]=="MD"
      mask_m <- met$group[in_m]=="MD"
      mx <- lou_fill(m0,1)[,in_m]
    } else {
      include <- if(i==2) meta$month12!=0 else rep(TRUE,nrow(meta))
      in_p <- case_p[include]
      mask_p <- mask_m <- if(i==2) meta$month12[include]<0 else meta$episode=="+"
      mx <- lou_fill(m0[,case_m],1)[,include]
    }
    rr <- lab$read(7,3*i)
    mm <- lab$read(7,3*i-2)
    j <- match(rr[[2]],rownames(px))
    h <- match(mm[[1]],rownames(mx))
    stopifnot(!anyNA(j),!anyNA(h),!anyDuplicated(j),!anyDuplicated(h))
    result <- lou_contrast(px[j,in_p],mask_p)
    alt <- lou_contrast(px_alternative[j,in_p],mask_p)
    metabolites <- lou_contrast(mx[h,],mask_m,logged=TRUE)
    pp <- abs(result$p-rr[[4]])
    pm <- abs(metabolites$p-mm[[3]])
    stopifnot(max(pp)<1e-10,max(abs(result$log2FC-rr[[3]]))<1e-10,
              max(abs(result$bh-rr[[5]]))<1e-10,max(pm)<.0003,
              max(abs(metabolites$log2FC-mm$logFC))<.0001,
              all((metabolites$bh<.05)==(mm$padjust<.05)))
    data.frame(comparison=contrast[i],positive=sum(mask_p),negative=sum(!mask_p),
               protein_max_delta=max(pp),alternative_protein_delta_above_1e_minus6=sum(abs(alt$p-rr[[4]])>1e-6),
               protein_hits=sum(result$bh<.05 & abs(result$log2FC)>log2(1.5)),
               metabolite_max_delta=max(pm),metabolite_delta_above_1e_minus6=sum(pm>1e-6),
               metabolite_hits=sum(metabolites$bh<.05 & abs(metabolites$log2FC)>log2(1.5) & mm$VIP>1))
  }
  comparisons <- do.call(rbind,lapply(1:3,compare))
  lab$save(comparisons,"assays")

  # Fig. 3. Start with released cluster labels. This does not re-estimate the clustering model.
  # 用发布的簇标签重算差异。聚类是否稳定是另一个问题。
  labels <- lab$read(10,"Cluster result")
  cl <- labels[[2]][match(meta$key,labels[[1]])]
  stopifnot(!anyNA(cl),sum(cl=="cluster1")==66,sum(cl=="cluster2")==24)
  cluster <- lou_contrast(px[,case_p],cl=="cluster1")
  tested <- lab$read(10,"Cluster Deps")
  ix <- match(tested$Protein,rownames(cluster))
  stopifnot(!anyNA(ix),max(abs(cluster$p[ix]-tested$p_value))<1e-10,
            max(abs(cluster$bh[ix]-tested$adjust_p_value))<1e-10,
            max(abs(cluster$log2FC[ix]-log2(tested[[4]])))<1e-10)
  # Two effect-size cutoffs are compared without moving the original FDR threshold.
  # 比较图注门槛和两组标签能实际还原的门槛。
  selected <- function(r) cluster$bh<.05 & abs(cluster$log2FC)>log2(r)
  heat <- lab$read_source("fig3A")
  stopifnot(setequal(heat[-(1:2),1],rownames(cluster)[selected(1.5)]))
  box <- lab$read_source("fig3D")
  rows <- match(unlist(box[1,-(1:2)],use.names=FALSE),rownames(px))
  cols <- match(box[-1,1],keys)
  values <- matrix(as.numeric(as.matrix(box[-1,-(1:2)])),nrow=nrow(box)-1L)
  stopifnot(!anyNA(rows),!anyNA(cols),identical(dim(values),c(90L,12L)),
            max(abs(values-t(px[rows,cols])))<1e-10)
  lab$save(data.frame(fold=c(1.5,2),selected=c(sum(selected(1.5)),sum(selected(2))),
           shown=nrow(heat)-2L),"cluster_cutoffs")
  endpoints <- list(month6=meta$month6<0,month12=meta$month12<0,episode=meta$episode=="+")
  fisher <- vapply(endpoints,function(y) fisher.test(table(cl,y))$p.value,numeric(1))
  target <- lab$read_source("fig3B")
  ref <- as.numeric(target[c(2:3,8),2])
  stopifnot(max(abs(fisher-ref))<1e-8)
  lab$save(data.frame(endpoint=names(fisher),reported=ref,recalculated=fisher,
                      BH_three_examples=p.adjust(fisher,"BH")),"cluster_outcomes")
  list(comparisons=comparisons,cluster=cluster,fisher=fisher)
}
