# Li et al. Whole blood atlas. All numbers are from the paper's released workbooks.
# Li 全血图谱。以下只读论文公开的工作簿。未从原始转录本估计细胞比例。
li_cell_tables <- function(lab,fig){
  a <- fig("3A")
  paired <- do.call(rbind,lapply(split(a,a$cell_type_common),function(x){
    stopifnot(nrow(x)==98,!anyDuplicated(x$disease_level2))
    data.frame(cell=x$cell_type_common[1],pearson=cor(x$hpa_mean,x$monaco_mean),
               spearman=cor(x$hpa_mean,x$monaco_mean,method="spearman"),
               mean_difference=mean(x$hpa_mean-x$monaco_mean))
  }))
  lab$save(paired,"fig3-reference-agreement")
  # If eta^2 is from one-way ANOVA, F = [eta^2/(1-eta^2)] * df_error / df_group.
  # 将公式倒过来，从两列反推一元方差分析隐含的残差自由度。
  b <- fig("3B")
  inferred <- b$F*97*(1-b$eta2)/b$eta2
  b$p_from_F <- pf(b$F,97,round(inferred),lower.tail=FALSE)
  b$inferred_residual_df <- inferred
  b$bh_from_F <- p.adjust(b$p_from_F,"BH")
  stopifnot(max(abs(inferred-4344))<1e-6,max(abs(b$bh_from_F-b$FDR))<1e-10)
  lab$save(b,"fig3-anova")
  cells <- fig("3C")
  frac <- tapply(cells$proportion,cells$disease_level2,sum)
  rel <- ave(cells$proportion,cells$cell_type,FUN=function(x)(x-min(x))/diff(range(x)))
  stopifnot(max(abs(frac-1))<1e-8,max(abs(rel-cells$normalized))<1e-8,
            !anyDuplicated(cells[1:2]),length(frac)==98)
  age <- fig("3D")
  stopifnot(!anyDuplicated(age[1:2]),n_distinct(age$cell_type)==11)
  # Descriptive age bins, not 99 independent subjects. 这是按年龄汇总后的曲线。
  lab$save(aggregate(mean_prop~cell_type+decade,
    transform(age,decade=10*floor(age/10)),mean),"fig3-age-bins-unweighted")
  e <- fig("3E")
  e$from_means <- log2((e$disease_mean+1e-6)/(e$control_mean+1e-6))
  e$bonferroni17 <- pmin(e$p_value*17,1)
  e$within_BH <- ave(e$p_value,e$comparison,FUN=function(x)p.adjust(x,"BH"))
  stopifnot(all(table(e$comparison)==17L),max(abs(e$log2FC-e$from_means),
            abs(e$p_adj-e$bonferroni17))<1e-10)
  lab$save(e,"fig3-adjustments")
  # Retain the 97 groups. A reaction row does not identify a measured flux.
  # 按 97 个比较汇总，模型反应分数不能代替实测通量。
  f <- fig("3FG")
  stopifnot(n_distinct(f$reaction_id)==6135,all(table(f$group)==6135),
            !anyDuplicated(f[c("group","reaction_id")]))
  ftab <- aggregate(cbind(positive,negative,large)~group,
    transform(f,positive=cohens_d>0 & adjusted_p_value<.05,
      negative=cohens_d<0 & adjusted_p_value<.05,large=abs(cohens_d)>.8 & adjusted_p_value<.05),sum)
  lab$save(ftab,"fig3-reactions")
  pathway <- as.matrix(fig("3H")[,-1])
  stopifnot(max(abs(rowMeans(pathway)),abs(apply(pathway,1,sd)-1))<1e-9)
  list(paired=paired,all=cor(a$hpa_mean,a$monaco_mean),cells=cells,
       metabolic=sum(ftab$positive+ftab$negative),changes=sum((e$p_adj<.05)!=(e$within_BH<.05)))
}

li_networks <- function(lab,fig){
  # Published group means, not individual observations. 下面的相关用组均值。
  c4 <- fig("4C")
  r4 <- do.call(rbind,lapply(c(1,5,9),function(j){
    stopifnot(n_distinct(c4[[j]])==98)
    data.frame(module=names(c4)[j+1],fraction=names(c4)[j+2],
      pearson=cor(c4[[j+1]],c4[[j+2]]),spearman=cor(c4[[j+1]],c4[[j+2]],method="spearman"))
  }))
  lab$save(r4,"fig4-module-markers")
  e <- fig("4E")
  stopifnot(max(abs(e$logp+log10(e$adjusted_p_value)))<1e-8,all(e$adjusted_p_value<.05),
            !anyDuplicated(e[c("comparison","reaction_id")]))
  lab$save(aggregate(cbind(positive,negative)~ID_new,
           transform(e,positive=cohens_d>0,negative=cohens_d<0),sum),"fig4-module-directions")
  j <- fig("5B")
  stopifnot(setequal(j[[1]],j[[4]]))
  jac <- data.frame(condition=j[[1]],up=j[[2]],down=j[[5]][match(j[[1]],j[[4]])])
  lab$save(jac,"fig5-jaccard")
  z <- fig("5C")
  # Selection has already occurred. The arithmetic here cannot audit all unreported pairs.
  # 公开表已选过相关对。这一步只能核算表内算术，不能审计未公布的所有配对。
  tval <- abs(z$correlation)*sqrt((1280-2)/(1-z$correlation^2))
  p <- 2*pt(-tval,df=1278)
  q <- p.adjust(p,"BH")
  stopifnot(max(abs(log(p/z$p_value)),abs(log(q/z$padj)),abs(log10(q)+z$logPadj))<1e-7)
  stopifnot(all(abs(z$correlation)>.45))
  lab$save(aggregate(pairs~group,transform(z,pairs=1),sum),"fig5-pair-counts")
  x <- fig("5D")
  y <- fig("5E")
  stopifnot(all(x[[1]][1:100]==y[[1]]),all(y[[1]]==y[[15]]),all(y[[1]]==y[[2]]))
  for(j0 in c(19,28)) {
    take <- !is.na(x[[j0]])
    stopifnot(max(abs(log10(x[[j0+2]][take])+x[[j0+4]][take]))<1e-8)
  }
  # Match significant pathway-condition pairs before comparing NES signs.
  # 对齐通路和疾病，只在两种组学均列出的项上比较方向。
  pathways <- function(j) {
    keep <- !is.na(x[[j]])
    data.frame(term=trimws(x[[j]][keep]),condition=x[[j+3]][keep],NES=x[[j+1]][keep])
  }
  both <- merge(pathways(19),pathways(28),by=c("term","condition"),suffixes=c("_protein","_RNA"))
  both$same_sign <- sign(both$NES_protein)==sign(both$NES_RNA)
  stopifnot(!anyDuplicated(both[1:2]),nrow(both)==52,sum(both$same_sign)==36)
  lab$save(both,"fig5-pathway-directions")
  m <- fig("5H")
  co <- cor(m[2:4],m[5:7],method="spearman")
  lab$save(data.frame(module=rownames(co),co),"fig5-cell-correlations")
  sets <- fig("6A")
  net <- lab$read(7,1)
  multi <- lab$read(8,1)
  # Retain modality tags before matching gene symbols. 先区分基因与蛋白，再比较名称。
  venn <- do.call(rbind,lapply(1:2,function(i){
    j0 <- c(1,4)[i]
    code <- c("Module-16","Module-5")[i]
    group <- c(10,6)[i]
    g <- sets[[j0]][grepl("^cluster_",sets[[j0+1]])]
    b <- sets[[j0]][grepl("^protein_module",sets[[j0+1]])]
    rna <- multi$name[multi$community==group & multi$type=="gene"]
    stopifnot(setequal(g,net$gene[net$module==code]),
              setequal(b,multi$name[multi$community==group]))
    data.frame(chart_tag=sets[[j0+1]][2],sd3_tag=code,community=group,
       cluster=length(g),other_RNA=length(rna),shared_RNA=length(intersect(g,rna)),
       shared_mixed_names=length(intersect(g,b)))
  }))
  lab$save(venn,"fig6-venn")
  c6 <- fig("6C")
  sh <- cor(c6[2:3],c6[4:5],use="pairwise.complete.obs")
  lab$save(data.frame(cluster=rownames(sh),sh),"fig6-shannon-correlation")
  d <- fig("6D")
  # Check the two blocks on their own scales. 两个矩阵各自核对量纲。
  std <- matrix(as.numeric(as.matrix(d[10:14,-1])),5)
  stopifnot(max(abs(rowMeans(std)),abs(apply(std,1,sd)-1))<1e-10)
  for(sym in names(m)[2:4]){
    v <- as.numeric(d[match(sym,d[[1]]),-1])
    stopifnot(abs(cor(v,m[[sym]][match(names(d)[-1],m[[1]])])-1)<1e-10)
  }
  list(jac=jac,r4=r4,co=co,pairs=nrow(z),modules=n_distinct(e$ID_new),venn=venn,sh=sh)
}

li_diversity <- function(lab,z){
  # Test group vs all others, and again vs healthy controls only. Adjust each family separately.
  # 每组对其余组、每组仅对健康人各做一轮。每轮按受体类型分别校正。
  starts <- which(z[[7]]=="disease_code_level2")
  stopifnot(length(starts)==2)
  out <- do.call(rbind,lapply(1:2,function(i){
    k <- c(5,2)[i]
    y <- z[[k]]
    group <- z[[k-1]]
    j <- starts[i]+1:28
    label <- z[[7]][j]
    stopifnot(setequal(label,group),!anyNA(y))
    calc <- function(only_healthy){
      vapply(label,function(g){
        if(only_healthy && g=="Healthy") return(NA_real_)
        second <- if(only_healthy) group=="Healthy" else group!=g
        wilcox.test(y[group==g],y[second],exact=FALSE,correct=TRUE)$p.value
      },numeric(1))
    }
    p <- calc(FALSE)
    alt <- calc(TRUE)
    # Drop the undefined healthy-vs-itself comparison before determining the number of tests.
    # 不可将健康组与其自身比较。先剔除该行，再确定校正次数。
    qalt <- rep(NA_real_,length(alt))
    qalt[!is.na(alt)] <- p.adjust(na.omit(alt),"BH")
    data.frame(receptor=names(z)[k],condition=label,n=as.numeric(table(group)[label]),
      p_others=p,p_paper=as.numeric(z[[8]][j]),bh_others=p.adjust(p,"BH"),
      bh_paper=as.numeric(z[[10]][j]),p_healthy=alt,bh_healthy=qalt)
  }))
  stopifnot(max(abs(out$p_others-out$p_paper),abs(out$bh_others-out$bh_paper))<1e-10)
  lab$save(out,"fig6-diversity")
  out
}
