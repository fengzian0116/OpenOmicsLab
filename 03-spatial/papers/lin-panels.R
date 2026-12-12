# Lin et al. 10.1038/s41467-026-77518-9. Additional panels / 更多原表核对。
# Only summaries leave each function. No grouping by row order for unknown IDs.
# 只汇总可识别的单位。无条形码时，不假定两行来自相同点位。
lin_panels <- function(f, out) {
  read <- function(panel) as.data.frame(readxl::read_excel(f, panel))
  # Fig 2c. Each of 22 cell types repeats the number of sites.
  # 每个点位的 22 个预测比例分成 22 行。直接数行会把样本量放大。
  x <- read("Fig2c")
  n <- table(x$celltype, x$ring)
  stopifnot(identical(dim(n), c(22L, 3L)), all(n[,"Core"]==3633), all(n[,"Halo"]==12232),
            all(n[,"Other"]==13425), all(x$proportion>=0 & x$proportion<=1))
  stats <- aggregate(proportion~celltype+ring, x, function(z) c(n=length(z), mean=mean(z),
                         q25=unname(quantile(z,.25)), median=median(z),q75=unname(quantile(z,.75))))
  rings <- data.frame(stats[1:2], stats$proportion)
  save_table(rings,"rings",out)
  print(subset(rings, celltype=="Osteoblast"))
  # 2d, 2e, 4a. These sheets provide adjusted P. Do not adjust twice.
  # 原始检验统计量未提供。以表内校正 P 和符号重建方向，改变效应阈值。
  de <- function(s) {
    tab <- read(s)
    direction <- ifelse(tab$p_val_adj >= .05,"noSig",ifelse(tab$avg_log2FC > 0,"Up","Down"))
    stopifnot(!anyNA(tab[,1:4]), all(direction==tab[[4]]))
    data.frame(panel=s,features=nrow(tab),up=sum(direction=="Up"),down=sum(direction=="Down"),
               zero_p=sum(tab$p_val_adj==0),both=sum(direction!="noSig" & abs(tab$avg_log2FC)>=1))
  }
  contrasts <- do.call(rbind,lapply(c("Fig2d","Fig2e","Fig4a"),de))
  save_table(contrasts, "gene_thresholds",out)
  # 2f, 2g. Align sets by ID. A t statistic is not the original score.
  # 检查两组通路 t 值的一致性，缺少逐样本得分无法重跑原 GSVA。
  pathways <- merge(read("Fig2f"),read("Fig2g"),by="id",suffixes=c("_core","_halo"))
  stopifnot(nrow(pathways)==50L, !anyDuplicated(pathways$id))
  path_dirs <- as.data.frame(table(core=pathways$threshold_core,halo=pathways$threshold_halo))
  rho <- cor(pathways$t_core,pathways$t_halo,method="spearman")
  save_table(path_dirs,"pathways",out)
  message("Core/halo pathway t, Spearman rho = ",round(rho,4))
  # 3c/d. Each pair is unordered. Do not interpret integer codes as correlations.
  # 22 种细胞产生 231 个无序组合。另做表内 BH 敏感性分析。
  pair <- function(s) {
    a <- read(s)
    key <- paste(pmin(a$xName,a$yName),pmax(a$xName,a$yName),sep="/")
    stopifnot(nrow(a)==choose(22,2), !anyDuplicated(key), all(a$xName!=a$yName),
              all(a$corr %in% -1:1),all(a$p.value>=0 & a$p.value<=1))
    data.frame(key,code=a$corr,p=a$p.value,bh=p.adjust(a$p.value,"BH"))
  }
  pairs <- merge(pair("Fig3c"),pair("Fig3d"),by="key",suffixes=c("_s","_n"))
  stopifnot(nrow(pairs)==231)
  cross <- as.data.frame(table(sclerotic=pairs$code_s, non_sclerotic=pairs$code_n))
  save_table(cross,"cooccurrence",out)
  cutoffs <- data.frame(panel=c("Fig3c","Fig3d"),
                        p_below_05=c(sum(pairs$p_s<.05),sum(pairs$p_n<.05)),
                        bh_below_05=c(sum(pairs$bh_s<.05),sum(pairs$bh_n<.05)))
  save_table(cutoffs,"cooccurrence_thresholds",out)
  # 4e. Only positive entries appear in the sheet. Quantify sensitivity to zeros.
  # 表内只见正数。假设未列值为零是一项敏感性分析，不能填作实测值。
  tab <- read("Fig4e & Supp Fig5c")
  stopifnot(all(tab$expression>0))
  test_marker <- function(z, fill) {
    s <- z$expression[z$group=="Sclerotic"]
    n <- z$expression[z$group=="Non-sclerotic"]
    sns <- c(length(s),length(n))
    if (fill) {
      s <- c(s, numeric(6016-length(s)))
      n <- c(n, numeric(676-length(n)))
    }
    data.frame(gene=z$gene[1],zero_scenario=fill,s_given=sns[1],n_given=sns[2],
               s_mean=mean(s), n_mean=mean(n),mean_change=mean(s)-mean(n),
               p=wilcox.test(s,n,exact=FALSE,correct=TRUE)$p.value)
  }
  marker <- do.call(rbind,lapply(c(FALSE,TRUE),function(fill) {
    y <- do.call(rbind,lapply(split(tab,tab$gene),test_marker,fill=fill))
    y$q <- p.adjust(y$p,"BH")
    y
  }))
  save_table(marker,"markers",out)
  draw <- function() {
    pdf(file.path(out,"rings_and_pathways.pdf"),width=10,height=5)
    on.exit(dev.off())
    par(mfrow=c(1,2),mar=c(5,4,3,1))
    z <- subset(rings,celltype=="Osteoblast")
    plot(1:3,z$median,ylim=range(0,z$q75),pch=16,col="#246A73",xaxt="n",xlab="Compartment",
         ylab="Osteoblast share",main="Median and interquartile range")
    segments(1:3,z$q25,1:3,z$q75,col="#246A73",lwd=2)
    axis(1,1:3,z$ring)
    plot(pathways$t_core,pathways$t_halo,pch=16,col="#246A73",xlab="Core t",ylab="Halo t",
         main=paste("Hallmark sets, Spearman rho =",round(rho,2)))
    abline(h=0,v=0,lty=2,col="#999999")
  }
  draw()
  print(contrasts)
  print(cutoffs)
  print(subset(marker,gene %in% c("COL1A1","BGLAP","SPARC")))
}
