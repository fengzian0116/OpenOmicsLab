# Haney et al. doi 10.1038/s41467-026-78453-5. All four Source Data sheets.
local({
  source("03-spatial/papers/common.R", local = TRUE, encoding = "UTF-8")
  f <- paper_file(2)
  out <- dirname(f)
  get_panel <- function(s) readxl::read_excel(f, paste("Fig", s), skip = 1)
  # 2j. 表内 26 个距离使用总体标准差。The denominator is n, not n-1.
  a <- get_panel("2j")
  z <- function(x) (x-mean(x))/sqrt(mean((x-mean(x))^2))
  profile <- data.frame(um=a$distance_um, CD10=z(a$CD10_kernel_mean), OGN=z(a$OGN_kernel_mean))
  stopifnot(all(profile$um == seq(0,200,8)), max(abs(profile$CD10-a$CD10_zscore))<2e-6,
            max(abs(profile$OGN-a$OGN_zscore))<2e-6)
  peaks <- data.frame(marker=c("CD10","OGN"),
                      peak_um=profile$um[c(which.max(profile$CD10),which.max(profile$OGN))])
  save_table(peaks, "peaks", out)
  # 4h/5h. Caption determines the biological signal, despite identical column names.
  # 依据图注区分信号。计数是分子数，用区域总量作分母。
  compare <- function(s, normalized = FALSE) {
    b <- get_panel(s)
    stopifnot(nrow(b)==16, !anyDuplicated(b[1:2]), all(b$total_tx>0),
              all(abs(b$neuron_tx/b$total_tx - b$proportion)<1e-12))
    b$value <- if (normalized) b$proportion*1e6 else b$neuron_tx
    x <- xtabs(value ~ tissue + region_nn, b)[, c("EPI", "Close Stroma", "Far Stroma")]
    stopifnot(nrow(x) == 4)
    tests <- do.call(rbind, combn(colnames(x), 2, function(cols) {
      u <- x[,cols[1]]
      v <- x[,cols[2]]
      data.frame(panel=s, first=cols[1], second=cols[2],
                 scale=if(normalized) "per million" else "counts", median_paired_difference=median(u-v),
                 rank_sum=wilcox.test(u, v, exact=TRUE)$p.value,
                 signed_rank=wilcox.test(u,v,paired=TRUE,exact=TRUE)$p.value)
    }, simplify=FALSE))
    tests$adjusted <- p.adjust(tests$rank_sum, "BH")
    tests$paired_adjusted <- p.adjust(tests$signed_rank, "BH")
    list(test=tests, values=x)
  }
  m <- compare("4h")
  n <- compare("5h")
  comparisons <- rbind(m$test,n$test,compare("4h",TRUE)$test,compare("5h",TRUE)$test)
  save_table(comparisons, "regions", out)
  stopifnot(all(n$test$adjusted > 0.05), all(abs(m$test$adjusted-2/70)<1e-10),
            all(abs(m$test$paired_adjusted-0.125)<1e-10), identical(as.integer(peaks$peak_um),c(0L,96L)))
  # 5g. Count categories include unassigned and tied. Retain the denominator.
  # 不剔除未分配与并列条目，避免分母变小。
  g <- get_panel("5g")
  key <- c("CD10","OGN","PanCK","none","tie")
  counts <- as.matrix(g[paste0("n_in_",key)])
  ratios <- counts/g$n_neurons
  stopifnot(nrow(g)==9, all(rowSums(counts)==g$n_neurons),
            max(abs(ratios - as.matrix(g[paste0("frac_in_",key)]))) < 1e-10)
  # 各图等权与各计数等权。Neither choice makes images independent patients.
  summary5g <- do.call(rbind,lapply(split(seq_len(nrow(g)),g$lesion),function(idx) {
    data.frame(lesion=g$lesion[idx[1]],n_images=length(idx),category=key,
               equal_image=colMeans(ratios[idx,]), pooled=colSums(counts[idx,])/sum(g$n_neurons[idx]))
  }))
  save_table(summary5g, "image_weighting", out)
  # Fig 5g. Keep each image for the paper calculation, then collapse repeated image P14.
  # 按原表的图像计算，再合并同一切片编号的两张图。未推定 O10-1 和 O10-2 属于同一组织。
  by_image <- function(idx, collapse) {
    units <- sub("_.*", "", g$Image[idx])
    v <- counts[idx,,drop=FALSE]
    if (collapse) v <- rowsum(v, units)
    v <- v/rowSums(v)
    w <- do.call(rbind, combn(1:3,2,function(k){
      data.frame(lesion=g$lesion[idx[1]], merged=collapse, n=nrow(v),
                 first=key[k[1]], second=key[k[2]],
                 p=wilcox.test(v[,k[1]],v[,k[2]],exact=TRUE)$p.value)
    },simplify=FALSE))
    w$q <- p.adjust(w$p,"BH")
    w
  }
  im <- do.call(rbind, lapply(split(seq_len(nrow(g)),g$lesion), function(idx)
    rbind(by_image(idx,FALSE), by_image(idx,TRUE))))
  save_table(im, "image_tests", out)
  original <- subset(im,lesion=="Peritoneal" & !merged & first=="CD10")
  sensitivity <- subset(im,lesion=="Peritoneal" & merged & first=="CD10")
  stopifnot(nrow(original)==2L, nrow(sensitivity)==2L, all(abs(original$q-0.01190476)<1e-7),
            all(abs(sensitivity$q-0.04285714)<1e-7))
  discrepancy <- data.frame(panel="5g",contrast=paste(original$first,original$second,sep=" vs "),
                            caption=0.00119,notebook=0.0119,recomputed=original$q,
                            pooled_P14=sensitivity$q)
  save_table(discrepancy,"caption_audit",out)
  message("5g: caption mismatch / 图注值不一致. See caption_audit.csv")
  print(im)
  draw <- function() {
    pdf(file.path(out,"profiles.pdf"),width=10,height=4)
    on.exit(dev.off())
    par(mfrow=c(1,3),mar=c(4,4,2,1))
    col <- c("#246A73","#B85224")
    matplot(profile$um,profile[2:3],type="l",lty=1,col=col,lwd=2,main="Distance profile",
            xlab="Distance (micrometres)",ylab="Standardized kernel mean")
    legend("bottomleft",c("CD10","OGN"),lty=1,col=col,bty="n")
    for(s in c("4h","5h")){
      v <- if(s=="4h") m$values else n$values
      matplot(t(v),xaxt="n",type="b",lty=1,pch=16,main=paste("Panel",s),
              ylab="Transcript count",xlab="Region",col=1:4)
      axis(1,1:3,c("EPI","Close","Far"))
      legend("topleft",rownames(v),col=1:4,lty=1,bty="n",cex=.7)
    }
  }
  draw()
  print(peaks)
  print(comparisons)
  print(summary5g)
})
