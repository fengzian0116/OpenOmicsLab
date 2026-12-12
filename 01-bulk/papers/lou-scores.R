# Rank interpretation of the ROC area. A tied positive–negative pair earns half a point.
# 按正负样本两两比较理解 ROC 面积，同分记半分。
lou_auc <- function(y,score) {
  stopifnot(length(y)==length(score),setequal(unique(y),0:1),all(is.finite(score)))
  a <- sum(y==1)
  b <- sum(y==0)
  (sum(rank(score,ties.method="average")[y==1])-a*(a+1)/2)/(a*b)
}

lou_roc <- function(y,score) {
  cut <- c(Inf,sort(unique(score),decreasing=TRUE))
  x <- vapply(cut,function(t) mean(score[y==0]>=t),numeric(1))
  z <- vapply(cut,function(t) mean(score[y==1]>=t),numeric(1))
  area <- sum(diff(x)*(head(z,-1)+tail(z,-1))/2)
  stopifnot(abs(lou_auc(y,score)-area)<1e-12)
  data.frame(fpr=x,tpr=z)
}

# Stratify on outcome. In each draw, use identical participants for both models.
# 分层抽样，同一轮两个模型抽到完全相同的人。区间只反映固定预测的重采样变异。
lou_resample <- function(y,a,b,replicates=2000L) {
  one <- which(y==1)
  zero <- which(y==0)
  sims <- replicate(replicates,{
    k <- c(sample(one,replace=TRUE),sample(zero,replace=TRUE))
    aa <- lou_auc(y[k],a[k])
    bb <- lou_auc(y[k],b[k])
    c(first=aa,second=bb,difference=aa-bb)
  })
  bounds <- t(apply(sims,1,quantile,probs=c(.025,.975),names=FALSE))
  u <- lou_auc(y,a)
  v <- lou_auc(y,b)
  data.frame(quantity=rownames(bounds),estimate=c(u,v,u-v),lower=bounds[,1],upper=bounds[,2])
}

lou_score_audit <- function(lab) {
  # Order the rows by validation key. Some worksheets have a different sample order.
  # 按键匹配。仅保留分组统计，不导出验证集分数或标识。
  read_scores <- function(file,sheet) {
    d <- lab$read(file,sheet,.name_repair="minimal")
    re <- if(file==9) c(1,2,4) else c(1,3,2)
    x <- d[,re]
    names(x) <- c("key","y","score")
    stopifnot(!anyDuplicated(x$key),!anyNA(x),all(x$score>=0 & x$score<=1))
    x
  }
  by_key <- function(x,other) {
    stopifnot(setequal(x$key,other$key))
    z <- other[match(x$key,other$key),]
    stopifnot(all(z$y==x$y))
    z
  }
  sets <- list(
    NC=list(file=9,summary=1,sheets=c(2,3,6,7,4,5),digits=c(3,rep(2,5))),
    DC=list(file=9,summary=8,sheets=c(9,10,11),digits=rep(2,3)),
    followup=list(file=11,summary=1,sheets=c(6,4,3,5,2,7),digits=rep(4,6))
  )
  # Sheet numbers follow the publisher's files. Compare reported and observed precision explicitly.
  # 记录每行显示的小数位，避免把合理的舍入误当成分析差异。
  audit <- do.call(rbind,lapply(names(sets),function(name) {
    spec <- sets[[name]]
    a <- lab$read(spec$file,spec$summary,.name_repair="minimal")
    do.call(rbind,lapply(seq_along(spec$sheets),function(i) {
      d <- read_scores(spec$file,spec$sheets[i])
      roc <- lou_roc(d$y,d$score)
      auc <- lou_auc(d$y,d$score)
      data.frame(set=name,method=a$Type[i],sheet=spec$sheets[i],positive=sum(d$y==1),
                 negative=sum(d$y==0),reported=a$test[i],observed=auc,
                 difference=auc-a$test[i],agrees=abs(auc-a$test[i])<=.5*10^(-spec$digits[i]))
    }))
  }))
  lab$save(audit,"validation_auc")
  diagnosis <- read_scores(9,5)
  clinical <- by_key(diagnosis,read_scores(9,3))
  other <- read_scores(9,11)
  first <- read_scores(11,2)
  transcript <- by_key(first,read_scores(11,3))
  read_source <- function(j,cols) {
    a <- lab$read_source(j)[-1,cols]
    data.frame(key=a[[1]],y=as.numeric(a[[2]]),score=as.numeric(a[[3]]))
  }
  src_d <- by_key(diagnosis,read_source("fig2D",c(1,2,4)))
  src_g <- by_key(first,read_source("fig4G",c(1,3,2)))
  src_h <- by_key(first,read_source("fig4H",1:3))
  stopifnot(max(abs(src_d$score-diagnosis$score))<1e-10,max(abs(src_g$score-first$score))<1e-10,
            all(first$score==transcript$score))
  # The transcriptomic supplement and panel H differ. Report both without overwriting the file.
  # 转录组附表与图 H 的分数不同，同时报告两个版本。
  overlap <- data.frame(contrast=c("multi_vs_RNA_supplement","RNA_supplement_vs_H"),
                        identical_scores=c(sum(first$score==transcript$score),
                                           sum(abs(transcript$score-src_h$score)<1e-12)),
                        max_error=c(0,max(abs(transcript$score-src_h$score))),
                        second_auc=c(lou_auc(transcript$y,transcript$score),lou_auc(src_h$y,src_h$score)))
  lab$save(overlap,"score_version")
  cm <- table(actual=diagnosis$y,predicted=as.integer(diagnosis$score>=.5))
  lab$save(as.data.frame(cm),"confusion")
  set.seed(20261213)
  uncertainty <- rbind(data.frame(pair="Multi vs clinic",lou_resample(diagnosis$y,diagnosis$score,clinical$score)),
                       data.frame(pair="G vs H",lou_resample(first$y,first$score,src_h$score)))
  lab$save(uncertainty,"paired_bootstrap")

  # Test the endpoint coding against only the validation keys and follow-up outcomes.
  # 仅核对验证集的匿名键和结局编码。发现集的稳定组排除规则不能直接套给验证集。
  at <- function(range,type) readxl::read_excel(lab$file(3),range=range,col_names=FALSE,
                                                 col_types=type,.name_repair="minimal")[[1]]
  id <- at("B133:B156","text")
  outcome <- at("AC133:AC156","numeric")[match(first$key,id)]
  stopifnot(!anyNA(outcome),!anyDuplicated(id),all((outcome<=0)==(first$y==1)))
  lab$save(data.frame(stratum=c("improved","stable","worse"),
                      n=c(sum(outcome>0),sum(outcome==0),sum(outcome<0)),
                      validation_label=c(0,1,1)),"validation_endpoint")
  list(audit=audit,correct=sum(diag(cm)),auc=c(lou_auc(diagnosis$y,diagnosis$score),
       lou_auc(other$y,other$score),lou_auc(first$y,first$score),lou_auc(src_h$y,src_h$score)),
       curves=lapply(list(diagnosis,other,first,src_h),function(d)lou_roc(d$y,d$score)))
}
