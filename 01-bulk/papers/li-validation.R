# Li et al. Fig. 7E/F. Read text as data, including quoted fields split across cells.
# 只解析公开图表中的文本，对跨行保存的带引号字段先拼接再分列。
li_score_blocks <- function(x){
  parse_part <- function(lines){
    csv <- character()
    txt <- ""
    for(line in lines){
      txt <- paste0(txt,line)
      # Three arrays each have two delimiting quotes, even if they span cells.
      # 三组数组各有一对引号，凑齐后才结束一条记录。
      quotes <- nchar(gsub('[^"]',"",txt))
      stopifnot(quotes<=6L)
      if(quotes==6L){
        csv <- c(csv,txt)
        txt <- ""
      }
    }
    stopifnot(!nzchar(txt),length(csv)>0)
    ans <- read.csv(text=paste(csv,collapse="\n"),header=FALSE,quote='"',colClasses="character")
    stopifnot(ncol(ans)==11)
    ans
  }
  pivot <- match("PCA all features",x)
  stopifnot(!is.na(pivot),x[1]==x[pivot+1])
  list(parse_part(na.omit(x[2:(pivot-1)])),parse_part(x[(pivot+2):length(x)]))
}

li_measures <- function(y,pred,score){
  stopifnot(length(y)==length(score),length(y)==length(pred),setequal(y,0:1),
            all(pred %in% 0:1),all(is.finite(score)),all(score>=0 & score<=1))
  cm <- table(factor(y,0:1),factor(pred,0:1))
  n <- rowSums(cm)
  f1 <- 2*diag(cm)/(n+colSums(cm))
  # Midranks give a tied case-control pair half a win. Keep separate bounds for hidden digits.
  # 病例和对照同分给半分。上下界只衡量打破并列的可能范围。
  auc <- (sum(rank(score)[y==1])-n[2]*(n[2]+1)/2)/prod(n)
  groups <- table(factor(y,0:1),score)
  margin <- sum(groups[1,]*groups[2,])/(2*prod(n))
  c(rows=sum(n),positive=unname(n[2]),accuracy=mean(y==pred),
    balanced=mean(diag(cm)/n),weighted_F1=weighted.mean(f1,n),
    auc=unname(auc),lower=unname(auc-margin),upper=unname(auc+margin),
    disagreements_at_half=sum((score>.5)!=pred))
}

li_validation <- function(lab,figE,figF) {
  panels <- c(li_score_blocks(figE[[1]]),li_score_blocks(figF[[1]]))
  rows <- lapply(seq_along(panels),function(i){
    z <- panels[[i]]
    ref <- lab$read(10,i+4)
    key <- paste(z[[2]],z[[3]])
    idx <- match(key,paste(ref$Disease,ref$Cohort))
    stopifnot(!anyDuplicated(key),!anyNA(idx),!anyDuplicated(idx),nrow(z)==nrow(ref))
    ref <- ref[idx,]
    stopifnot(max(abs(as.matrix(ref[,4:7])-sapply(z[,4:7],as.numeric)))<1e-10)
    values <- t(vapply(seq_len(nrow(z)),function(j) {
      numbers <- function(k) as.numeric(strsplit(z[[k]][j],",",fixed=TRUE)[[1]])
      li_measures(numbers(11),numbers(10),numbers(9))
    },numeric(9)))
    data.frame(assay=if(i<3)"RNA" else "protein",features=if(i%%2)"selected" else "all",
      condition=ref$Disease,cohort=ref$Cohort,values,
      reported_acc=ref[[4]],reported_balanced=ref[[5]],reported_F1=ref[[6]],reported_auc=ref[[7]])
  })
  z <- do.call(rbind,rows)
  z$auc_gap <- z$auc-z$reported_auc
  z$within_tie_range <- z$reported_auc>=z$lower-1e-10 & z$reported_auc<=z$upper+1e-10
  stopifnot(max(abs(z$accuracy-z$reported_acc),abs(z$balanced-z$reported_balanced),
                abs(z$weighted_F1-z$reported_F1))<1e-10)
  lab$save(z,"fig7-external")
  avg <- aggregate(cbind(accuracy,balanced,weighted_F1,auc,reported_auc) ~ assay+features,z,mean)
  lab$save(avg,"fig7-external-means")
  z
}
