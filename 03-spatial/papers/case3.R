# Zhao et al. doi 10.1038/s41467-026-78923-w. No model inference/API calls.
local({
  source("03-spatial/papers/common.R", local = TRUE, encoding = "UTF-8")
  f <- paper_file(3)
  out <- dirname(f)
  # Only the listed supplementary workbooks / 只提取清单中的工作簿。
  members <- c(paste0("Source Data/Figure ",3:6,".xlsx"),
               paste0("Source Data/Supplementary Figure ",1:11,".xlsx"))
  stopifnot(all(members %in% unzip(f,list=TRUE)$Name))
  unzip(f,files=members,exdir=out,junkpaths=TRUE)
  fig <- function(panel, cells) {
    path <- file.path(out, paste0("Figure ", substr(panel,1,1), ".xlsx"))
    as.data.frame(readxl::read_excel(path, sheet=paste("Figure",panel), range=cells))
  }
  source("03-spatial/papers/star-labels.R",local=TRUE,encoding="UTF-8")
  metrics <- star_labels(fig,out)
  # 3a. One-sample t test on random recalls. Work on the log scale for tiny P.
  # 数字太小会下溢，先取对数再比较。另算尾部频率，回答不同问题。
  ref <- fig("3a","A4:J9")
  perm <- fig("3a","A13:C25013")
  stopifnot(!anyDuplicated(perm[1:2]), all(table(perm$k)==5000))
  recall <- do.call(rbind,lapply(1:5,function(k) {
    draws <- perm[perm$k==k,3]
    target <- ref[k,2]
    fit <- t.test(draws,mu=target)
    interval <- fit$conf.int - target
    logp <- (log(2)+pt(-abs(fit$statistic),df=length(draws)-1,log.p=TRUE))/log(10)
    parts <- as.numeric(strsplit(as.character(ref[k,4]),"e",fixed=TRUE)[[1]])
    stopifnot(abs(mean(draws)-ref[k,3])<1e-9, abs(fit$statistic-ref[k,6])<1e-7,
              abs(logp-(log10(parts[1])+parts[2]))<1e-6,
              max(abs(interval-as.numeric(ref[k,9:10])))<1e-8)
    data.frame(k=k,hits=round(6*target),observed=target,permuted=mean(draws),
               t=unname(fit$statistic),log10_p=unname(logp),
               difference=mean(draws)-target,lower=interval[1],upper=interval[2],
               upper_tail=(1+sum(draws >= target-1e-12))/(1+length(draws)))
  }))
  save_table(recall,"recall",out)
  # 3b, 3c. Re-rank independently, then match by two keys rather than row order.
  # 同一数据集内排序。数据集和方法联合匹配，防止行顺序错配。
  tab <- fig("3b","A23:C113")
  mean_ref <- fig("3b","A4:B19")
  ranks <- fig("3c","A3:C93")
  names(tab)[3] <- "score"
  names(mean_ref)[2] <- "reference"
  stopifnot(!anyDuplicated(tab[1:2]), all(table(tab$Dataset,tab$Method)==1),
            all(tab$score>=0),all(tab$score<=1+1e-10))
  # Equal values share a rank, the next distinct value advances by one.
  # 并列不跳号。例如 1,2,2,3。另保留跳号排名作敏感性检查。
  tab$rank_new <- ave(-tab$score,tab$Dataset,FUN=function(v) match(v,sort(unique(v))))
  tab$competition <- ave(-tab$score,tab$Dataset,FUN=function(v) rank(v,ties.method="min"))
  check <- merge(tab,ranks,by=c("Dataset","Method"))
  summary <- merge(aggregate(cbind(score,rank_new)~Method,tab,mean),mean_ref,by="Method")
  stopifnot(nrow(check)==90,nrow(summary)==15,max(abs(summary$score-summary$reference))<1e-10)
  summary <- summary[order(-summary$score),]
  save_table(summary,"methods",out)
  mismatches <- subset(check,rank_new!=Rank)
  save_table(check,"rank_audit",out)
  stopifnot(nrow(mismatches)==0)
  # Leave-one-dataset-out sensitivity. The full benchmark has only six tasks.
  loo <- do.call(rbind,lapply(unique(tab$Dataset),function(d) {
    x <- subset(tab,Dataset!=d)
    avg <- sort(tapply(x$score,x$Method,mean),decreasing=TRUE)
    data.frame(omitted=d,first=names(avg)[1],second=names(avg)[2],
               lead=unname(avg[1]-avg[2]), L_STAR_minus_fixed=unname(avg["L-STAR"]-avg["Fixed_Consensus"]))
  }))
  save_table(loo,"leave_one_out",out)
  # 6b. 71 domain scores versus 10,000 random assignment means.
  # 按各域均分与按数据集等权的均值不同。置换检验只用于原始权重。
  observed <- fig("6b","A9:E80")
  null <- fig("6b","A84:B10084")[[2]]
  bench <- fig("6b","A4:D5")
  by_set <- aggregate(cbind(Annotated,Permutation)~Dataset,observed,mean)
  score <- mean(by_set$Annotated)
  tail_p <- (1+sum(null>=score))/(1+length(null))
  stopifnot(length(null)==10000, nrow(observed)==71, abs(score-bench[1,3])<1e-9,
            abs(tail_p-bench[1,4])<1e-10)
  save_table(by_set,"domain_scores",out)
  sim <- data.frame(domains=nrow(observed),mean_domain=mean(observed$Annotated),mean_dataset=score,
                    null_mean=mean(null),B=length(null),at_least=sum(null>=score),upper_tail=tail_p)
  save_table(sim,"similarity",out)
  source("03-spatial/papers/star-supplement.R",local=TRUE,encoding="UTF-8")
  intervals <- star_supplement(fig,metrics,tab,out)
  matched <- subset(intervals,(panel=="4" & subset=="annotated") | (panel=="5" & subset=="all"))
  stopifnot(nrow(matched)==6L, max(matched$max_abs_gap)<1e-7,
            all(loo$first=="L-STAR"),abs(summary$score[1]-.95990365)<1e-7)
  writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
  draw <- function(){
    pdf(file.path(out,"benchmark.pdf"),width=10,height=5)
    on.exit(dev.off())
    par(mfrow=c(1,2),mar=c(4,4,2,1))
    matplot(1:5,recall[c("observed","permuted")],type="b",pch=c(16,1),col=c("#037971","#A04B3E"),
            ylim=c(0,1),xlab="k",ylab="Recall",main="Best method in the top k")
    legend("topleft",c("Reported selection","Mean over shuffles"),pch=c(16,1),col=c("#037971","#A04B3E"),bty="n")
    hist(null,breaks=40,xlim=range(null,score),col="#8AC4BC",border="white",
         main="Randomized annotations",xlab="Mean similarity")
    abline(v=score,lwd=2,col="#A04B3E")
  }
  draw()
  print(recall)
  print(head(summary,3))
  print(table(competition_rank_matches=check$competition==check$Rank))
  print(loo)
  print(sim)
})
