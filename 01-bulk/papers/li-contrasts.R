# Reconstruct Fig. 2A per comparison, then count distinct genes across them.
# 每个比较单独校正，最后才跨比较数独立基因。
li_contrasts <- function(lab,fig,compare_atlas=NULL) {
  tabs <- readxl::excel_sheets(lab$file(5))
  key <- read.csv("01-bulk/papers/li-conditions.csv")
  labels <- tabs
  stopifnot(all(key$sheet %in% tabs),!anyDuplicated(key$sheet))
  labels[match(key$sheet,tabs)] <- key$condition
  target <- fig[1:97,1:3]
  stopifnot(!anyDuplicated(labels),!anyDuplicated(target$disease),
            setequal(labels,target$disease),all(fig[101,1:3]==c("ID","NES","p.adjust")))
  assigned <- match(labels,target$disease)
  ids <- hits <- vector("list",length(tabs))
  rows <- vector("list",length(tabs))
  for(i in seq_along(tabs)){
    if(i==1 || i%%10==0 || i==length(tabs)) message("DE / 差异表 ",i,"/",length(tabs))
    z <- lab$read(5,tabs[i],skip=as.integer(i==1))
    z <- z[!is.na(z$pvalue),]
    stopifnot(all(c("gene_id","log2FoldChange","stat","pvalue","padj") %in% names(z)),
              !anyDuplicated(z$gene_id),!anyNA(z$gene_id))
    eligible <- !is.na(z$padj)
    # The supplied columns encode a two-sided Wald test. Use the authors' eligible rows.
    # 由 Wald 统计量还原双侧 P。有效检验集合用原表标出的可校正行。
    p <- 2*pnorm(-abs(z$stat))
    q <- p.adjust(z$pvalue[eligible],"BH")
    inc <- z$log2FoldChange[eligible]>0
    keep <- q<.05
    ids[[i]] <- z$gene_id[eligible]
    hits[[i]] <- ids[[i]][keep]
    if(is.function(compare_atlas)) compare_atlas(labels[i],z[eligible,])
    rows[[i]] <- data.frame(condition=labels[i],tested=length(q),up=sum(keep & inc),
      down=sum(keep & z$log2FoldChange[eligible]<0),hits=sum(keep),
      up_paper=as.numeric(target$up[assigned[i]]),down_paper=as.numeric(target$down[assigned[i]]),
      max_p_error=max(abs(p-z$pvalue)),max_bh_error=max(abs(q-z$padj[eligible])),
      decision_changes=sum(keep!=(z$padj[eligible]<.05)),at_one_percent=sum(q<.01))
  }
  tab <- do.call(rbind,rows)
  lab$save(tab,"fig2-contrasts")
  stopifnot(all(tab$up+tab$down==tab$hits),all(tab$up==tab$up_paper),
            all(tab$down==tab$down_paper),max(tab$max_p_error,tab$max_bh_error)<1e-11,
            sum(tab$decision_changes)==0)
  all_ids <- unique(unlist(ids,use.names=FALSE))
  times <- table(factor(unlist(hits,use.names=FALSE),levels=all_ids))
  tally <- data.frame(significant_in=0:length(tabs),genes=tabulate(as.integer(times)+1,
                         nbins=length(tabs)+1))
  stopifnot(sum(tally$genes)==length(all_ids),sum(tally$significant_in*tally$genes)==sum(tab$hits))
  lab$save(tally,"fig2-repeat-counts")
  list(tab=tab,tested=length(all_ids),distinct=sum(times>0),tally=tally)
}
