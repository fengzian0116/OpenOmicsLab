# Lyu et al. 10.1038/s41467-026-79302-1. Figures 3–4 and supporting analyses.
# 图 1–2 的原始汇总统计见 case1-genome.R。此处从关联筛选追到图 3–4。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("04-1",c(2,6))
  # MOESM numbers identify publisher files, not the numbers printed on supplementary tables.
  # MOESM 是附件文件号。限定行数避开工作表底部的大量空格式行。
  sd_tab <- function(i) lab$read(2,paste0("SD",i),skip=1,n_max=2500)
  source_tab <- function(x) lab$read(6,x,skip=3)
  candidates <- sd_tab(23)
  genes <- unique(candidates[c("Gene ID","Gene Name","Chr","Start","End","Reported resources")])
  stopifnot(!anyDuplicated(genes[["Gene ID"]]),!anyDuplicated(genes[["Gene Name"]]))

  # A gene can be tested in several models. Take the union over passing rows, then count genes.
  # 同一基因有多行。先筛 PIP，再对基因去重。优先表中的每一行不一定都超过 0.5。
  method <- c("TWAS","APA-WAS","AS-WAS","cell type-specific")
  selection <- do.call(rbind,lapply(seq_along(method),function(i) {
    j <- c(10,13,16,20)[i]
    fine <- sd_tab(j)
    extra <- sd_tab(j+1)
    stopifnot(all(fine$PIP>=0 & fine$PIP<=1),!anyNA(fine[["Gene Name"]]))
    high <- unique(fine[["Gene Name"]][fine$PIP>.5])
    outside <- unique(extra[["Gene Name"]])
    integrated <- unique(candidates[["Gene ID"]][startsWith(candidates$Model,method[i])])
    data.frame(method=method[i],listed=n_distinct(fine[["Gene Name"]]),
               any_PIP_above_half=length(high),outside=n_distinct(outside),
               union_after_cut=length(union(high,outside)),final_SD23=length(integrated))
  }))
  lab$save(selection,"selection")
  # Position + chromosome fixes the unit of counting when display labels are truncated.
  # 还原基因区间中点。保留未匹配的行，不按星号截断的短标签合并。
  midpoint <- paste(genes$Chr,floor((genes$Start+genes$End)/2),sep=":")
  stopifnot(!anyDuplicated(midpoint))
  make_map <- function(cell) {
    f <- source_tab(if(cell) "Supplementary Figure 3" else "Figure 3")
    use <- grepl(if(cell) "^cell type-specific" else "^(TWAS|APA-WAS|AS-WAS)",candidates$Model)
    subset <- candidates[use & !grepl("TWAS gene",candidates[["Reported resources"]]),]
    by_gene <- tapply(subset$Disease,subset[["Gene ID"]],function(x)
                       paste(c("CD","IBD","UC")[c("CD","IBD","UC") %in% x],collapse=","))
    m <- match(paste0("chr",f$Chromosome,":",f$Position),midpoint)
    id <- genes[["Gene ID"]][m]
    phenotypes <- unname(by_gene[id])
    hit <- !is.na(m)
    stopifnot(!anyDuplicated(id[hit]),setequal(names(by_gene),id[hit]),
              all(phenotypes[hit]==f$Phenotype[hit]))
    data.frame(figure=if(cell) "S3" else "3",chr=f$Chromosome,midpoint=f$Position,
               id=id,matched=hit,phenotype=phenotypes,
               label_agrees=startsWith(genes[["Gene Name"]][m],
                                       sub("[*]$","",f[["Prioritized candidate gene"]])))
  }
  bulk <- make_map(FALSE)
  cell <- make_map(TRUE)
  lab$save(rbind(bulk,cell),"coordinate_audit")
  a <- na.omit(bulk$id)
  b <- na.omit(cell$id)
  classes <- c("CD","IBD","UC","CD,IBD","CD,UC","IBD,UC","CD,IBD,UC")
  counts <- rbind(Bulk=table(factor(bulk$phenotype,classes)),
                  Cell=table(factor(cell$phenotype,classes)))
  lab$save(data.frame(phenotype=classes,bulk=counts[1,],cell=counts[2,]),"phenotypes")

  # Decode the 18 lists, then count how often each token appears. Keep dates for inspection.
  # 重新拆开 18 组列表，检查独有与共享基因。疑似日期的字符串另行记录。
  sup <- source_tab("Supplementary Figure 4")
  sets <- strsplit(sup[["Complete gene list"]],"; ",fixed=TRUE)
  freq <- table(unlist(sets))
  exclusive <- vapply(sets,function(w) sum(freq[w]==1),integer(1))
  stopifnot(all(lengths(sets)==sup[["Total genes"]]),all(exclusive==sup[["Unique genes"]]),
            all(lengths(sets)-exclusive==sup[["Shared genes"]]))
  lab$save(data.frame(analysis=sup[[1]],total=lengths(sets),exclusive=exclusive,
                       shared=lengths(sets)-exclusive),"list_overlap")
  lab$save(data.frame(missing_from_S4=setdiff(genes[["Gene Name"]],names(freq)),
                       missing_from_SD23=setdiff(names(freq),genes[["Gene Name"]])),"name_mismatch")

  # Figure 4. Distinguish records, links and the two kinds of endpoints.
  # 图 4。来源记录、无重复连线、基因和化合物是四种计数单位。
  links <- sd_tab(32)
  figure4 <- source_tab("Figure 4")
  phase <- links[["Max Phase"]]
  rule <- c("2","3","4","APPROVED","APPROVED'","PHASE 2","PHASE 3","PHASE 2/3")
  link_counts <- function(include) {
    z <- links[include,]
    c(genes=n_distinct(z[[1]]),compounds=n_distinct(z[[3]]),pairs=nrow(unique(z[c(1,3)])))
  }
  phase_summary <- rbind(all=link_counts(seq_len(nrow(links))),
                         exact=link_counts(phase %in% rule),
                         include_mixed=link_counts(phase %in% rule | startsWith(phase,"APPROVED,")))
  lab$save(data.frame(rule=rownames(phase_summary),phase_summary),"phase_rules")
  k <- unique(links[phase %in% rule,c(1,3,9)])
  pair <- function(g,d) paste(g,d,sep="|")
  A <- pair(k[[1]],k[[2]])
  B <- pair(figure4[[1]],figure4[[2]])
  stopifnot(setequal(A,B))
  nk <- paste(A,k[[3]])
  nf <- paste(B,figure4[[3]])
  resource_diff <- length(setdiff(nf,nk))
  lab$save(data.frame(records=nrow(figure4),unique_pairs=n_distinct(B),resource_only_in_figure=resource_diff,
                      resource_only_in_SD32=length(setdiff(nk,nf))),"resource_audit")

  # Hypergeometric upper tail. P(X >= k) equals 1 - P(X <= k-1).
  # 从 N 个背景基因里取 n 个，其中 M 个是差异基因。观察到至少 k 个重叠的概率。
  h <- sd_tab(28)
  group <- cumsum(is.na(h[[2]]) & !is.na(h[[1]]))
  h$set <- c("Prioritized","Bulk","Cell-specific")[group]
  h <- h[!is.na(h[[2]]),]
  names(h) <- c("cell","published","N","M","n","k","set")
  h$computed <- with(h,phyper(k-1,M,N-M,n,lower.tail=FALSE))
  h$one_too_high <- with(h,phyper(k,M,N-M,n,lower.tail=FALSE))
  h$expected_overlap <- with(h,n*M/N)
  h$relative_error <- abs(h$computed/h$published-1)
  stopifnot(max(h$relative_error)<.0005,identical(h$set,rep(c("Prioritized","Bulk","Cell-specific"),each=4)))
  lab$save(h,"enrichment")

  # Only concordant records appear here. There is no unbiased denominator for concordance.
  # 已筛选的同向记录不能还原全部受检基因中的一致率。
  concordance <- do.call(rbind,lapply(29:31,function(j) {
    u <- sd_tab(j)
    data.frame(table=j,rows=nrow(u),genes=n_distinct(u[[1]]),
               agree=sum(sign(u[[2]])==sign(u[[3]])),FDR_le_05=sum(u[[5]]<=.05))
  }))
  lab$save(concordance,"direction")

  figure_pdf(lab,"figures",{
    par(mar=c(5,4.6,3.5,1.2))
    barplot(counts,beside=TRUE,las=1,col=c("#157572","#C46B33"),border=NA,
            main="Phenotypes after matching gene coordinates",ylab="Distinct genes",
            legend.text=c("Bulk (Fig. 3)","Cell-specific (Fig. S3)"),
            args.legend=list(bty="n",x="topright"),cex.names=.8)
    par(mar=c(4.6,5,3,1))
    degree <- table(unique(figure4[1:2])[[1]])
    barplot(table(as.integer(degree)),border=NA,col="#34768A",
            xlab="Distinct compound labels linked to one gene",ylab="Genes",
            main="44 genes, 221 compound labels, 230 distinct links")
    par(mar=c(4.4,10,3.5,1.2))
    at <- barplot(-log10(h$computed),names.arg=paste(h$set,h$cell),horiz=TRUE,cex.names=.78,
                  xlim=c(0,1.04*max(-log10(h$one_too_high))),
                  col=rep(c("#237469","#736693","#C46B33"),each=4),border=NA,
                  main="Why the inclusive upper tail matters",xlab="-log10(P)")
    points(-log10(h$one_too_high),at,pch=1,cex=1.1)
    legend("topright","Hollow points use P(X > k)",pch=1,bty="n")
  })
  obs <- c(bulk=length(a),cell=length(b),both=length(intersect(a,b)),any=length(union(a,b)),
           new_locus_genes=n_distinct(sd_tab(22)[[1]]),unmatched=sum(!bulk$matched),
           high_cell_PIP=selection$any_PIP_above_half[4],unique_to_one_set=sum(freq==1),
           gene_labels=n_distinct(figure4[[1]]),compound_labels=n_distinct(figure4[[2]]),
           links=n_distinct(A),resource_disagreements=resource_diff,
           enrichment_rows=nrow(h),concordant_rows=sum(concordance$agree))
  target <- c(bulk=248,cell=134,both=67,any=315,new_locus_genes=88,unmatched=1,
              high_cell_PIP=152,unique_to_one_set=218,gene_labels=44,compound_labels=221,
              links=230,resource_disagreements=2,enrichment_rows=12,concordant_rows=418)
  lab$finish(obs,target)
})
