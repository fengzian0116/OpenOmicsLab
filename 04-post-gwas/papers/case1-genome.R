# Lyu et al. 10.1038/s41467-026-79302-1. Figures 1 and 2 / 图 1 和 2。
# Run from repository root. Default chromosome 22. Add --full for all 22 autosomes (~2.2 GB).
# 在仓库根目录运行。默认只读 22 号染色体，加 --full 读 22 条常染色体。
if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("04-post-gwas/papers/common.R",local=TRUE,encoding="UTF-8")
  source("04-post-gwas/papers/genome-functions.R",local=TRUE,encoding="UTF-8")
  args <- commandArgs(trailingOnly=TRUE)
  if(any(!args %in% "--full")) stop("Expected no arguments or --full")
  full <- "--full" %in% args
  if(!all(vapply(c("data.table","R.utils"),requireNamespace,logical(1),quietly=TRUE)))
    stop('Run install.packages(c("data.table", "R.utils", "readxl", "digest")) in R')
  files <- read.csv("04-post-gwas/papers/gwas-files.csv",stringsAsFactors=FALSE)
  stopifnot(nrow(files)==132L,all(table(files$analysis,files$trait,files$chr)==1L),
            identical(sort(unique(files$chr)),1:22),!anyDuplicated(files$path))
  files <- files[full | files$chr==22,]
  io <- paper_input(1)
  base <- file.path(io$out,"gwas")
  cache <- file.path(base,"input")
  out <- file.path(base,if(full) "all" else "chr22")
  for(d in c(out,cache)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
  save <- function(z,f) write.csv(z,file.path(out,paste0(f,".csv")),row.names=FALSE)
  save(files,"inputs")

  # SD3 has one row per reported lead–trait combination. It has several blocks of repeated headers.
  # SD3 一行对应一个先导信号与性状的组合，只取第一个表头块。
  lead <- as.data.frame(readxl::read_excel("results/04-papers/case1.xlsx",sheet="SD3",
                                            range="A3:R66",.name_repair="check_unique"))
  stopifnot(nrow(lead)==63L,all(lead$Source.loci %in% c("EUR meta","EUREAS meta")))
  lead$analysis <- ifelse(lead$Source.loci=="EUR meta","EUR","EASEUR")
  lead <- lead[lead$Chr %in% files$chr,]
  lead$confirmed <- rep(FALSE,nrow(lead))
  lead$p_fractional_error <- rep(NA_real_,nrow(lead))
  results <- list()
  graphs <- list()
  # One chromosome at a time. Statistics are computed before any plotting reduction.
  # 分染色体读取，先对完整数据做统计，再压缩绘图坐标。
  for(pop in c("EUR","EASEUR")) {
    published <- read_published_hits(io,pop)
    for(trait in c("IBD","CD","UC")) {
      group <- paste(pop,trait)
      source_files <- files[files$analysis==pop & files$trait==trait,]
      coords <- list()
      for(i in seq_len(nrow(source_files))) {
        record <- source_files[i,]
        chr <- record$chr
        message(group," | chr ",chr)
        g <- read_gwas_input(record,cache)
        ok <- is.finite(g$P.value) & g$P.value>0 & g$P.value<=1
        x <- g[ok,]
        hit <- x[x$P.value<5e-8,]
        ref <- published[published$Disease==trait & published$Chr==chr,]
        results[[length(results)+1L]] <- data.frame(
          analysis=pop,trait,chr,rows=nrow(g),excluded=sum(!ok),below_1e_8=sum(x$P.value<1e-8),
          below_5e_8=nrow(hit),below_1e_7=sum(x$P.value<1e-7),compare_to_paper(hit,ref))
        h <- which(lead$analysis==pop & lead$Disease==trait & lead$Chr==chr)
        if(length(h)) {
          m <- match(lead[["Marker Name"]][h],hit$MarkerName)
          lead$p_fractional_error[h] <- abs(hit$P.value[m]/lead$P[h]-1)
          # SD3 P values are rounded. Audit the fractional deviation instead of exact equality.
          # SD3 的 P 值有舍入，记录相对误差并核对位置和等位基因。
          lead$confirmed[h] <- !is.na(m) & hit$BP[m]==lead$BP[h] &
            toupper(hit$Allele1[m])==lead$Allele1[h] & toupper(hit$Allele2[m])==lead$Allele2[h] &
            lead$p_fractional_error[h] < .005
        }
        coords[[i]] <- draw_coordinates(x,chr,full)
      }
      graphs[[group]] <- do.call(rbind,coords)
    }
  }
  all_chr <- do.call(rbind,results)
  totals <- aggregate(. ~ analysis + trait,all_chr[setdiff(names(all_chr),"chr")],sum)
  save(all_chr,"chromosomes")
  save(totals,"analyses")
  save(lead[c("analysis","Disease","Chr","BP","p_fractional_error","confirmed")],"leads")
  print(totals,row.names=FALSE)
  print(table(lead$confirmed,useNA="always"))
  plot_gwas(graphs,lead,full,out)
  writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
  # Save diagnostics even if a pinned-value check fails. 即使核对失败也保留差异表。
  fields <- c("absent","additional","allele_diff","effect_diff","se_diff","p_diff")
  stopifnot(sum(totals$matched)==if(full) 147256L else 2956L,
            all(totals[fields]==0),all(lead$confirmed))
  message("Checked / 已完成 ",out)
})
