# Recover GO membership independently of the published term statistics.
# 从公开注释重新确定 GO 成员，最后才与论文结果表对照。
bar_annotation <- function(entry,member,sql){
  stopifnot(nrow(entry)==1,startsWith(entry$url,"https://bioconductor.org/packages/"),
            grepl("^[a-f0-9]{64}$",entry$sha256))
  dest <- file.path("results/01-papers/cache",basename(entry$url))
  valid <- function(path) file.exists(path) && file.size(path)==entry$bytes &&
    identical(digest::digest(file=path,algo="sha256"),entry$sha256)
  if(!file.exists(dest)){
    part <- tempfile(tmpdir=dirname(dest))
    old <- options(timeout=max(900,getOption("timeout")))
    on.exit({options(old);unlink(part)})
    message("Bioconductor / 注释包 ",basename(dest))
    download.file(entry$url,part,mode="wb",method="libcurl",quiet=TRUE)
    if(!valid(part) || !file.rename(part,dest)) stop("Check annotation / 核对注释版本 ",dest)
  }
  if(!valid(dest)) stop("Archive changed / 文件版本与清单不符 ",dest)
  # Only the named SQLite database is extracted. Neither package is installed or attached.
  # 只解压指定的 SQLite 数据库，不安装旧包，也不运行包内脚本。
  dir <- tempfile()
  dir.create(dir)
  untar(dest,files=member,exdir=dir)
  db <- file.path(dir,member)
  stopifnot(file.exists(db))
  con <- DBI::dbConnect(RSQLite::SQLite(),db,flags=RSQLite::SQLITE_RO)
  on.exit(DBI::dbDisconnect(con),add=TRUE)
  DBI::dbGetQuery(con,sql)
}

bar_go <- function(lab,pairs,ref) {
  manifest <- read.csv("01-bulk/papers/barente-annotations.csv",colClasses="character")
  manifest$bytes <- as.numeric(manifest$bytes)
  lab$save(manifest,"annotation-inputs")
  links <- bar_annotation(manifest[1,],"org.Hs.eg.db/inst/extdata/org.Hs.eg.sqlite",
    "SELECT DISTINCT gene_id,go_id FROM genes JOIN go USING(_id)")
  # Retain all 3,311 pairs in the background, including pairs without a direct GO link.
  # 对照是其余所有探针对，包含没有直接 GO 记录的条目。后面单独改变这一假设。
  dat <- data.frame(row_id=seq_len(nrow(pairs)),probe=pairs[["SomaSeq ID"]],
                    rho=pairs[["Median Probe Pair Correlation"]])
  run_version <- function(index){
    message("Mapping probes / 注释匹配 ",manifest$version[index])
    probes <- bar_annotation(manifest[index,],"SomaScan.db/inst/extdata/SomaScan.sqlite",
      "SELECT probe_id AS probe,gene_id FROM probes")
    # Multiple proteins or lines of evidence can give the same pair-term match.
    # 对同一探针对和 GO 编号去重，避免一种蛋白的多条证据增加样本量。
    j <- merge(merge(dat,probes,by="probe"),links,by="gene_id")
    j <- unique(j[c("row_id","go_id")])
    sets <- split(j$row_id,j$go_id)
    sets <- sets[lengths(sets)>=3]
    analyze <- function(ids){
      a <- dat$rho[ids]
      b <- dat$rho[-ids]
      p <- wilcox.test(a,b,exact=FALSE,correct=TRUE)$p.value
      c(n=length(ids),within=median(a),outside=median(b),p=p)
    }
    tmp <- t(vapply(sets,analyze,numeric(4)))
    vals <- data.frame(term=rownames(tmp),tmp,row.names=NULL)
    vals$q <- p.adjust(vals$p,"BH")
    vals$delta <- vals$within-vals$outside
    # A limited background sensitivity analysis on the two examples named in the article.
    # 改变两项示例的背景，只与具有至少一项直接 GO 注释的其他配对比较。
    highlighted <- c("GO:0005615","GO:0005576")
    se <- do.call(rbind,lapply(highlighted,function(term){
      ids <- sets[[term]]
      bg <- setdiff(unique(j$row_id),ids)
      a <- dat$rho[ids]
      b <- dat$rho[bg]
      data.frame(version=manifest$version[index],term,annotated_bg=length(bg),
        adjusted_background_delta=median(a)-median(b),
        raw_p_annotated=wilcox.test(a,b,exact=FALSE,correct=TRUE)$p.value)
    }))
    info <- data.frame(version=manifest$version[index],unmatched=sum(!dat$probe %in% probes$probe),
      pairs_with_GO=n_distinct(j$row_id),terms=nrow(vals),discoveries=sum(vals$q<.05),
      positive=sum(vals$q<.05 & vals$delta>0))
    list(tests=vals,examples=se,info=info)
  }
  old <- run_version(2)
  alt <- run_version(3)
  z <- old$tests
  k <- match(z$term,ref[[1]])
  stopifnot(!anyNA(k),!anyDuplicated(k),nrow(z)==nrow(ref),all(z$n==ref[[2]][k]),
    max(abs(z$within-ref[[3]][k]),abs(z$outside-ref[[4]][k]),
        abs(z$delta-ref[[5]][k]))<1e-10,
    max(abs(log(z$p/ref[[6]][k])),abs(log(z$q/ref[[7]][k])))<1e-7)
  both <- merge(z,alt$tests,by="term",suffixes=c("_v7","_v10"),all=TRUE)
  lab$save(both,"fig2-go-versions")
  info <- rbind(old$info,alt$info)
  lab$save(info,"fig2-go-provenance")
  lab$save(rbind(old$examples,alt$examples),"fig2-go-background")
  list(info=info,stats=z,same_n=sum(both$n_v7==both$n_v10,na.rm=TRUE))
}
