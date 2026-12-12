# Read published quantitative inputs only. Never source code from a downloaded attachment.
# 只读取论文公开的数据文件，不执行附件中的代码。
figure_lab <- function(id, attachments, section="figures") {
  stopifnot(section %in% c("figures","refit","atlas"))
  deps <- if(id=="02-1") "digest" else c("digest","readxl")
  if(!all(vapply(deps,requireNamespace,logical(1),quietly=TRUE)))
    stop('In R / 请在 R 中运行 install.packages(c("digest","readxl"))')
  ref <- read.csv("docs/figure-inputs.csv",stringsAsFactors=FALSE)
  entry <- ref[ref$id==id & ref$attachment %in% attachments,]
  stopifnot(setequal(entry$attachment,attachments),nrow(entry)==length(attachments),
            all(grepl(paste0("^https://(pmc-oa-opendata[.]s3[.]amazonaws[.]com|static-content[.]springer[.]com|",
                             "ndownloader[.]figshare[.]com/files|raw[.]githubusercontent[.]com/mitroe/AtlasCompleteness)/"),
                      entry$url)),all(grepl("^[0-9a-f]{64}$",entry$sha256)))
  index <- read.csv("docs/papers.csv",stringsAsFactors=FALSE)
  entry$doi <- index$doi[match(entry$id,index$id)]
  stopifnot(!anyNA(entry$doi))
  chapter <- substr(id,1,2)
  number <- sub("^..-","",id)
  base <- file.path("results",paste0(chapter,"-papers"))
  cache <- file.path(base,"cache")
  out <- file.path(base,paste0("case",number),section)
  for(d in c(cache,out)) dir.create(d,recursive=TRUE,showWarnings=FALSE)
  save <- function(x,name) write.csv(x,file.path(out,paste0(name,".csv")),row.names=FALSE,
                                      fileEncoding="UTF-8")
  get_input <- function(i) {
    e <- entry[i,]
    valid <- function(p) file.exists(p) && file.size(p)==e$bytes &&
      identical(digest::digest(file=p,algo="sha256"),e$sha256)
    filename <- if(id=="02-1" && e$attachment==1) "Tabula_Sapiens_metadata.csv" else basename(e$url)
    dest <- file.path(cache,filename)
    # Reuse a verified download from an earlier quick run. 同一哈希的入门课文件可复用。
    old <- c(file.path(base,paste0("case",number,".xlsx")),
             file.path(base,paste0("case",number),basename(e$url)),
             file.path(base,basename(e$url)))
    if(!file.exists(dest)) {
      for(p in old) if(valid(p)) return(p)
      part <- tempfile(tmpdir=cache)
      opt <- options(timeout=max(getOption("timeout"),600))
      on.exit({options(opt);unlink(part)})
      hosts <- unique(c(e$url,sub("s3.amazonaws.com","s3.us-east-1.amazonaws.com",e$url,fixed=TRUE)))
      for(u in hosts) {
        message("Downloading / 下载 ",u)
        status <- try(utils::download.file(u,part,method="libcurl",mode="wb",quiet=TRUE),silent=TRUE)
        if(isTRUE(status==0L) && valid(part) && file.rename(part,dest)) break
      }
    }
    if(!valid(dest)) stop("Missing file or SHA-256 mismatch / 文件缺失或版本不符 ",dest)
    dest
  }
  paths <- setNames(vapply(seq_len(nrow(entry)),get_input,character(1)),entry$attachment)
  save(entry,"sources")
  path <- function(n) paths[[as.character(n)]]
  sheet <- function(n,tab,...) {
    as.data.frame(readxl::read_excel(path(n),sheet=tab,...),stringsAsFactors=FALSE)
  }
  # Record every target and tolerance, including known discrepancies in separate tables.
  # 核对指定数值和容差，已知分歧由各案例另存表格。
  finish <- function(observed,expected,tolerance=0) {
    stopifnot(identical(names(observed),names(expected)),!anyDuplicated(names(expected)),
              length(names(expected))>0L,length(tolerance) %in% c(1L,length(expected)),all(tolerance>=0))
    checks <- data.frame(metric=names(expected),expected=unname(expected),observed=unname(observed),
                         tolerance,pass=is.finite(observed) & abs(observed-expected)<=tolerance)
    save(checks,"checks")
    writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
    print(checks,row.names=FALSE)
    if(!all(checks$pass)) stop("Check failed / 有结果未通过 ",out)
    message(nrow(checks)," checks passed / 核对通过 -> ",out)
  }
  list(out=out,read=sheet,file=path,save=save,finish=finish)
}

# Common graphics settings. Keep scientific decisions visible in each case script.
# 共用绘图参数。统计判断保留在每篇论文的主脚本中。
figure_pdf <- function(lab,name,code,width=10,height=6) {
  pdf(file.path(lab$out,paste0(name,".pdf")),width=width,height=height,useDingbats=FALSE)
  on.exit(dev.off())
  par(mar=c(4.5,4.5,3.5,1.4),mgp=c(2.5,.8,0),las=1,bty="l",col.axis="#334954",
      col.main="#1C3846",col.lab="#1C3846",fg="#475D68")
  force(code)
}
n_distinct <- function(x) length(unique(x[!is.na(x)]))
