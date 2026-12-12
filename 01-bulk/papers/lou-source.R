# One archive, one expected member, one digest. 从固定版本的压缩包中仅读取指定文件。
lou_source <- function(path) {
  member <- "Source Data.xlsx"
  stopifnot(sum(unzip(path,list=TRUE)$Name==member)==1L)
  dir <- tempfile("lou-")
  dir.create(dir)
  unzip(path,files=member,exdir=dir,junkpaths=TRUE)
  book <- file.path(dir,member)
  stopifnot(identical(digest::digest(file=book,algo="sha256"),
                      "bbd0e3bcb82999327d4c8c495a0e030f6e1f493241d2322dd7272b74b57aac5b"))
  book
}

# Restore only this exact table, whose cells are all shared strings. No generic XLSX parser is implied.
# 专用于上述版本。RNA 表的所有单元格都是共享字符串索引，每行 191 格。
# Standard readxl materializes a 428 MB XML tree for this sheet. Stream by complete row instead.
# 分块读完整行，避免一次构造 428 MB 工作表 XML 对应的全部对象。
lou_counts <- function(book,endpoint=NULL,block=2L*1024L^2) {
  stopifnot(readxl::excel_sheets(book)[10]=="fog2A_Discovery_Genes")
  read_dictionary <- function() {
    entry <- "xl/sharedStrings.xml"
    size <- unzip(book,list=TRUE)
    con <- unz(book,entry,"rb")
    on.exit(close(con))
    txt <- rawToChar(readBin(con,"raw",n=size$Length[match(entry,size$Name)]))
    Encoding(txt) <- "UTF-8"
    item <- strsplit(txt,"<si>",fixed=TRUE)[[1]][-1]
    stopifnot(length(item)==452045L,all(startsWith(item,"<t")))
    # Only labels, Ensembl IDs and base-10 counts will be used.
    # 只使用此表中的分组、Ensembl 编号及十进制整数。
    sub("<.*$","",sub("^<t[^>]*>","",item,perl=TRUE),perl=TRUE)
  }
  dictionary <- read_dictionary()
  con <- unz(book,"xl/worksheets/sheet10.xml","rb")
  on.exit(close(con))
  total <- 60710L
  width <- 191L
  index <- matrix(NA_integer_,nrow=total,ncol=width)
  used <- 0L
  rest <- ""
  repeat {
    chunk <- readBin(con,"raw",n=block)
    if(!length(chunk)) break
    text <- paste0(rest,rawToChar(chunk))
    ends <- gregexpr("</row>",text,fixed=TRUE)[[1]]
    if(ends[1]<0L) {rest <- text; next}
    boundary <- tail(ends,1)+5L
    rest <- substr(text,boundary+1L,nchar(text,type="bytes"))
    text <- substr(text,1L,boundary)
    ids <- gregexpr("(?<=<v>)[0-9]+(?=</v>)",text,perl=TRUE)
    values <- as.integer(regmatches(text,ids)[[1]])+1L
    stopifnot(length(values)==width*length(ends),all(values>=1L & values<=length(dictionary)))
    index[used+seq_along(ends),] <- matrix(values,ncol=width,byrow=TRUE)
    used <- used+length(ends)
  }
  stopifnot(used==total,!grepl("<row ",rest,fixed=TRUE))
  group <- dictionary[index[2,-1]]
  keep <- which(group %in% c("NC","MD"))
  stopifnot(length(keep)==130L,sum(group=="MD")==90L,sum(group=="NC")==40L)
  # No participant identifiers leave the loader. 载入时丢弃原始样本编号。
  gene <- dictionary[index[-(1:2),1]]
  stopifnot(all(startsWith(gene,"ENSG")),!anyDuplicated(gene))
  used_cells <- index[-(1:2),1L+keep]
  keys <- unique(as.vector(used_cells))
  stopifnot(all(grepl("^[0-9]+$",dictionary[keys])))
  numeric_map <- rep(NA_integer_,length(dictionary))
  numeric_map[keys] <- as.integer(dictionary[keys])
  values <- numeric_map[used_cells]
  counts <- matrix(values,nrow=length(gene),dimnames=list(gene,sprintf("s%03d",seq_along(keep))))
  stopifnot(!anyNA(counts),all(counts>=0L))
  follow <- NULL
  if(!is.null(endpoint)) {
    # Only match within this study, then discard the key. 仅在本研究内对齐，不导出样本键。
    sample <- dictionary[index[1,1L+keep]]
    m <- match(sample,endpoint[[1]])
    stopifnot(!anyDuplicated(sample),!anyDuplicated(endpoint[[1]]),!anyNA(m[group[keep]=="MD"]))
    follow <- endpoint[m,-1,drop=FALSE]
    rownames(follow) <- colnames(counts)
  }
  list(counts=counts,group=factor(group[keep],levels=c("NC","MD")),follow=follow)
}

# Four columns in 90 de-identified discovery samples. Only aggregate results may be exported by this lab.
# 只读取发现集 90 例的匹配键、事件及两个随访标签。本练习仅输出汇总数字。
lou_endpoints <- function(path) {
  one <- function(range,type)
    readxl::read_excel(path,range=range,col_types=type,col_names=FALSE,.name_repair="minimal")[[1]]
  a <- data.frame(key=one("B3:B92","text"),episode=one("N3:N92","text"),
                  month6=one("AA3:AA92","numeric"),month12=one("AC3:AC92","numeric"))
  stopifnot(!anyNA(a),!anyDuplicated(a$key),all(a$episode %in% c("+","-")),
            sum(a$episode=="+")==5,sum(a$month12==0)==38)
  a
}
