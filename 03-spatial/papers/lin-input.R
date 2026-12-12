# Download only files listed and pinned for this exercise. 仅下载清单中固定的公开输入。
lin_input <- function(out) {
  a <- read.csv("03-spatial/papers/lin-files.csv", stringsAsFactors=FALSE)
  stopifnot(nrow(a)==17L,!anyDuplicated(a$file),all(a$file==basename(a$url)),
            all(grepl("^[a-f0-9]{64}$",a$sha256)))
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  for(i in seq_len(nrow(a))) {
    x <- fetch_verified(a$url[i],file.path(out,a$file[i]),a$sha256[i])
    stopifnot(file.size(x)==a$bytes[i])
  }
  function(pattern) {
    selected <- grep(pattern,a$file,value=TRUE)
    if(length(selected)!=1) stop("Expected one file / 未能唯一匹配 ",pattern)
    file.path(out, selected)
  }
}
