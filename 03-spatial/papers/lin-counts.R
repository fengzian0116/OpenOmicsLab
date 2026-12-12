# Rebuild a sparse matrix directly from a 10x HDF5 file. 直接读取稀疏 HDF5 计数。
read_10x_h5 <- function(path) {
  h <- hdf5r::H5File$new(path, mode="r")
  on.exit(h$close_all())
  read <- function(name) h[[paste0("matrix/",name)]][]
  shape <- as.integer(read("shape"))
  ids <- read("barcodes")
  genes <- read("features/name")
  # CSC stores zero-based row indices, with pointers to the starts of columns.
  # 只有行号由 0 改为 1 起算，列指针保持不变。
  p <- as.integer(read("indptr"))
  i <- as.integer(read("indices"))
  x <- as.numeric(read("data"))
  stopifnot(length(ids)==shape[2],length(genes)==shape[1], !anyDuplicated(ids),
            all(read("features/feature_type")=="Gene Expression"),
            length(p)==shape[2]+1L,p[1]==0,all(diff(p)>=0),tail(p,1)==length(i),
            length(i)==length(x), all(x>=0 & x==floor(x)), all(i>=0 & i<shape[1]))
  Matrix::sparseMatrix(i=i+1L,p=p,x=x,dims=shape,dimnames=list(genes,ids))
}

# Reordering should be harmless. Dropped or repeated labels should cause a hard stop.
# 先验证键是否唯一，再按指定顺序对齐，绝不按行号拼表。
index_of <- function(requested,available) {
  stopifnot(!anyNA(requested), !anyNA(available), !anyDuplicated(requested),
            !anyDuplicated(available), all(nzchar(requested)),all(nzchar(available)))
  k <- match(requested,available)
  if (anyNA(k)) stop("Missing barcodes / 缺条形码 ",sum(is.na(k)))
  k
}

lin_section <- function(id, label, input, balance_ids, markers) {
  mat <- read_10x_h5(input(paste0(id,".*matrix.h5$")))
  stopifnot(nrow(mat)==18085L)
  mito <- startsWith(rownames(mat),"MT-")
  total <- Matrix::colSums(mat)
  frac <- Matrix::colSums(mat[mito,,drop=FALSE])/pmax(total,1)
  pass <- total>=50 & frac<=.20
  ids <- paste0(label,"_",colnames(mat))
  # The supplement exposes the barcodes that made it into the model.
  # 利用代谢平衡表中的条形码定位原分析纳入的骨髓点，不据此声称重新做了病理标注。
  used <- balance_ids[startsWith(balance_ids,paste0(label,"_"))]
  take <- index_of(used,ids)
  stopifnot(all(pass[take]))
  if(startsWith(label,"HD")) {
    ann <- read.csv(input(paste0(id,"_meta_")),row.names=1)
    xy <- read.csv(input(paste0(id,"_coords_")),row.names=1)
    # hd_01_ -> HD-01_. Never merge slides with the same grid barcode.
    canonical <- function(z) {
      prefix <- paste0(tolower(sub("-","_",label)),"_")
      stopifnot(all(startsWith(z,prefix)))
      paste0(label,"_",substring(z,nchar(prefix)+1L))
    }
    stopifnot(setequal(used,canonical(rownames(ann))),identical(rownames(xy),xy$cell))
    ann <- ann[index_of(used,canonical(rownames(ann))),]
    xy <- xy[index_of(used,canonical(rownames(xy))),]
    expected <- if(label=="HD-04") "Non-sclerotic" else "Sclerotic"
    stopifnot(all(ann$group==expected), all(ann$ring %in% c("Core","Halo","Other")),
              all(ann$cc_10 %in% paste0("CC",1:13)))
    meta <- data.frame(key=used,slide=label,group=ann$group,ring=ann$ring,CC=ann$cc_10,
                       x=xy$x,y=xy$y)
  } else {
    xy <- read.csv(input(paste0(id,"_tissue_positions")))
    xy <- xy[index_of(used,paste0(label,"_",xy$barcode)),]
    stopifnot(all(xy$in_tissue==1))
    # V-01 does not supply the HD label files. Do not fill labels using group averages.
    meta <- data.frame(key=used,slide=label,group="Non-sclerotic",ring=NA_character_,
                       CC=NA_character_,x=xy$pxl_col_in_fullres,y=xy$pxl_row_in_fullres)
  }
  stopifnot(all(is.finite(meta$x)),all(is.finite(meta$y)), !anyDuplicated(meta[c("x","y")]))
  # Only a six-row subset becomes dense / 仅将少量标记基因转成普通矩阵。
  stopifnot(all(table(factor(rownames(mat),levels=markers))==1L))
  subset <- as.matrix(mat[markers,take,drop=FALSE])
  normalized <- log1p(sweep(subset,2,total[take],"/")*1e4)
  qc <- data.frame(slide=label,n_columns=ncol(mat),n_genes=nrow(mat),n_mito=sum(mito),
                   pass_50=sum(pass),pass_75=sum(total>=75 & frac<=.20),included=nrow(meta),
                   included_pass_75=sum(total[take]>=75 & frac[take]<=.20),
                   median_umi=median(total[take]),median_mito=median(frac[take]))
  list(qc=qc,meta=meta,expr=normalized)
}
