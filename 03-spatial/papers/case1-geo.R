# Lin et al. 10.1038/s41467-026-77518-9. Five public spatial count matrices.
# 五张真实切片，从计数和位置出发，逐步对照论文项目。Run from project root.
local({
  path <- "03-spatial/papers"
  for (f in c("common.R","lin-input.R","lin-counts.R"))
    source(file.path(path,f),local=TRUE,encoding="UTF-8")
  for(p in c("Matrix","data.table","hdf5r","readxl","digest")) if (!requireNamespace(p,quietly=TRUE))
    stop("Install first / 请先安装 ",p)
  # Keep the published cutoffs for the first run. Change only this marker panel in an extension.
  # 可将一两个标记换成自己感兴趣的基因。先确认在所有切片中基因名唯一。
  markers <- c("BGLAP","ACTA2","PECAM1","COL1A1","SPARC","ALPL")
  stopifnot(length(markers)>0L,!anyDuplicated(markers))
  ref <- paper_file(1)
  out <- file.path(dirname(ref),"geo")
  input <- lin_input(file.path(out,"input"))
  writeLines(capture.output(sessionInfo()), file.path(out,"session.txt"))
  # 1. Match two exports from the same study by the specimen + barcode key.
  # 两份附表均为同一论文的预测值，按切片加条形码匹配。
  flux <- data.table::fread(input("MOESM4_"),skip=1,data.table=FALSE,nThread=2)
  balance <- data.table::fread(input("MOESM5_"),skip=1,data.table=FALSE,nThread=2)
  ids <- balance[[1]]
  stopifnot(nrow(flux)==29290L,nrow(balance)==29290L,ncol(flux)==169L,ncol(balance)==71L)
  flux <- flux[index_of(ids,flux[[1]]),]
  stopifnot(identical(ids,flux[[1]]))
  # Negative tests / 删除或重复一个键，两种情况都必须报错。
  stopifnot(identical(index_of(c("b","a"),c("a","b")),c(2L,1L)),
            inherits(try(index_of("a",c("a","a")),silent=TRUE),"try-error"),
            inherits(try(index_of("z","a"),silent=TRUE),"try-error"))
  # 2. Process one section at a time. Match by name before binding.
  # 逐张切片读取稀疏数据，不产生 18085 x 62592 的普通矩阵。
  slides <- c("HD-01","HD-02","HD-03","HD-04","V-01")
  gsm <- c(paste0("GSM993674",1:4),"GSM8677818")
  objects <- Map(function(g,s) lin_section(g,s,input,ids,markers),gsm,slides)
  qc <- do.call(rbind,lapply(objects,"[[","qc"))
  meta <- do.call(rbind,lapply(objects,"[[","meta"))
  expr <- do.call(cbind,lapply(objects,"[[","expr"))
  stopifnot(ncol(expr)==nrow(meta),identical(rownames(expr),markers),
            !anyDuplicated(meta$key),setequal(meta$key,ids),sum(qc$included)==29290L,
            sum(meta$group=="Sclerotic")==18665L,sum(meta$group=="Non-sclerotic")==10625L)
  save_table(qc,"qc",out)
  print(qc[,c("slide","n_columns","pass_50","included","included_pass_75")])
  # 3. Plot each marker on its own expression scale, fixed across the five sections.
  # 同一基因跨切片固定色阶。裁剪只用于显示，不改变汇总值。
  marker_summary <- do.call(rbind,lapply(markers,function(m) {
    do.call(rbind,lapply(slides,function(s){
      z <- expr[m,meta$slide==s]
      data.frame(slide=s,gene=m,n=length(z),positive=sum(z>0),
                 percent_detected=100*mean(z>0),mean_log1p=mean(z))
    }))
  }))
  save_table(marker_summary,"markers_per_section",out)
  draw <- function() {
    pdf(file.path(out,"marker_maps.pdf"),width=11,height=7,useDingbats=FALSE)
    on.exit(dev.off())
    par(mfrow=c(2,3),mar=c(1,1,2,1))
    pal <- colorRampPalette(c("#E9E9E9","#72C5AE","#16677B","#1B2857"))(80)
    for(m in markers) {
      cap <- max(1,unname(quantile(expr[m,],.995)))
      for(s in slides){
        k <- which(meta$slide==s)
        k <- k[order(expr[m,k])]
        col <- pal[1L+floor(79*pmin(1,expr[m,k]/cap))]
        plot(meta$x[k],-meta$y[k],pch=16,cex=.38,asp=1,col=col,
             main=paste(m,s),axes=FALSE,ann=FALSE)
        title(paste(m,s))
      }
      plot.new()
      text(.5,.85,m,cex=1.7)
      for(i in 1:80) rect((i-1)/80,.47,i/80,.55,col=pal[i],border=NA)
      text(c(.06,.9),.38,c(0,round(cap,2)))
      text(.5,.16,"log1p(count / total x 10,000)")
    }
  }
  draw()
  # 4. HD metadata give site-level labels. V-01 only enters pooled reference totals.
  # 已知 HD 逐点标签，对照论文分组总数反推 V-01 的汇总个数，不能还原其逐点标签。
  shape <- readxl::read_excel(ref,"Fig6a")
  group <- xtabs(proportion~CC+group,shape)
  sites <- round(sweep(group,2,c(10625,18665),"*"))
  h <- xtabs(~CC+slide,meta,na.action=na.omit)
  h <- h[,slides[1:4],drop=FALSE]
  stopifnot(identical(rownames(h),rownames(sites)),all(rowSums(h[,1:3])==sites[,"Sclerotic"]))
  v_n <- sites[,"Non-sclerotic"]-h[,4]
  stopifnot(all(v_n>=0),sum(v_n)==3050L)
  sample_shares <- sweep(h,2,colSums(h),"/")
  pooling <- data.frame(ecotype=rownames(h),pooled_effect=100*(group[,2]-group[,1]),
                        hd_only=100*(group[,2]-sample_shares[,4]),
                        equal_hd=100*(rowMeans(sample_shares[,1:3])-sample_shares[,4]),
                        v01_inferred=as.numeric(v_n))
  save_table(pooling,"composition_sensitivity",out)
  print(subset(pooling,ecotype %in% c("CC1","CC2","CC5","CC10")))
  # 5. Fig 3f. Separate detection in at least one slide from detection in every slide.
  # 只核对显著列表的交集，不能从交集反推出未筛选的统计量。
  target <- c("TIMP1_CD63","COL1A1_DDR2","FN1_COL13A1","APP_APLP2","APP_GPC1","FN1_SDC2")
  lr <- do.call(rbind,lapply(c("56um","48um","40um"),function(s) {
    z <- readxl::read_excel(input("MOESM3_"),s,skip=1)
    q <- split(z[[1]],z[[2]])
    stopifnot(all(slides[1:3] %in% names(q)))
    x <- sapply(q[slides[1:3]],function(v)target %in% v)
    data.frame(resolution=s, pair=target,x,slides_detected=rowSums(x),check.names=FALSE)
  }))
  stopifnot(all(lr$slides_detected>=1))
  save_table(lr,"pair_presence",out)
  print(table(lr$resolution,lr$slides_detected))
  # 6. Re-evaluate the effect on HD alone from the 70 balance variables.
  # 对 4 张 HD 切片独立重算同一生态型内的组均值差。不要把模型预测当直接测量。
  balance <- balance[index_of(meta$key,ids),-1]
  flux <- flux[index_of(meta$key,ids),-1]
  colnames(balance) <- sub("^X[.]?(?=[0-9]|Glc|Gal)","",names(balance),perl=TRUE)
  stopifnot(!anyDuplicated(names(balance)))
  # Means retain the original sign. Do not log negative predictions.
  slide_flux <- aggregate(flux,list(slide=meta$slide),mean)
  save_table(slide_flux,"mean_flux",out)
  panels <- c(CC2="Fig7b",CC8="Fig7c",CC11="Fig7d")
  effects <- do.call(rbind,lapply(names(panels),function(cc){
    x <- readxl::read_excel(ref,panels[[cc]])
    a <- meta$CC %in% cc & meta$group=="Sclerotic"
    b <- meta$CC %in% cc & meta$group=="Non-sclerotic"
    stopifnot(all(x$metabolite %in% names(balance)),sum(a)==sites[cc,2],sum(b)==h[cc,4])
    delta <- colMeans(balance[a,])-colMeans(balance[b,])
    d <- delta[x$metabolite]
    data.frame(CC=cc,metabolite=x$metabolite,sclerotic=sum(a),non_sclerotic=sum(b),
               published=x$delta_balance,hd_only=unname(d),same_direction=sign(d)==sign(x$delta_balance))
  }))
  stopifnot(nrow(effects)==81L)
  save_table(effects,"balance_hd",out)
  stopifnot(sum(effects$same_direction)==67L, sum(lr$slides_detected==3)==2L,
            all(qc$included==c(9021,8863,781,7575,3050)))
  print(table(effects$CC,effects$same_direction))
  message("Completed / 完成 ",out)
})
