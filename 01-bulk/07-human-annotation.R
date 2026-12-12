source("01-bulk/common.R", encoding = "UTF-8")
# Human only, opt-in. Loading these functions does not contact KEGG.
# 仅适用于人类数据。加载此文件不会连接 KEGG。
map_human <- function(d, from = "ENSEMBL") {
  stopifnot(from %in% c("ENSEMBL", "SYMBOL", "ENTREZID"))
  validate_ids(d$feature_id)
  db <- org.Hs.eg.db::org.Hs.eg.db
  keys <- if (from == "ENSEMBL") sub("\\.[0-9]+$", "", d$feature_id) else d$feature_id
  if (from == "ENTREZID") {
    ids <- intersect(keys, AnnotationDbi::keys(db, keytype = "ENTREZID"))
    lookup <- data.frame(key = ids, id = ids)
  } else {
    lookup <- AnnotationDbi::select(db, keys = unique(keys), keytype = from, columns = "ENTREZID")
    names(lookup) <- c("key", "id")
    lookup <- unique(lookup[!is.na(lookup$id), , drop = FALSE])
  }
  # Conservative one-to-one mapping, report ambiguous and missing IDs.
  # 双向一对一保守映射，同时记录歧义与未匹配编号。
  repeated <- function(x) duplicated(x) | duplicated(x, fromLast = TRUE)
  pos <- match(keys, lookup$key)
  ambiguous <- repeated(keys) | repeated(lookup$key)[pos] | repeated(lookup$id)[pos]
  status <- ifelse(is.na(pos), "unmapped", ifelse(ambiguous, "ambiguous", "mapped"))
  d$entrez <- ifelse(status == "mapped", lookup$id[pos], NA_character_)
  d$mapping <- status
  write_table(d[, c("feature_id", "entrez", "mapping")], "human_mapping.csv")
  print(table(status))
  d
}
human_ora <- function(d, direction = "up", database = "GO", kegg_permitted = FALSE, ont = "BP") {
  stopifnot(direction %in% c("up", "down"), database %in% c("GO", "KEGG"),
            all(c("entrez", "padj", "call") %in% names(d)))
  keep <- is.finite(d$padj) & !is.na(d$entrez)
  bg <- unique(d$entrez[keep])
  hits <- unique(d$entrez[keep & d$call %in% direction])
  if (!length(hits) || length(hits) >= length(bg)) stop("Check hits and background / 检查命中和背景")
  if (database == "GO") {
    # BP = biological process, MF = molecular function, CC = cellular component.
    # BP 生物过程，MF 分子功能，CC 细胞组分。每次分析一个本体。
    stopifnot(length(ont) == 1L, ont %in% c("BP", "MF", "CC"))
    result <- clusterProfiler::enrichGO(gene = hits, universe = bg, keyType = "ENTREZID",
                  OrgDb = org.Hs.eg.db::org.Hs.eg.db, ont = ont, minGSSize = 10, maxGSSize = 500,
                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)
  } else {
    # Check official API terms first. / 仅在确认符合 KEGG 使用条件后启用。
    if (!isTRUE(kegg_permitted)) stop("Check KEGG terms / 请核实 KEGG 使用许可")
    result <- clusterProfiler::enrichKEGG(gene = hits, universe = bg, organism = "hsa",
                  keyType = "ncbi-geneid", minGSSize = 10, maxGSSize = 500,
                  pAdjustMethod = "BH", pvalueCutoff = 1, qvalueCutoff = 1)
  }
  if (is.null(result)) stop("No result, check IDs and set sizes / 无结果，检查编号及集合大小")
  tab <- as.data.frame(result)
  label <- if (database == "GO") paste("GO", ont, sep = "_") else "KEGG"
  write_table(tab, paste0(label, "_", direction, ".csv"))
  tab
}
# Optional offline GO exercise using a random, deliberately null association.
# 可选离线练习，从本机注释库随机抽样构建无关联模拟输入。
go_practice <- function(ont = "BP") {
  set.seed(102)
  ids <- sort(AnnotationDbi::keys(org.Hs.eg.db::org.Hs.eg.db, keytype = "ENTREZID"))
  # The toy labels stand in for a hit list. / 人为指定抽样名单，仅练习接口。
  d <- data.frame(feature_id = sample(ids, 4000), padj = 1,
                  call = rep(c("up", "other"), c(200, 3800)))
  d$padj[d$call == "up"] <- .01
  human_ora(map_human(d, from = "ENTREZID"), ont = ont)
}
