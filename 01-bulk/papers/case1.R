# Start at the repository root / 在仓库根目录运行。
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]])
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
local({
  source("01-bulk/papers/common.R", local = TRUE, encoding = "UTF-8")
  job <- start_case(1)
  # Li et al. (2026), doi:10.1038/s41467-026-78440-w
  # Supplementary data 2: one row per gene. / 附表 2 每个基因一行。
  genes <- job$read(2, "results")
  stopifnot(!anyNA(genes$gene), !anyDuplicated(genes$gene),
            !anyNA(genes$spec_category), all(genes$n_na == 0),
            max(abs(genes$fraction_expressed - 100 * genes$n_expressed / 98)) < 1e-8,
            all((genes$spec_category == "not detected") == (genes$max_exp < 1)))
  wanted <- c("enhanced", "enriched", "group enriched")
  hit <- genes$spec_category %in% wanted
  stopifnot(identical(hit, !is.na(genes$spec_score)), all(genes$spec_score[hit] >= 2))
  freq <- table(genes$spec_category)
  write.csv(as.data.frame(freq), job$out("category-counts.csv"), row.names = FALSE)

  # Split semicolon lists before counting. One gene may contribute to multiple conditions.
  # 将多标签单元格拆开。一个基因可以计入多个疾病，不能将分疾病数相加当作独立基因数。
  hits <- genes[hit, ]
  disease <- lapply(strsplit(hits$enriched_diseases, ";", fixed = TRUE), trimws)
  stopifnot(all(lengths(disease) == hits$n_enriched))
  long <- data.frame(feature = rep(hits$gene, lengths(disease)),
                     category = rep(hits$spec_category, lengths(disease)),
                     condition = unlist(disease))
  stopifnot(!anyDuplicated(long))
  counts <- xtabs(~ condition + category, data = long)
  top <- apply(counts, 2, function(x) names(x)[which.max(x)])
  stopifnot(top["enriched"] == "Leukemia", top["enhanced"] == "Leukemia")
  # Save only aggregates. / 仅输出汇总。
  write.csv(data.frame(category = names(top), leader = top, count = apply(counts, 2, max)),
            job$out("leading-conditions.csv"), row.names = FALSE)

  # Supplementary data 3 and 4: compare gene sets from two different networks.
  # 附表 3 和 4 来自两种网络。只比较 RNA 成员，蛋白不能混入分母。
  clusters <- job$read(3, "WGCNA_cluster")
  modules <- job$read(4, "Sheet1")
  stopifnot(!anyNA(clusters), !anyDuplicated(clusters$gene), !anyNA(modules),
            all(modules$type %in% c("protein", "gene")))
  real_clusters <- subset(clusters, module != "Unassigned")
  rna <- subset(modules, type == "gene")
  stopifnot(!anyDuplicated(rna$name))
  overlap <- function(cluster, community, label) {
    a <- clusters$gene[clusters$module == paste0("Module-", cluster)]
    b <- rna$name[rna$community == community]
    common <- length(intersect(a, b))
    data.frame(label, cluster, community, cluster_size = length(a), module_RNA = length(b),
               common, share_of_module = common / length(b),
               jaccard = common / length(union(a, b)))
  }
  # Numbers follow the Results paragraph accompanying Fig. 4 and Fig. 5.
  # 编号依据正文图 4、图 5 对应的结果段。
  overlaps <- rbind(overlap(5, 6, "T"), overlap(16, 10, "B"))
  write.csv(overlaps, job$out("overlap.csv"), row.names = FALSE)
  stopifnot(all(overlaps$share_of_module > .5), all(overlaps$common == c(120, 16)))
  pdf(job$out("overview.pdf"), width = 10, height = 5)
  tryCatch({
    par(mfrow = c(1,2), mar = c(5,7,3,1), las = 1)
    barplot(sort(freq), horiz = TRUE, col = "#166b74", border = NA,
            xlab = "Distinct genes", main = "Expression categories", cex.names = .8)
    par(mar = c(5,4,3,1))
    barplot(rbind(overlaps$share_of_module, overlaps$jaccard), beside = TRUE,
            names.arg = c("T cell","B cell"), ylim = c(0,1.28), border = NA,
            col = c("#166b74", "#b15c30"), ylab = "Fraction", main = "Two denominators")
    legend("top", c("Overlap / module RNA", "Overlap / union"), bty = "n",
           fill = c("#166b74", "#b15c30"), cex = .85)
  }, finally = dev.off())
  verify(job, c(distinct_hits = length(unique(long$feature)),
                WGCNA_clusters = length(unique(real_clusters$module))),
         c(distinct_hits = 4266, WGCNA_clusters = 21))
})
