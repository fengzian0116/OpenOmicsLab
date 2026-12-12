# Lin et al. doi 10.1038/s41467-026-77518-9. All 15 Source Data sheets.
local({
  source("03-spatial/papers/common.R", local = TRUE, encoding = "UTF-8")
  f <- paper_file(1)
  out <- dirname(f)
  source("03-spatial/papers/lin-panels.R", local=TRUE, encoding="UTF-8")
  lin_panels(f,out)
  a <- readxl::read_excel(f, "Fig5c")
  b <- readxl::read_excel(f, "Fig6a")
  names(a)[1] <- "CC"
  # 每个组合只有一行。Do this before xtabs, which silently sums duplicates.
  stopifnot(nrow(a) == 13*22, nrow(b) == 13*2, !anyNA(a), !anyNA(b),
            !anyDuplicated(a[1:2]), !anyDuplicated(b[1:2]), all(a$proportion >= 0), all(b$proportion > 0))
  shape <- xtabs(proportion ~ CC + celltype, a)
  mix <- xtabs(proportion ~ CC + group, b)
  stopifnot(all(abs(rowSums(shape)-1) < 1e-6), all(abs(colSums(mix)-1) < 1e-6),
            identical(rownames(shape), rownames(mix)))
  # 最大份额和相对富集回答两个问题。Dominance versus specificity.
  lift <- sweep(shape, 2, colMeans(shape), "/")
  top <- function(m) colnames(m)[max.col(m, ties.method = "first")]
  x <- mix[, "Non-sclerotic"]
  y <- mix[, "Sclerotic"]
  # Check whether reported site totals explain rounded proportions.
  # 基于论文报告的分组点位总数，检验每列比例能否还原整数。
  sites <- sweep(mix,2,c(10625,18665),"*")
  stopifnot(max(abs(sites-round(sites)))<1e-4, sum(round(sites))==29290)
  d <- data.frame(ecotype = names(x), dominant = top(shape), most_enriched = top(lift),
                  non = x, sclerotic = y, inferred_non_n = round(sites[,1]),
                  inferred_sclerotic_n = round(sites[,2]), percentage_points = 100*(y-x), fold = y/x)
  # Sensitivity to the denominator / 改用相对其余生态型几何均值的对数变化。
  d$clr_change <- log(d$fold) - mean(log(d$fold))
  reported <- c(CC1=-1, CC2=1, CC3=1, CC5=1, CC7=-1, CC9=1, CC10=1, CC11=1, CC13=-1)
  stopifnot(all(sign((y-x)[names(reported)]) == reported), d["CC2","dominant"] == "Osteoblast")
  save_table(d[order(-d$percentage_points), ], "composition", out)
  # Magnitude and specificity are descriptive. No patient IDs here.
  cells <- c("Adipocyte", "Osteoblast", "VSMC", "AEC", "SEC")
  enrichment <- unclass(lift)[,cells]
  colnames(enrichment) <- paste0("lift_",cells)
  save_table(data.frame(ecotype=rownames(shape),unclass(shape)[,cells],enrichment),
             "selected_celltypes", out)
  # Fig 7. 统计方向并逐行校验带符号平方根。Validate every plotted transformation.
  arrows <- readxl::read_excel(f, "Fig7a")
  stopifnot(nrow(arrows) == 54, !anyDuplicated(arrows[1:2]))
  counts <- table(arrows[[1]], arrows$symbol)
  save_table(as.data.frame.matrix(counts) |> transform(ecotype = rownames(counts)), "flux_directions", out)
  energy <- do.call(rbind, lapply(c(CC2="Fig7b", CC8="Fig7c", CC11="Fig7d"), function(s) {
    z <- readxl::read_excel(f, s)
    v <- z$delta_balance
    rebuilt <- sign(v)*sqrt(abs(v))
    stopifnot(all(z$direction == ifelse(v > 0, "Increased", "Decreased")),
              max(abs(rebuilt - z$plot_value)) < 1e-10)
    data.frame(panel=s, n=nrow(z), lower=sum(v<0), higher=sum(v>0),
               min_feature=z$metabolite[which.min(v)], max_feature=z$metabolite[which.max(v)],
               max_error=max(abs(rebuilt-z$plot_value)))
  }))
  stopifnot(sum(energy$n)==81L)
  save_table(energy, "balance", out)
  draw <- function() {
    pdf(file.path(out, "contrast.pdf"), width = 8, height = 5)
    on.exit(dev.off())
    w <- sort(100*(y-x))
    barplot(w, horiz=TRUE, las=1, col=ifelse(w>0,"#087F8C","#CC6746"),
            xlab="Sclerotic minus non-sclerotic (percentage points)", main="Change in ecotype shares")
    abline(v=0)
  }
  draw()
  print(round(d[c("CC1","CC2","CC5","CC10"), c("percentage_points","fold","clr_change")], 4))
  print(energy)
})
