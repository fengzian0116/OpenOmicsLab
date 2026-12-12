if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  # Miihkinen et al., 10.1038/s41467-026-78221-5. Source types stay separate throughout.
  # 分开报告作者图中提取的读数、公开元数据、独立模拟及作者连通度表。
  for(f in c("atlas-grid.R","atlas-richness.R","atlas-simulation.R","atlas-agreement.R"))
    source(file.path("02-single-cell/papers",f),local=TRUE,encoding="UTF-8")
  lab <- figure_lab("02-1",c(1,2,3))
  message("1/4 | Published grids and metadata / 主图格点与公开元数据")
  grid <- atlas_grid(lab$file(2),4)
  another <- atlas_grid(lab$file(2),3)
  stopifnot(identical(grid$incidence,another$incidence),
            identical(grid$organs[1:6],another$organs[1:6]))
  tissue <- atlas_organs(lab,grid)
  counts <- tissue$counts
  message("2/4 | Independent Figure 2 simulation / 独立重做模拟")
  sim <- atlas_simulate(lab,tissue$abundance)
  message("3/4 | All 130,918 sample subsets / 枚举样本组合")
  incidence <- grid$incidence
  sampled <- atlas_subsets(lab,incidence)
  sat <- sampled$stats
  message("4/4 | Re-solve matched cluster assignments / 重新求解聚类匹配")
  matched <- atlas_agreement(lab)
  depth <- matched$table
  focus <- depth[match(c(3000,4000),depth$depth),]
  stopifnot(max(abs(focus$median_CA-c(.966450,.969126)))<1e-6)
  teal <- "#10696D"
  orange <- "#B75021"
  purple <- "#605794"
  grey <- "#536571"
  figure_pdf(lab,"figures",{
    par(mfrow=c(1,2),mar=c(4.7,4.8,3.8,1.2))
    plot(counts$total,counts$metadata_total,pch=16,col=teal,xlim=c(0,44),ylim=c(0,49),
         xlab="Types read from Figure 1D",ylab="Types in Figshare v5",
         main="1   Twenty organ labels")
    abline(0,1,lty=2,col=grey)
    mark <- counts$organ %in% c("Eye","Heart","Lymph_Node","Spleen")
    text(counts$total[mark],counts$metadata_total[mark],
         labels=counts$organ[mark],pos=4,cex=.75)
    hist(tissue$jaccard[upper.tri(tissue$jaccard)],breaks=seq(0,1,.05),border="white",col=teal,
         main="1   Metadata, 190 comparisons",xlab="Jaccard index",ylab="Organ pairs")
    for(i in c(9,20)){
      v <- sim$smooth[sim$smooth$organ==i,]
      if(nrow(v)==0){
        plot.new()
        title(main=paste("2   Simulation, organ",i))
        text(.5,.5,"Too few populated depths for smoothing")
        next
      }
      palette <- c(observed=grey,Chao2=teal,ICE=orange,Jack1=purple,Jack2="#7B7732")
      plot(1,type="n",xlim=range(v$log10_percent),ylim=range(c(-110,65,v$low,v$high)),
           xlab="log10 of percent sampled",ylab="Signed error (%)",
           main=paste("2   Simulation, organ",i))
      abline(h=0,col=grey,lty=2)
      for(method in names(palette)){
        a <- v[v$estimator==method,]
        if(!nrow(a)) next
        if(method=="Chao2")polygon(c(a$log10_percent,rev(a$log10_percent)),c(a$low,rev(a$high)),
                                    col="#10696D28",border=NA)
        lines(a$log10_percent,a$fit,col=palette[method],lwd=1.8)
      }
      legend("topleft",names(palette),lwd=2,col=palette,ncol=3,bty="n",cex=.81)
    }
    ys <- range(c(sat$chao_mean-sat$chao_sd,sat$chao_mean+sat$chao_sd,sat$observed_mean))
    plot(sat$samples,sat$observed_mean,type="n",ylim=ys+c(-.6,.2),
         xlab="Samples retained",ylab="Number of clusters",main="3   Every sample subset")
    polygon(c(sat$samples,rev(sat$samples)),c(sat$chao_mean-sat$chao_sd,
      rev(sat$chao_mean+sat$chao_sd)),col="#10696D28",border=NA)
    lines(sat$samples,sat$observed_mean,lwd=2,col=grey)
    lines(sat$samples,sat$chao_mean,lwd=2,col=teal)
    points(sat$samples,sat$draw_chao,pch=1,col=orange,cex=.8)
    legend("bottomright",c("Observed","Chao2, mean +/- SD","100 draws, Chao2"),
           col=c(grey,teal,orange),lty=c(1,1,NA),pch=c(NA,NA,1),bty="n",cex=.85)
    p <- sampled$rare
    plot(sat$samples,sat$p_all,type="l",ylim=c(0,1.24),col=teal,lwd=2,xlab="Samples retained",
         ylab="Probability",main="3   The rarest cluster")
    colors <- c(orange,purple,grey)
    for(i in 0:2)lines(sat$samples,p$p[p$found_in==i],col=colors[i+1],lty=2+i,lwd=1.8)
    legend("top",c("All 30 detected","Rarest absent","Seen once","Seen twice"),
           col=c(teal,colors),lty=1:4,lwd=2,bty="n",ncol=2,cex=.8)
    plot(depth$depth,depth$median_CA,type="b",col=teal,pch=16,ylim=c(.45,1.02),log="x",
         xlab="Cells sampled (log scale)",ylab="Median agreement",main="3   Matched clusters")
    lines(depth$depth,depth$median_CA_zero,col=orange,type="b",pch=17)
    abline(h=.95,lty=2,col=grey)
    legend("bottomright",c("Matched only","Unmatched score zero"),col=c(teal,orange),
           pch=16:17,lty=1,bty="n")
    plot(depth$depth,depth$median_label_ratio,type="b",col=purple,pch=16,ylim=c(.4,1.02),log="x",
         xlab="Cells sampled (log scale)",ylab="Fraction",main="3   Labels and counts")
    lines(depth$depth,depth$mean_coverage,col=teal,type="b",pch=17)
    legend("bottomright",c("Median ratio of label maxima","Mean matched / reference"),
           col=c(purple,teal),pch=16:17,lty=1,bty="n",cex=.82)
  },width=11.5,height=5.4)
  # Do not require one particular optimum in a tie or a particular random population.
  # 并列时允许多种最优解，模拟总体不强制对齐。保留实际解和误差。
  observed <- c(cells=sum(counts$cells),metadata=nrow(tissue$abundance),
    panel_A=grid$shown,panel_D=sum(counts$unique),label_differences=sum(counts$unique!=counts$unique_panel_A),
    organ_pairs=choose(nrow(counts),2),sim_runs=nrow(sim$runs)/6,incidences=sum(incidence),
    combinations=sum(sat$combinations),all_3=round(680*sat$p_all[1]),complete=sampled$full$observed,
    Q1=sampled$full$Q1,Q2=sampled$full$Q2,Chao2=sampled$full$chao,
    assignments=matched$runs,pairs=matched$pairs,samples_3000=focus$samples[1],samples_4000=focus$samples[2],
    CA_3000=focus$median_CA[1],CA_4000=focus$median_CA[2])
  expected <- c(cells=365991,metadata=168,panel_A=114,panel_D=88,label_differences=2,organ_pairs=190,
    sim_runs=240,incidences=396,combinations=130918,all_3=76,complete=30,Q1=0,Q2=1,Chao2=30,
    assignments=3629,pairs=49967,samples_3000=7,samples_4000=6,CA_3000=.966450,CA_4000=.969126)
  lab$finish(observed,expected,c(rep(0,18),1e-6,1e-6))
})
