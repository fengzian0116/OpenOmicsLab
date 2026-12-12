if (.Platform$OS.type == "windows" && !isTRUE(l10n_info()[["UTF-8"]])) {
  invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
}
local({
  source("R/figure-lab.R",local=TRUE,encoding="UTF-8")
  # Barente et al. (2026). https://doi.org/10.1038/s41467-026-78443-7
  source("01-bulk/papers/barente-probes.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/barente-go.R",local=TRUE,encoding="UTF-8")
  source("01-bulk/papers/barente-models.R",local=TRUE,encoding="UTF-8")
  lab <- figure_lab("01-2",c(3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19))
  sdtab <- function(i) lab$read(i+2,paste0("SD",i),skip=1,na=c("","NA"),.name_repair="minimal")
  pairs <- sdtab(3)
  message("Figures 1 and 2 / 探针对与注释")
  probes <- bar_probes(lab,sdtab,pairs)
  dispersion <- bar_dispersion(lab,sdtab)
  go <- bar_go(lab,pairs,sdtab(8))
  message("Figures 3 to 6 / 跨平台验证")
  models <- bar_models(lab,sdtab)
  teal <- "#126D71"
  orange <- "#B75226"
  grey <- "#607A8B"
  # Use a discrete position for "all" rather than implying a long gap from -1 to zero.
  # 横轴等距展示“全部”和各阈值，不把 -1 当作普通负相关值。
  xs <- sort(unique(models$full$cutoff))
  ticks <- function() axis(1,at=seq_along(xs),labels=c("All",format(xs[-1],nsmall=1)),cex.axis=.78)
  curve_panel <- function(z,main,ylabel,group="platform",value="prediction_accuracy",cols=c(teal,orange,grey)){
    groups <- sort(unique(z[[group]]))
    ran <- range(z[[value]])
    plot(1,type="n",xlim=c(1,length(xs)),ylim=ran+c(-.04,.32)*diff(ran),xaxt="n",
         main=main,xlab="Correlation cutoff",ylab=ylabel)
    ticks()
    for(i in seq_along(groups)){
      h <- z[z[[group]]==groups[i],]
      pos <- match(xs,h$cutoff)
      stopifnot(!anyDuplicated(h$cutoff),!anyNA(pos))
      lines(seq_along(xs),h[[value]][pos],col=cols[i],type="o",pch=14+i,lwd=1.5,cex=.7)
    }
    legend("topleft",groups,col=cols[seq_along(groups)],lty=1,pch=14+seq_along(groups),
           bty="n",cex=.82,horiz=TRUE)
  }
  figure_pdf(lab,"figures",{
    par(mfrow=c(1,2),mar=c(4.5,4.8,3.6,1.1))
    plot(probes$r,probes$other,pch=16,cex=.47,col="#126D714D",
         xlab="Published median across rows",ylab="Median of cohort medians",
         main="1   Counting each cohort once")
    abline(0,1,col=grey,lty=3)
    abline(v=.6,h=.6,col=orange,lty=2)
    plot(probes$values,probes$prob,pch=16,cex=.45,col=teal,
         xlab="Distinct median correlation",ylab="Posterior of upper component",
         main="1   Two-component mixture")
    abline(h=.5,col=orange,lty=2)
    z <- go$stats
    plot(z$delta,-log10(z$q),pch=16,cex=.65,col=ifelse(z$q<.05,teal,"#ABBBC470"),
         main="2   Gene Ontology terms",xlab="In-term median minus other median",
         ylab="-log10 BH")
    abline(h=-log10(.05),lty=2,col=orange)
    w <- models$nonzero
    sel <- w[w$trait=="AGE" & w$strategy=="filtered",]
    plot(seq_along(xs),sel$eligible,type="o",xaxt="n",ylim=c(0,2700),col=orange,pch=16,
         xlab="Correlation cutoff",ylab="Number of proteins",main="3   Age model in UKB")
    ticks()
    lines(seq_along(xs),sel$selected,type="o",col=teal,pch=17)
    legend("topright",c("Eligible","Nonzero"),pch=16:17,col=c(orange,teal),bty="n")
    for(cohort in c("FinnGen","G&H")){
      tab <- models$summary[models$summary$cohort==cohort,]
      curve_panel(tab,paste("3  ",cohort,unique(tab$used),"matched traits"),"Mean ratio to UKB",
                  value="mean_ratio")
    }
    for(trait in c("AGE","BMI","I10")) for(cohort in c("FinnGen","G&H")){
      tab <- models$early[models$early$cohort==cohort & models$early$traits==trait,]
      curve_panel(tab,paste("4  ",trait,cohort),if(trait=="I10")"AUC" else "R squared")
    }
    for(trait in c("AGE","BMI")) for(cohort in c("FinnGen","G&H")){
      g <- models$gap[models$gap$traits==trait & models$gap$cohort==cohort,]
      tab <- do.call(rbind,lapply(c("train","soma.test","olink.test"),function(p)
        data.frame(cutoff=g$cutoff,platform=p,R2=g[[p]])))
      curve_panel(tab,paste("5  ",trait,cohort),"R squared",value="R2")
    }
    for(cohort in c("FinnGen","G&H")){
      v <- models$late[models$late$traits=="AGE" & models$late$cohort==cohort,]
      curve_panel(v,paste("6   Truncated age model,",cohort),"R squared")
    }
    for(platform in c("olink","soma")){
      peaks <- models$peaks[models$peaks$platform==platform,]
      freq <- table(peaks$strategy,factor(peaks$cutoff,levels=xs))
      barplot(freq,beside=TRUE,border=NA,col=c(teal,orange),ylim=c(0,max(freq)+3),
         names.arg=c("All",format(xs[-1],nsmall=1)),cex.names=.75,
         main=paste("6   Observed optima,",platform),xlab="Cutoff with highest score",
         ylab="Trait and cohort pairs")
      legend("topright",c("Filter first","Fit first"),fill=c(teal,orange),bty="n")
    }
  },width=11.5,height=5.4)
  z <- models$summary
  declines <- z$decline_pct[z$cohort %in% c("FinnGen","G&H") & z$platform=="olink" & z$cutoff==-1]
  stopifnot(all(sort(round(declines,1))==c(5.7,8.4)))
  observed <- c(pairs=probes$pairs,coverage=probes$freq,consistent_positive=probes$positive,
    consistent_negative=probes$negative,sd01=probes$strong,sd02=probes$high,
    one_vote=probes$one_vote,changed=probes$switched,invalid_percentiles=dispersion$violations,
    dispersion_matches=dispersion$agree,GO=go$info$terms[1],GO_hits=go$info$discoveries[1],
    GO_alt=go$info$terms[2],GO_alt_hits=go$info$discoveries[2],same_n=go$same_n,
    models=nrow(models$nonzero),missing_base=sum(!models$keys$in_UKB_test),
    better_than_random=models$random_wins,matched_splits=nrow(models$gap),
    peaks=nrow(models$peaks),transfer=nrow(models$paired),
    lower_on_transfer=sum(models$paired$apparent_advantage>0))
  lab$finish(observed,c(pairs=3311,coverage=1654,consistent_positive=1547,consistent_negative=7,
    sd01=449,sd02=773,one_vote=875,changed=98,invalid_percentiles=6,dispersion_matches=8,
    GO=4438,GO_hits=46,GO_alt=4826,GO_alt_hits=47,same_n=2238,models=357,
    missing_base=9,better_than_random=405,matched_splits=44,peaks=84,
    transfer=40,lower_on_transfer=20))
})
