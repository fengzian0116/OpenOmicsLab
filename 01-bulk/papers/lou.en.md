# 01-3 · Read four main figures in a multi-omics paper

[中文](lou.md) · [Chapter labs](README.en.md) · [Methods](../method-guide.en.md) · [Lou et al., 2026-10-09](https://doi.org/10.1038/s41467-026-78387-y) · [Article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13740305/) · [Author analysis record v1.0.0](https://doi.org/10.5281/zenodo.22037446)

Think of one blood sample as a performance. RNA records copies of scripts, proteins are the actors on stage and metabolites are objects left afterwards. Each record has its own units, measurement error and missingness. Identify the same performance across records before fitting a model.

This study of pediatric mitochondrial disease supplies public counts, quantitative matrices, validation scores and outcomes. The exercise is for methods education. Only aggregate results are written. Keep source data and caches in a protected local directory and outside GitHub. Do not use these models for diagnosis or individual risk decisions.

## Run one level at a time

Open the project and run the calls in sequence. Checked files are reused.

```r
source("papers.R", encoding="UTF-8")
paper(1, 3, install=TRUE)
paper(1, 3, figures=TRUE, install=TRUE)
paper(1, 3, refit=TRUE, install=TRUE)
```

| Level | Calculation | First file |
|---|---|---|
| [Quick check](case3.R) | Recompute BH from the discovery table, about 9 MB | `thresholds.pdf` |
| [Figures](case3-figures.R) | Welch tests from quantities, enrichment from ratios and AUC from scores. About 117 MB cumulatively | `figures/figures.pdf` |
| [Refit](case3-refit.R) | About 22 MB more. DESeq2, edgeR, cluster and ranger fit three RNA models, three consensus variants and five forests | `refit/refit.pdf` |

Start in `results/01-papers/case3/`. Local tests used Windows, R 4.4.1 and DESeq2 1.46.0. Allow minutes and several GB of free memory. Follow the stage messages or run `Rscript --vanilla papers.R 1 3 --refit` from the terminal. The [manifest](../../docs/figure-inputs.csv) pins data inputs. Only the verified workbook is extracted from the archive. Downloaded programs are never executed.

## Figure 1 · Start with 60,708 rows of counts

**Inspect the input.** The [reader](lou-source.R) streams complete rows from a compressed sheet. The first row holds keys and the second groups. Keep 90 cases coded MD and 40 normal controls coded NC. Disease controls (DC) are used separately in validation. Removing all-zero rows leaves 45,399 genes. For the two within-case contrasts require total counts above 90 among 90 cases before removing rows with zero counts in the actual comparison.

**Why negative binomial?** Repeatedly draw beans from a cup. The count of one colour fluctuates. The proportion of that colour also varies from cup to cup. DESeq2 accounts for sequencing depth and extra dispersion using a negative binomial generalized linear model with a log link. The replay uses `~ condition` with control, improved or event-free reference categories. Consider age and batch confounding separately in a new study.

[Refit code](lou-refit.R) retains the default independent filtering target alpha = .1 in `results()`, then calls BH-adjusted P < .05 and |log₂FC| > log₂1.5. The first value guides filtering and the second determines selection. A missing adjusted P must never be treated as zero.

| Contrast | Samples | Genes | Adjusted P available | BH alone | Final up / down |
|---|---:|---:|---:|---:|---:|
| Case vs normal control | 90 / 40 | 45,399 | 19,872 | 1,403 | 49 / 85 |
| Worse vs improved at 12 months | 16 / 36 | 27,218 | 15,608 | 385 | 35 / 48 |
| Stroke-like episode vs none | 5 / 85 | 27,219 | 19,825 | 168 | 10 / 137 |

All identities and selected directions match. Maximum absolute adjusted-P differences were approximately 8.31 × 10⁻⁶, 7.42 × 10⁻⁸ and 3.04 × 10⁻⁶. The RNA caption and methods describe different tests. We followed the methods, counts and author analysis record using DESeq2. Five positive observations make the final contrast especially sensitive to outliers. The `_PAR_Y` suffix is part of the identifier. Splitting at the first underscore creates six duplicate keys.

**Two more assays.** The [quantitative script](lou-assays.R) rebuilds three contrasts. Welch's test compares the distance between two means with uncertainty estimated separately in each group. Variances may differ. Observations must still be independent. For metabolites compute the mean ratio on the original scale and test log values. Use the supplied VIP > 1. There are 61, 1 and 30 selected features. Raw P differences exceed 10⁻⁶ in 1, 238 and 1 rows respectively, with a maximum around .00021. All BH .05 decisions agree. VIP was not refitted.

For proteins apply the ≤50% missingness rule across the original 204 columns, retaining 821 rows. Then restrict to 190 columns. Reversing the order retains 813. Following the axis in the published code, impute one fifth of the minimum observed value in each column. All 3 × 821 Welch P values agree to within 10⁻¹⁰. Filling by row changes 349 P values by more than 10⁻⁶ in the first comparison. Report this discrepancy. Use detection limits and the missingness mechanism to choose a method for new data.

**Enrichment in Figs. 1B, 1D and 3C.** Reconstruct four integers from GeneRatio and BgRatio across six tables. All 661 one-sided hypergeometric tails match the reported P values. In the final 161 rows, 67 also agree with two-sided Fisher tests. See `figures/enrichment.csv`. Selected terms cannot reconstruct database-wide FDR. No KEGG diagrams or term databases are bundled.

## Figure 2 · Recalculate scores and independently train a forest

Fig. 2A has 130 participants and 235 predictors, including 134 RNA features, 61 metabolites and 40 proteins. No proteins pass the strict diagnostic contrast. The prediction step uses different criteria. Fig. 2B lists seven final features with 15, 14, 12, 12, 9, 6 and 5 votes across three selectors. The available table cannot establish that every selection step occurred inside each training split.

Choose one case and one control. Give one point when the case scores higher and half a point for a tie. AUC is the mean over such pairs. [The score script](lou-scores.R) verifies the rank calculation with trapezoid integration of the ROC curve. For 24 cases and 24 controls, AUC is .9618 and a .5 cutoff yields 40/48 correct. Replacing normal controls with disease controls yields .7401. Accuracy and AUC answer different questions.

```r
root <- "results/01-papers/case3"
read.csv(file.path(root, "figures", "confusion.csv"))
read.csv(file.path(root, "figures", "paired_bootstrap.csv"))
read.csv(file.path(root, "refit", "forest_sensitivity.csv"))
```

Freeze the seven predictors and train 100-tree forests of maximum depth five in R. Normalize validation RNA by the upper quartile and compute log₂(CPM+1). Across five prespecified seeds the AUC range is .9132–.9358, below the published score result. Splitting and probability estimation differ across implementations. Min-max scaling within a validation batch relies on the entire batch. Deployment to a single new sample needs preprocessing parameters learned and frozen within training folds. The replay retains the study-related transformation to make its limitations visible.

## Figure 3 · Sensitivity to variable selection

The coefficient of variation is the SD divided by the mean. It captures relative variation but becomes unstable near zero. Sample 80% of cases without replacement and apply PAM with Euclidean distances 1,000 times. For each pair divide the number of times they cluster together by the times they appear together. Use one minus that fraction as the distance for average linkage into two groups. The adjusted Rand index (ARI) measures agreement beyond chance and ignores label swaps.

| Source of the rule | Proteins | Group sizes | ARI with released labels |
|---|---:|---|---:|
| Top 15% stated in the paper | 124 | 64 / 26 | .739 |
| Top 20% matching the supplement | 165 | 66 / 24 | 1.000 |
| At or above the 20th percentile in the code | 657 | 67 / 23 | .777 |

This is an independent sensitivity check at fixed k = 2. Agreement cannot establish the optimal number of groups. With published labels, recompute tests on 821 proteins. BH < .05 and a fold change above 1.5 reproduce the 183 features in Fig. 3A. Applying the caption's |log₂FC| > 1 gives 117. The 12 proteins across 90 participants in Fig. 3D match. Testing proteins used to construct clusters introduces selection bias.

Comparing worsening with other outcomes using two-sided Fisher tests gives .03621 at six months and .02935 at twelve months. The episode comparison gives .01692. All match Fig. 3B. The illustrative three-test BH adjustment does not establish the full family of clinical hypotheses.

## Figure 4 · Two outcome definitions and competing scores

Fig. 4A contains 52 participants and 2,227 predictors including 2,102 RNA features, 53 proteins and 72 metabolites. Training excludes 38 stable participants. In validation six stable and twelve worsening participants share one label, while six improving participants have the other. The prediction task changes. Figs. 4B–E report two importance lists with 21 and 12 rows. Importance alone cannot identify a cause.

- Scores from source panels G and H yield .8472 and .8519 respectively. With 2,000 paired stratified resamples the multi-omics minus RNA difference is about −.00463, percentile interval −.05556 to .03704. This captures sampling uncertainty for fixed scores only.
- Thirteen of 15 model comparisons agree to reported precision. The transcriptomic and multi-omics score tables in Supplementary Data 9 share all 24 scores. A distinct source in panel H recovers .8519. The two-marker table yields .5000 versus .5093 in the summary. Inspect `validation_auc.csv` and `score_version.csv`. All original values are preserved.

**A useful reporting habit.** For each plot record the earliest available input, participant denominator, whether models were refitted and unresolved differences. Raw sequencing, mass spectrometry, complete RFE, Boruta, BoostRFE and XGBoost selection histories, original splits and all fitted model objects would require additional material. Limit claims to the analyses tested here.
