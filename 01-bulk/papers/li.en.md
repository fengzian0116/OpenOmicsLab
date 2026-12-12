# 01-1 · Choosing denominators, comparators and validation sets in a blood atlas

[中文](li.md) · [First exercise](README.en.md) · [Li et al., 12 October 2026](https://doi.org/10.1038/s41467-026-78440-w) · [Article, tables and captions](https://pmc.ncbi.nlm.nih.gov/articles/PMC13748637/) · [Methods](../method-guide.en.md)

**Make a prediction.** Two students each report 22 significant differences. Did they reach the same conclusion? Write down your answer before working through Figure 6.

## Run and check

Open R in the repository root. The short run reads Supplementary Datasets (SD) 2–4. The figure run adds four files, about 160 MB in total. The first run downloads and checks the files for subsequent reuse. Set `install=TRUE` if packages are missing.

```r
source("papers.R", encoding="UTF-8")
paper(1, 1, install=TRUE)
d <- paper(1, 1, figures=TRUE)
readout <- function(name) read.csv(file.path(d, paste0(name, ".csv")))
readout("checks")
```

Open `results/01-papers/case1/figures/figures.pdf` for five pages of original plots. The 19 checks test specific observations, including the expected count of two AUC discrepancies. [Manifest](../../docs/figure-inputs.csv) attachments 5–10 correspond to SD1–6, and 11 to the Source Data workbook. The [driver](case1-figures.R) follows the figures.

### Figure 1 · Where does the variation come from?

Think of each gene as a school subject. Grades vary across classes and among pupils in one class. η² measures the share of variation assigned to a term. Its meaning depends on the design, variables and definition of sums of squares. A variance fraction alone cannot identify causes.

- 1A checks 4,444 distinct IDs, 98 conditions and 15 broad categories. 1B illustrates the design. In 1C median η² across the 500 most variable genes is about 0.098 for condition and 0.0067 for age. The workbook also includes BMI. These medians cannot be summed or generalized to all genes.
- 1D lacks a full subject-level correlation matrix for the 32 genes. In 1E check `log(1+x)` for 288 means across nine age groups. In 1F compare the combined scores for nine displayed pathways to `−log(P)×odds ratio` allowing for rounding. The selected rows cannot establish the original testing family.

### Figure 2 · How can there be more discoveries than human genes?

Imagine 97 library checkout lists. One book can appear on all of them. The [contrast script](li-contrasts.R) maps [ten abbreviated sheet names](li-conditions.csv) to the figure. Each two-sided Wald P value is `2Φ(−|z|)`. Apply Benjamini–Hochberg (BH) separately within each comparison on the rows eligible in the released results. This retains the supplied filtering decisions. We do not re-estimate negative binomial dispersions.

```r
x <- readout("fig2-contrasts")
r <- readout("fig2-repeat-counts")
c(tests=sum(x$tested), hits=sum(x$hits), distinct=sum(r$genes[r$significant_in > 0]))
stopifnot(sum(r$significant_in * r$genes) == sum(x$hits))
c(at_05=sum(x$hits), at_01=sum(x$at_one_percent))
```

- 2A has 1,424,038 eligible rows. Counts agree in both directions for all 97 contrasts, totaling 243,399 increases and 221,647 decreases. The 465,046 significant associations involve **14,924 distinct genes**. Tightening the threshold to 0.01 leaves 328,294 rows. Specificity asks whether expression concentrates in a few conditions. The short exercise recovers 4,266 genes under the supplied classification.
- In the middle of 2A, the normalized enrichment score (NES) expresses direction and magnitude relative to a null distribution. Check 509 displayed rows and their negative log transform. In 2B check symmetry and unit diagonal of the 98×98 Spearman similarity matrix and apply average linkage to `1−ρ`. Leaf order depends on clustering choices. The complete ranking and matching gene-set version needed for a fresh 2C GSEA are unavailable here.

**Optional atlas cross-check.** The [authors' portal](https://www.phenomeatlas.org/wbt/) restricts downloads to academic non-commercial use. Run the next block only for an eligible use. The [extension](case1-atlas.R) verifies a further 311 MB archive, reads two text files and one workbook, and never loads the prediction model. Review changes if the portal updates the archive.

```r
a <- paper(1, 1, academic_atlas=TRUE)
u <- read.csv(file.path(a, "coverage.csv"))
c(terms=nrow(u), listed=sum(u$shown), released=sum(u$positive + u$negative))
```

Match effects and adjusted values for all 1,424,038 rows by condition and gene. The download contains 1,595 significant results across 47 pathways. Use the ten displayed terms to select 509 rows and match NES and adjusted P by term and condition. Check `tags` as the fraction of set members in the leading edge and `list` as peak position divided by ranked list length. Verify 280 RNA attribution rows too. The displayed terms differ from the ten most frequent ones. A missing point need not indicate a nonsignificant test.

### Figures 3–4 · Separate magnitude from uncertainty

The [table routines](li-tables.R) split each worksheet into testable claims. A mixed blood sample is like a blended drink. Two recipe books can give correlated estimates of its ingredients while differing systematically. Group means also hide individual variation.

1. For 3A compare 15 cell types under two references. Pooled Pearson r is 0.734, while within-type correlations range from about −0.05 to 0.94. Inspect mean differences in `fig3-reference-agreement.csv`. In 3B infer 4,344 residual degrees of freedom from F and η² under one-way ANOVA with 97 between-group degrees of freedom. Recompute upper-tail P and BH. This does not identify excluded subjects.
2. In 3C the 17 fractions sum to one in each group. Bubble sizes use each cell type's own range across groups. Zero size means a minimum for that cell type. For 3D summarize 11 age curves with equal weight per observed age. These averages cannot substitute for donors when testing turning points.
3. In 3E add `10⁻⁶` to both means before taking a log₂ ratio. Within each condition `min(17P,1)` matches all 51 adjusted values, consistent with the [authors' Bonferroni implementation](https://github.com/Mengzhensw/WBT_Atlas/blob/9b54c532ae8ed08921a44a92f052b6c8b0e6f587/scripts/expression_features/deconvolution.R). Switching to BH within those families changes six decisions at 0.05. The former controls the chance of at least one false positive. BH targets the expected false discovery proportion under its assumptions. Decide which error matters in advance.
4. For 3F–G, 257,683 of 595,095 rows across 6,135 modeled reactions and 97 comparisons pass the supplied adjusted threshold. Cohen's d measures the mean difference in standard deviations. In 3H check row means of zero and standard deviations of one for ten pathways. COMPASS scores cannot substitute for measured flux.
5. For 4A–B count 21 WGCNA modules in SD3 and audit membership. For 4C compute both Pearson and Spearman correlations of modules with matching cell fractions. Summarize 1,084 selected 4E comparisons by sign. Full subsystem testing in 4D, network topology and subject-level module fitting need the underlying matrices.

### Figures 5–6 · The same name can denote different analytes

5A describes 1,280 paired samples. The 5B Jaccard index divides the intersection by the union. Median overlap is about 0.049 for increases and 0.003 for decreases. In 5C use `t=r√[(1280−2)/(1−r²)]` to recompute two-sided P for 3,514 selected pairs. Within-table BH values agree. Only pairs with absolute correlation above 0.45 are supplied. This cannot establish error control over the entire search.

5D lists 140 protein and 338 RNA pathway-condition pairs. Among 52 shared pairs, 36 point in the same direction. In 5E check the top 100 namesake pairs. In 5H compute Spearman correlations across 28 groups. A complete network and sample scoring in 5F–G require the matrices. In 6A the 112 members labeled `cluster_19` match SD3 `Module-16`. Mixing protein symbols into the T-cell comparison yields 121 overlapping names. Restricting to RNA yields 120. The 6B network layout was not recreated. Recompute 6C Pearson correlations of modules with Shannon diversity, about 0.866 for T and 0.852 for B. For 6D check the three rows shared with 5H and the standardized scale of the lower block.

**Return to the opening question in 6E.** Shannon diversity is like the spread of voices in a choir. The same number of singers sounds different when one dominates. Run 28 two-sided Wilcoxon rank-sum tests separately for each of IGH and TCRβ using 1,263 released scores per receptor, with continuity correction and BH within receptor. Each group versus all others agrees with the [caption and code](https://github.com/Mengzhensw/WBT_Atlas/blob/9b54c532ae8ed08921a44a92f052b6c8b0e6f587/scripts/expression_features/mixcr.R). All 56 raw and adjusted values match. Next compare each of 27 diseases only with healthy individuals per receptor.

```r
s <- subset(readout("fig6-diversity"), !is.na(bh_healthy))
with(s, table(others=bh_others < .05, healthy=bh_healthy < .05))
```

Both rounds yield 22 discoveries in comparable rows. Only 13 overlap. Nine enter and nine leave. The comparator population and correction family both changed. Do not choose the more attractive result after looking.

### Figures 7–8 · Ranking or classification?

AUC asks how often a randomly drawn case ranks above a control, awarding half credit for ties. Accuracy depends on a decision rule. Balanced accuracy weights both class recalls equally. Weighted F1 computes the harmonic mean of precision and recall within each class, then weights by class size.

- For 7A reconstruct macro and weighted averages from 30 classes with 891 test records. For 7B match models and accuracy for 27 conditions × three input types × four feature sets. For 7C–D recover 84 F1 values from precision and recall. The [7E–F script](li-validation.R) joins arrays split across spreadsheet cells, then reads scores, predictions and truth separately. Only aggregates are saved.
- Accuracy, balanced accuracy and weighted F1 agree for all 28 panels. AUC agrees for 26. Full-feature RNA AUC is 0.6796 versus 0.6604 reported for GSE110487, and 0.5028 versus 0.4861 for GSE124326. Both reported values are attainable within the bounds from breaking ties. This does not establish rounding as the cause. Do not replace the released predictions with `score > 0.5`.
- Ten RNA sources form nine evaluations. Two case cohorts use healthy controls from GSE134080. Treat 1,621 as evaluation records pending participant-level deduplication. UKB case counts sum to 4,602. Adding 5,387 listed controls gives 9,989, which differs from 9,998 in the text. Balanced sampling leaves 9,204 predictions for each feature strategy. Cross-comparison deduplication is unavailable.
- In 8A–B match mean absolute and signed SHAP values. Ten entries per condition across 28 groups yield 264 unique RNAs and 244 proteins. Opposing effects across observations can yield a large absolute average and near-zero signed average. SHAP allocates a fitted model's prediction. It cannot establish the effect of an intervention.

**Troubleshooting and scope.** Check hashes and sheet names before abbreviations and column types. For F1 inspect class weights. For AUC inspect outcome coding, ranking and ties. The [authors' code](https://doi.org/10.5281/zenodo.21512417) is public. Participant-level training data require consent-compatible access. This exercise reconstructs released quantities and sensitivity analyses. It does not reprocess reads, retrain the classifiers or provide new clinical validation. Do not reidentify or redistribute individual records.
