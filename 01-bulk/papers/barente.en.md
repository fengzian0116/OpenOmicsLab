# 01-2 · Will a protein model travel to a different assay?

[中文](barente.md) · [First exercise](README.en.md) · [Barente et al., 8 October 2026](https://doi.org/10.1038/s41467-026-78443-7) · [Article and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13812479/) · [Archived analysis](https://doi.org/10.5281/zenodo.22147639)

Two rulers can rank the same person tallest while one measures inches and the other centimeters. Even perfect rankings do not make the values or model coefficients interchangeable. Follow four levels of evidence from **probe pairs to study comparisons, cohorts and trait predictions**. Will keeping only the most consistent probes help every model?

## Run

Start in the project root. The first run fetches 17 supplements totaling about 7 MB and three [pinned annotation archives](barente-annotations.csv) totaling about 102 MB. The script reads only the verified SQLite databases. Your installed annotation packages remain untouched.

```r
source("papers.R", encoding="UTF-8")
paper(1, 2, install=TRUE)
d <- paper(1, 2, figures=TRUE, install=TRUE)
view_table <- function(x) read.csv(file.path(d, paste0(x, ".csv")))
view_table("checks")
```

Open `results/01-papers/case2/figures/figures.pdf` for ten pages of original graphics. The [driver](case2-figures.R) uses separate routines for [probes](barente-probes.R), [GO](barente-go.R) and [model comparisons](barente-models.R). Passing checks include recovery of known discrepancies. SD means standard deviation. SD followed by a number refers to a Supplementary Data file.

## Figure 1 · Three ways of counting a list

1. **1A–C.** SD1 contains 33,637 rows across 3,311 probe pairs. Within each pair, Spearman ρ asks whether the two platforms rank individuals similarly. Between studies, align probe pairs and use Pearson correlation to ask whether two columns of ρ rise and fall together. A probe pair is now the unit. Collapse the six extra records sharing a pair and study by their median before building the matrix. Fourteen comparisons produce 91 pairwise estimates. `fig1-agreement.csv` records the denominator for each.
2. **Change the weights.** Fourteen comparisons come from eleven cohorts. First aggregate platform combinations within each cohort, then take the median across cohorts. The count with median ρ above 0.6 changes from 945 to 875. Eighty-four leave and fourteen enter. Among 2,703 pairs initially in at least five cohorts, omitting one cohort at a time changes 9–138 decisions. Several platform combinations may share participants.
3. **SD2–3.** Recover normalization changes row by row. Among pairs measured in at least five cohorts, 1,547 have consistently positive signs and seven consistently negative signs. At median >0.6 the counts are 449 at SD <0.1 and 773 at SD <0.2 including the first 449. SD3 quality labels agree. The text gives 431 and 757. The 1,394 pairs with median >0.4 involve 1,159 Olink and 1,376 SomaSeq IDs, one fewer each than reported. Retain both versions without tuning cutoffs.
4. **Supplementary mixture.** Imagine a bag of seeds from two overlapping size distributions. Nonparametric EM iteratively updates the probability of each seed belonging to each group and the group distributions. Following the archived analysis, use 3,287 distinct medians above −0.25, `mixtools::npEM` with bandwidth 0.01 and starting centers 0 and 0.6. Observed values bracketing posterior probability 0.5 are about 0.3830 and 0.3843. This boundary depends on selection and bandwidth and has no universal clinical interpretation.

## Figure 2 · Define the background before testing enrichment

The 17 supplements cannot fully reconstruct dilution and concentration in 2A–F, longitudinal repeats in 2G or pQTL groups in 2H. Related tables support three separate investigations.

- All six SD4 medians equal the 10th percentile and lie below the 25th. Do not guess the true medians. SD5 lacks an unambiguous adjustment-model label across records. The 6,177 and 7,414 rows have only 2,059 and 3,707 distinct within-cohort pair keys. Report key counts and sample ranges.
- SD6 contains 2,728 pairs per correlation definition. Select a Pearson or Spearman within-pair measure, then compute Pearson correlation of that measure with probe SD across pairs. Of twelve overall and stratified SD7 cells, eight agree within rounding. Four stratified SomaScan cells resemble the results with pair-statistic labels exchanged. The cause remains uncertain. `fig2-dispersion.csv` also reports the alternative outer Spearman correlation.
- **2I starts from annotations.** Compare books carrying a given tag with other books, counting a repeated tag on one book once. Map SomaSeq IDs to Entrez and direct human GO terms. Deduplicate each pair-term key. Keep terms with at least three pairs. Use a two-sided Wilcoxon rank-sum test with continuity correction against all other pairs. Apply BH to all tested terms. A distributional comparison needs additional shape assumptions for interpretation as a median shift.

| Fixed human annotation org.Hs.eg.db 3.18.0 | Code inventory 0.99.7 | Methods 0.99.10 |
|---|---:|---:|
| Pairs with any GO link | 2,795 | 3,290 |
| Terms tested | 4,438 | 4,826 |
| BH <0.05 | 46 | 47 |
| Higher in-term median among these | 35 | 26 |

Versions refer to [SomaScan.db](https://bioconductor.org/packages/3.18/data/annotation/html/SomaScan.db.html). Version 0.99.7 matches SD8 term counts, both medians, differences, P and adjusted values term by term. Public versions and numerical agreement informed this selection. Other parts of the authors' environment may differ. Only 33 terms pass under both versions. The SD8 adjusted values for GO:0005615 and GO:0005576 are 7.84×10⁻²⁶ and 4.23×10⁻²². The text gives 3.5×10⁻²⁶ and 7.1×10⁻²². Limiting controls to other annotated pairs reduces the first median difference from about 0.288 to 0.253. The latter sensitivity table gives raw P only. Shared proteins can still induce dependence between probe pairs.

```r
g <- view_table("fig2-go-versions")
with(g, table(v7=q_v7 < .05, v10=q_v10 < .05, useNA="ifany"))
subset(g, term %in% c("GO:0005615","GO:0005576"))
```

## Figures 3–4 · Check which traits have a denominator

Think of the LASSO penalty as a baggage limit. Decide which items are eligible to pack. The fitting algorithm then shrinks coefficients, sending some to zero. Eligibility and actual inclusion have different counts.

1. Check SD9 case plus control counts for binary endpoints. SD10 reports eligible predictor counts from 2,053 down to nine at eleven cutoffs. The −1 value means no filtering. Modeling uses a sample-size-weighted average correlation, while Figure 1 summarizes pair medians.
2. Read 37,889 and 30,434 nonzero coefficients from SD11 and SD12. Count within trait and cutoff to recover all 357 cells of SD13, 17×11 filtered and 17×10 random. Coefficients alone cannot recover participant predictions.
3. In 3A–B divide each SD14 test score by the unfiltered UKB holdout score for that same trait. Age and BMI use R². Diseases use AUC. All seven FinnGen traits and only five of fourteen G&H traits have a matching UKB denominator. Average same-platform Olink losses are 5.67% and 8.40%, agreeing with the text. The latter describes the five matched traits. Leave the other nine denominators missing.
4. For 3C and Figure 4 find peaks from raw scores. SomaScan age predictions peak at 0.4 in both cohorts. BMI peaks at 0.3 and 0.4 respectively, and hypertension I10 at 0.4 and 0.6. At 0.9 only nine predictors remain. Strict filtering can discard useful predictors.

```r
subset(view_table("fig3-denominators"), !in_UKB_test)
subset(view_table("fig3-relative"), cutoff == -1)
view_table("fig3-6-paired-effects")
```

**Recover percentages.** Average `(new score − reference)/reference` across matched observations. Across 21 trait-cohort combinations, the retrospectively best cross-platform scores average 10.91% above the unfiltered scores. The two-sided exact Wilcoxon–Pratt P is 9.54×10⁻⁷. The reference itself was a candidate. The maximum must equal or exceed it. This P value checks the published calculation and cannot establish that the selection strategy generalizes.

SD15 uses size-matched random subsets. Across 210 cross-platform records aligned at the same cutoffs, the random strategy averages 13.14% below filtering. The uncorrected normal approximation gives P about 1.68×10⁻²⁷, consistent with printed precision. The exact sign distribution gives 9.85×10⁻³⁵. Ten cutoffs for one trait violate independence. Average within trait and cohort first and random subsets score lower in 19 of 21 groups. Shared participants can still induce dependence.

## Figures 5–6 · Where you select the cutoff matters

Align the 132 rows in SD16 by cohort, trait and cutoff for 44 matched triplets in 5A–D. Median training minus same-platform test R² is about 0.097. Training minus Olink test R² is about 0.107. The first gap includes training optimism. Neither gap isolates the platform effect.

6A–B start with unfiltered models in SD17 and remove coefficients after training. If you discard items from an already packed bag, the remaining items stay in place. Truncating coefficients and refitting can assign different weights to correlated predictors. Match 462 rows across strategies. All 42 unfiltered starting values agree. 6C–D compare 84 observed peaks and their cutoffs. In 6E, relative to fitting first, filtering first improves the mean paired peak comparison by about 0.74% for Olink (exact P=0.0583) and 2.99% for SomaScan (P=0.000852). These pairwise ratios cover 21 comparisons per platform. Scaling first by the UKB test baseline leaves only 12 checkable per platform.

Pratt ranking includes zero absolute differences. Only nonzero ranks exchange signs. `bar_pratt()` accumulates a two-sided probability distribution and doubles ranks to retain half-ranks. Its reference distribution relies on assumptions including independently exchangeable signs of paired differences. Treating selected peaks as prespecified scores can overstate evidence.

```r
x <- view_table("fig6-frozen-cutoff")
table(x$strategy, x$apparent_advantage > 0)
x[which.max(x$apparent_advantage), ]
```

**Exercise answer.** For the five traits evaluated in both cohorts, choose the cutoff in one cohort and use it unchanged in the other. Two directions, two platforms and two strategies yield 40 comparisons. Twenty scores fall below the target cohort's retrospective peak. Both cohorts have already been examined. Treat this as a sensitivity analysis. A new study should put selection in inner training folds and reserve untouched data for validation.

**Troubleshooting.** Check hashes, direct versus ancestor annotations, background and deduplication keys if counts change. Keep missing denominators as NA. Individual-level UKB, FinnGen and Genes & Health access requires approval. Additional internal cohorts also have restrictions. This lesson does not retrain LASSO on participants. Correlation alone cannot establish measurement agreement.
