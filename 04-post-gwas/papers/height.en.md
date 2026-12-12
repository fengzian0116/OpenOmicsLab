# 04-2 · Are birth length, childhood height and adult height interchangeable?

[中文](height.md) · [Chapter labs](README.en.md) · [Statistical guide](../method-guide.en.md) · [Article](https://doi.org/10.1038/s41467-026-79465-x) · [Cross-cohort and MR script](case2.R) · [Figure script](case2-figures.R)

Fragoso-Bargas et al., 2026-11-22. Think of growth as a family album. Different people turn up in each picture and two children can exchange places in a height ranking. Label every picture with age, cohort, measurement and sample size. Recalled comparative body size at age ten deserves its own label alongside measured height.

```r
source("papers.R", encoding="UTF-8")
paper(4, 2, install=TRUE)
here <- paper(4, 2, figures=TRUE, install=TRUE)
read.csv(file.path(here, "families.csv"))
```

Open `results/04-papers/case2/figures/figures.pdf`. The S numbers refer to the [supplementary tables](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79465-x/MediaObjects/41467_2026_79465_MOESM1_ESM.xlsx). The Fig. 2 means come from the [source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79465-x/MediaObjects/41467_2026_79465_MOESM5_ESM.xlsx).

## Figure 1 · How many signals occur at each age?

- **a–b**. S1 records 12 MoBa visits ranging from 72,704 at birth to 27,924 at age eight. The same child can attend multiple visits. Match S2 and S4 by age to recover 548 conditional signal records. COJO is like listening for one voice after accounting for the others in a choir. Applying marginal P < 5 × 10⁻⁸ to the selected rows retains 538. Conditional effects, marginal effects and deduplication across visits answer different questions. See `timepoints.csv`. SNP heritability rises from .1578 to .4000 with error bars of one SE. This describes population variation under a particular model. It cannot assign 40% of one person's height to genes.
- **c**. Rebuild a 14 × 14 matrix from S3 using both trait names. Check symmetry and the diagonal. Two distinct pairs in `rg_outside_bounds.csv` have estimates 1.0014 and 1.0086. Preserve the estimates and SE. Sampling variation in an unconstrained estimator can push an estimate past the boundary of a population correlation.
- **d–e**. Count the supplied groups of 179 representative variants in S5 to obtain 60, 71 and 48. S8 has four scores at 14 ages across three sex strata, giving 168 records. Plot the pooled stratum. S4 contains selected signals only. Filling absent estimates with zero would distort clustering. Full reclustering needs the complete 179 × 12 trajectories. The quick script also checks 173 aligned variants. Of these, 164 agree in direction for the age-ten proxy and 166 for adult height.

## Figure 2 · How much variation can a polygenic score explain?

A PGS adds many small clues with different weights. R² is the fraction of between-person variation explained by the fitted model, dependent on cohort, age and covariates. S13 has 14 ALSPAC and 12 MoBa visits. Plot these separately because matching row numbers need not represent the same age.

Fig. 2c–d provides 48 means across two sex strata, two extreme deciles and 12 visits. Match sex and visit, then subtract the first decile from the tenth. Gaps at birth are 1.29 cm for girls and 1.27 cm for boys. At seven they are about 7.73 and 7.50 cm. Check year eight in `deciles.csv`. Means cannot reconstruct individual trajectories, within-group variance or repeated-measure correlations.

## Figure 3 · How much information does another variable add?

Start with a puzzle partially filled by parental height. How many more spaces does PGS fill? S14 contains five models per visit, all including sex, for 60 rows in total. Compare the two nested models with matching visit and reported N. At birth R² increases from .04715552 to .05638740. The gain is .00923188, about 0.92 percentage points. This explains about 0.97% of the previously unexplained variation.

```r
d <- read.csv("results/04-papers/case2/figures/increment.csv")
d$change_pp <- 100 * (d$both - d$parents)
d$fraction_left_explained <- (d$both - d$parents) / (1 - d$parents)
d[which.max(d$change_pp), ]
```

Equal sample sizes are a first check. With authorized records, compare participant IDs, missingness rules and performance on held-out samples. Training R² can overstate the value of new predictors.

## Figure 4 · Find the denominator

Imagine each disease category as a register. Finding 16 names among 249 gives 16/249. Split and deduplicate the supplied lists for all 174 terms in S15–20 and verify overlap counts and ratios. The six tables have 20, 11, 7, 4, 2 and 2 terms below the reported FDR threshold. Selected lists cannot recover the original correction over the full background. Fig. 4c needs every time-specific effect, allele and SE. The scripts check the records available in S4–6.

## Figure 5 · Adjusting for adult height

Open `effect-intervals.pdf` one directory above. The first five pages cover 55 genetic correlations. The final three cover 39 IVW estimates. S23–24 contain 117 estimates overall. For binary outcomes exponentiate β and β ± 1.96 SE. Keep continuous outcomes on their original scale. Adjusting for adult height gives an age-one estimate for type 2 diabetes of OR 1.0217, interval .9750–1.0707, which includes one. Univariate and multivariable MR have different estimands. The latter also needs conditional instrument strength and exclusion restrictions. This cannot justify intervening on a child's height.

## Figure 6 · Distinguish the score, measured height and external evidence

Three of 16 score associations in S25 pass BH. S27 provides 24 combinations of cohort, protein, age and score. Childhood PGS estimates for IGF1 are about .143 in ALSPAC and .134 in HOLBÆK, compared with −.052 at 16 months in OTIS. Inspect ages and intervals before judging agreement.

| Association | Sheet | Tests | Raw P < .05 | BH < .05 |
|---|---|---:|---:|---:|
| PGS and metabolic traits | S28 | 44 | 10 | 7 |
| PGS and Olink | S30 | 298 | 42 | 0 |
| PGS and mass spectrometry | S31 | 2,432 | 369 | 5 |
| Measured height and mass spectrometry | S32 | 1,216 | 286 | 82 |
| Measured height and Olink | S33 | 149 | 39 | 16 |

Recomputing BH within each complete table reproduces all threshold decisions across six families. `adjustment.csv` matches proteins against S34–35. All 98 directions persist after adding covariates, with 73 + 15 = 88 nominal P values below .05. Sample sizes decrease in some models. Rechecking only 98 selected proteins is a sensitivity analysis. Report selection, multiple testing and attrition.

**Troubleshooting.** Spreadsheet programs may display age bands as dates in 2026. Read as text and use the published definition. Participant cohorts have access conditions. This exercise does not rerun REGENIE, LDSC, COJO, colocalization, participant scoring, instrument extraction or proteomic regressions. For a full upstream analysis consult the [article's data statement](https://www.nature.com/articles/s41467-026-79465-x).
