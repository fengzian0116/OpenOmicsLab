# 04-3 · From participant counts to 240 novel loci and bidirectional MR

[中文](francis.md) · [Chapter labs](README.en.md) · [Statistical guide](../method-guide.en.md) · [Francis et al., 2026-12-03](https://doi.org/10.1038/s41467-026-79691-3) · [Figure script](case3-figures.R) · [Recompute SMR](case3.R)

In mosaic loss of chromosome Y (mLOY), a fraction of someone's blood cells have lost the chromosome. Picture a group photo in which only some cells are missing an item. The assay signal, fraction of affected cells and number of people meeting a case definition are different quantities. Ask which denominator each figure uses.

```r
source("papers.R", encoding="UTF-8")
paper(4, 3, install=TRUE)
where <- paper(4, 3, figures=TRUE, install=TRUE)
read.csv(file.path(where, "denominators.csv"))
```

Open the five-page PDF and audits under `results/04-papers/case3/figures/`. S10 and S22–26 in the [supplementary workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79691-3/MediaObjects/41467_2026_79691_MOESM4_ESM.xlsx) define the analyses. The [source workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79691-3/MediaObjects/41467_2026_79691_MOESM6_ESM.xlsx) covers Figs. 2c and 4a.

## Figure 1 · Participants first, then loci

The three MVP groups in S10 sum to 400,970 + 99,103 + 44,039 = 544,112, rising to 749,123 with UKB. Case-control imbalance affects information. Imagine a balance where adding more to the already heavier side has diminishing benefits. Compute effective sample size as `4/(1/cases+1/controls)`. Inspect each analysis in `cohorts.csv`.

**Audit the title.** S23 has 380 joint-analysis loci, 230 flagged as novel. S26 has ten additional signals from other scans with distinct variant keys. Five lack joint P values. The remaining joint P values exceed the genome-wide threshold. Adding 230 and ten yields 240. This checks the supplied provenance and counts. Confirming global novelty would require a separate literature and locus review.

## Figure 2 · Three depths of reanalysis

**Denominators in a–c.** Original probe intensities and participant age densities require controlled data. For the 21 age strata in c use reported percentage p and size n to approximate the SE as `100 × sqrt((p/100) × (1-p/100) / n)`. The three age-bin sums are 400,970, 99,102 and 44,038. The last two fall one short of their headers. Keep these gaps visible in `denominators.csv`. The available records cannot explain them.

**Meta-analysis in d.** Picture several scales with different precision. Weight each cohort's β by 1/SE² and calculate the pooled SE as `sqrt(1/sum(w))`. This assumes aligned coding, independent cohorts and a common underlying effect. Missing cohorts contribute no weight. Starting with the cohort columns of S22 and S23, all 239 and 380 selected loci agree in direction and retain P < 5 × 10⁻⁸. Log tail probabilities avoid underflow. Eleven β differences exceed 10⁻⁶, with a maximum around .000171. See `meta_errors.csv`. Selection prevents reconstructing the genome-wide background.

**Replication and fine-mapping.** Use the aligned effects in S11, S22 and S23 to recover all 56 S25 counts across four comparisons, two novelty strata and seven measurements per stratum. Of 380 MVP plus UKB leads, BBJ provides 286 comparisons, 247 concordant effects, 135 P values below .05 and 29 below 5 × 10⁻⁸. Independent harmonization would require the original alleles and phenotype orientation.

A credible set resembles a ranked shortlist. Group S14–16 jointly by region and component to recover 334, 45 and 18 sets. Each has component-specific probability mass of at least .95, falling below .95 when its smallest entry is removed. See `credible_sets.csv`. Coverage depends on model, LD and priors. We verify the published sets without refitting the posterior.

## Figure 3 · Global diagnostics can hide local problems

Compare inflation factors by chromosome using S28. An inflation factor commonly compares the median test statistic with its null median. Chromosome 20 changes from about 1.4033 to 1.0787 in the tract-specific meta-analysis. Follow up this diagnostic. Population structure, sample size and polygenicity can all affect it. A decrease cannot rule out residual bias. Recreating the regional plots requires phased and local ancestry data.

## Figure 4a · Calculate one interval by hand

Ten PGS groups, four age ranges and four BMI groups give 160 cells including 323,264 participants. The first contains five cases among 275 people, about 1.82%. With few events a symmetric approximation can be unreliable. The Wilson interval inverts the binomial score test.

```r
100 * prop.test(5, 275, correct=FALSE)$conf.int
x <- read.csv("results/04-papers/case3/figures/wilson.csv")
x[x$max_interval_error_pp > 1e-8, ]
```

The first interval is approximately 0.779%–4.185%. The analytic formula and the R function agree in all 160 cells. Two source intervals differ by more than 10⁻⁸ percentage points, both by less than 10⁻⁵. These strata have a smaller denominator than the entire MVP.

## Figure 4b · Separate each decision

Think of instruments as arrows pointing at the same question. Alternative pathways can bias even a precise pooled estimate. S40 and S41 each provide 32 tests. Recompute two-sided normal P values from the random-effects IVW estimate and SE. Use .05/32 within each direction, then inspect Egger intercepts, fixed effects and weighted medians.

```r
mr <- read.csv("results/04-papers/case3/figures/mr.csv")
with(mr, table(direction, ivw, retained))
subset(mr, ivw & !retained, c(exposure, outcome, p, egger_intercept))
subset(mr, retained & median_p >= .05, c(exposure, outcome, median_p))
```

Fourteen forward tests pass IVW. Cystatin C has Egger intercept P about .0174. Adding the intercept criterion P > .05 leaves 13, matching the published list. Also requiring nominal weighted-median support leaves 12. Six reverse tests pass the main checks. A low-powered intercept test can miss horizontal pleiotropy. Recheck both t tests in each of the 19 two-exposure models in S42 using `number of instruments − 2` degrees of freedom. Adjusting for smoking changes the estimand. Distinguish the univariate estimate from the conditional direct effect.

## Follow SMR and TWAS

The quick script rebuilds SMR from association estimates and SE for 6,970 probes. BH retains 470. Applying published HEIDI results leaves 234. The intersection with the TWAS union is 51 by name and 57 by version-stripped Ensembl ID. Examine the six differences in `discordant.csv` one level up. Re-estimating HEIDI and ACAT, selecting instruments and deriving participant phenotypes require more inputs. See the [data statement](https://www.nature.com/articles/s41467-026-79691-3) for access requirements and obtain the relevant LD, annotations and QC records.
