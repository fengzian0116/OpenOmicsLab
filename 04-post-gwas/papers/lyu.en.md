# 04-1 · How much can one Manhattan peak tell us?

[中文](lyu.md) · [Chapter labs](README.en.md) · [Statistical guide](../method-guide.en.md) · [Paper](https://doi.org/10.1038/s41467-026-79302-1) · [Pinned author repository](https://github.com/XingyiGuo/IBD_genetics/tree/021c4064c371887f8ffbb0d5f3995e061eb0df75)

Lyu and colleagues published their inflammatory bowel disease study on 2026-11-04. Imagine a circuit board with several warning lights wired together. One fault can light them all. Nearby variants often travel together through inheritance, a pattern called linkage disequilibrium (LD). Count significant rows, independent signals and candidate genes separately.

## Run one layer at a time

Start at the repository root. The primary workbook is about 54 MB. Chromosome 22 adds about 31 MB. The full set contains 132 compressed files totaling 2,164,227,772 bytes and reuses the smaller download. Allow several extra GB for temporary files and plots. The exercise uses public R packages and summary statistics.

```r
source("papers.R", encoding="UTF-8")
paper(4, 1, install=TRUE)
paper(4, 1, genome="chr22", install=TRUE)
paper(4, 1, figures=TRUE, install=TRUE)
# Uncomment when disk and network capacity allow
# paper(4, 1, genome="all", install=TRUE)
```

[Genome analysis](case1-genome.R) · [Input, matching and graphics](genome-functions.R) · [File manifest](gwas-files.csv) · [Figures 3–4](case1-figures.R) · [TWAS and supporting evidence](case1.R). Inspect `results/04-papers/case1/`. If SHA-256 checks fail, inspect file size, proxy responses and the upstream version before downloading again. Only one chromosome needs to be read at a time.

## Figures 1 and 2 · Screen summary statistics

Open `gwas/chr22/manhattan.pdf`. The pages cover the European and joint European plus East Asian analyses. Read inflammatory bowel disease (IBD), Crohn's disease (CD) and ulcerative colitis (UC) from top to bottom. GRCh38 position runs horizontally. The vertical coordinate is −log10(P), so 10⁻⁹ has height 9. Height describes incompatibility with the null. Read the effect allele and β for direction and magnitude.

1. Check chromosome, position and marker key on entry. Count exclusions and use finite P in (0,1]. Apply P < 5 × 10⁻⁸ to the original values. Keep all significant points and plot occupied grid cells for the background. The plotted height is capped at 30.
2. Within each analysis, trait and chromosome, join SD4 or SD5 by the marker key containing position and alleles. Verify allele order, β and SE with absolute tolerance 10⁻⁸ and P with relative tolerance 10⁻⁸. For rounded SD3 leads verify position, alleles and relative P error below 0.5%.
3. The small run reads 1,035,382 rows, matching 2,956 significant records and two leads. For the complete run open `gwas/all/analyses.csv` and `chromosomes.csv`.

| Analysis | IBD | CD | UC | Significant rows |
|---|---:|---:|---:|---:|
| EUR | 27,922 | 14,154 | 22,172 | 64,248 |
| EASEUR | 33,856 | 20,918 | 28,234 | 83,008 |

Of 72,895,448 rows, all 147,256 significant records matched without extras or omissions. Open circles mark the 63 verified lead–trait combinations in SD3. Inferring the number of novel loci requires LD, conditional analyses and boundaries of known loci. Shared samples also preclude treating these two analyses as independent replication.

**Change the cutoff.** Predict the effect of stricter selection before summing the columns. Full counts are 129,167, 147,256 and 156,331. Treat these alternatives as sensitivity checks and predefine the primary threshold.

```r
x <- read.csv("results/04-papers/case1/gwas/chr22/analyses.csv")
colSums(x[c("below_1e_8","below_5e_8","below_1e_7")])
stopifnot(all(x$matched == x$published), all(x$additional == 0))
```

## Figure 3 · Follow the selection of genes

Think of TWAS as predicting a meter reading from genetic information and asking whether that predicted reading is associated with the trait. APA-WAS and AS-WAS focus on polyadenylation and splicing. FOCUS distributes posterior support among correlated predictors. A PIP depends on the LD reference, weights, model and priors. In `figures/selection.csv` filter PIP > 0.5 before counting distinct genes. Bulk TWAS gives 141 plus 61 from regions outside the fine-mapping analysis. The earlier set of 405 genes covers all significant TWAS associations.

**Inspect a discrepancy.** Of 156 distinct names in SD20, 152 have a row with PIP > 0.5. Adding the 55 in SD21 gives 207 under this rule, compared with 211 in the text. Retain both. Integrated SD23 has additional filtering and name changes. The shortlists do not recover every decision.

- Exclude previously reported TWAS genes in SD23 and group by model and Ensembl ID. Join source points by chromosome and `floor((start+end)/2)` and verify the set of associated phenotypes. Truncated labels leave only 233 distinct strings across 249 rows. We recover 248 unique IDs from 248 rows. An additional BMS1P4 entry at 73,723,156 on chromosome 10 remains unmatched in `coordinate_audit.csv`.
- All 134 IDs in Supplementary Fig. 3 match. With 67 shared, the union is 248 + 134 − 67 = 315. After integrating other xQTL evidence, 324 of 441 candidates are labeled unreported. The reference sets for novelty differ.
- Split all 18 lists in Supplementary Fig. 4. Exactly 218 tokens occur in one list only. A date-like label and a missing SEPTIN8 appear in `name_mismatch.csv`. Confirm IDs before changing labels.
- The quick run recalculates two-sided SMR tests and checks H4. There are 283 SMR-supported genes plus eight additional colocalization-supported genes. This does not refit predictors or infer LD from participants.

## Figure 4 · Define an edge

One gene can have many compound links. Multiple resources can also describe one link. SD32 starts with 57 genes and 758 compound labels. Matching the explicit phase strings in the script yields 44 genes, 221 labels and 230 distinct pairs, matching the figure's set. Including source labels gives 262 records, with two source combinations unique to each table. Including mixed human and veterinary approval labels changes the totals to 45, 222 and 231. The reconstruction identifies a compatible rule. The authors' original cleaning sequence is unknown. These associations cannot establish treatment efficacy.

## Practice · Why subtract one?

Among 23,831 background genes in SD28, 348 are differentially expressed. Drawing 441 gives an expected overlap of 6.44. The observed overlap is 31. “At least 31” uses the complement of “at most 30.” All 12 calculations reproduce the reported precision. A new analysis needs a justified detectable background and an assessment of unequal selection probabilities.

```r
phyper(31-1, 348, 23831-348, 441, lower.tail=FALSE)
phyper(31,   348, 23831-348, 441, lower.tail=FALSE)
```

The results are approximately 5.979 × 10⁻¹³ and 1.045 × 10⁻¹³. The second omits exactly 31. SD29–31 contain 418 selected concordant rows. Without the full denominator a claim of 100% agreement would be unjustified.

## Scope

This exercise rebuilds two genome-wide plots, verifies quantities behind two relationship diagrams and reruns selected supplementary statistics. Cohort recruitment, individual-level regressions, predictor training, spatial images in Supplementary Fig. 5 and licensed database queries remain outside the replay. For an authorized extension, pin cohort-level statistics, gene annotations and LD versions using the [article's availability statements](https://www.nature.com/articles/s41467-026-79302-1).
