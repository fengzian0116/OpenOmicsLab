# Paper lab · Recompute selected results from open supplements

[中文](README.md) · [Method guide](../method-guide.en.md) · [Chapter 4](../README.en.md)

**Figure guides** · [Lyu and genome-wide results](lyu.en.md) · [Fragoso-Bargas and growth](height.en.md) · [Francis and bidirectional MR](francis.en.md)

These three exercises read **real aggregate data released by the authors**. Recompute statistical decisions, construct intervals, check overlaps and draw new figures. Recruitment, individual-level genotype QC, genome-wide regression and model training are outside this scope. Describe the work as a targeted reanalysis of published supplementary data. Full independent replication would require additional inputs.

| Suggested order | First online in the journal | First file to open | Question |
|---|---|---|---|
| [Case 2](case2.R) · Stature and metabolic traits | 2026-11-22 | `case2/effect-intervals.pdf` page 6 | What changes after adjustment for adult height? |
| [Case 1](case1.R) · Inflammatory bowel disease | 2026-11-04 | `case1/evidence.pdf` | How often do two sources of genetic evidence overlap? |
| [Case 3](case3.R) · Mosaic loss of chromosome Y | 2026-12-03 | `case3/smr-audit.pdf` | Can we recover SMR from GWAS and eQTL estimates? |

## First run

Download the repository and set the RStudio working directory to its root. `file.exists("04-post-gwas/papers/run.R")` should return TRUE. Paste this block in the Console. Only two add-on packages are required. The first run downloads about 62.5 MB. For a smaller start, replace `run.R` on the final line with `case2.R` for about 0.8 MB.

```r
if (!requireNamespace("readxl", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
  install.packages(c("readxl", "digest"), repos = "https://cloud.r-project.org")
}
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
source("04-post-gwas/papers/run.R", encoding = "UTF-8")
```

With packages installed, use this equivalent terminal command at the repository root. Each case can also run individually.

```sh
Rscript --vanilla 04-post-gwas/papers/run.R
```

Look under `results/04-papers/`. After three `Checks passed` messages, open each `checks.csv`. The `expected` column contains article targets or reference values derived from specified tables, `observed` is the new calculation and `tolerance` is the absolute allowance. All integer counts require exact matches. Each `source.csv` records DOI, online date, download URL and checksum. See `session.txt` for software versions. Teaching outputs are replaced on rerun. Verified workbooks can be reused offline.

The [loader](common.R) checks SHA-256 on every run. If an institutional network blocks automatic downloads, use the publisher workbook links below. Save the original files as `case1.xlsx`, `case2.xlsx` and `case3.xlsx` under `results/04-papers/`. If verification fails, preserve the file and investigate a possible HTML response, wrong supplement or publisher revision. Never bypass the check by editing the hash. When a run fails, inspect the error and source version before drawing conclusions from older outputs.

## Case 1 · Which of 441 candidate genes have additional evidence?

Lyu et al., [Multi-ancestry genome-wide and transcriptome-wide association analyses identify new risk loci and genes for inflammatory bowel disease](https://doi.org/10.1038/s41467-026-79302-1), 2026-11-04. [Publisher record](https://www.nature.com/articles/s41467-026-79302-1) · [Workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79302-1/MediaObjects/41467_2026_79302_MOESM2_ESM.xlsx) · [Authors’ code](https://github.com/XingyiGuo/IBD_genetics) · [Independent script](case1.R).

Picture two reviewers endorsing candidates. If both endorse someone, count that person once.

1. **Rebuild discovery labels.** SD9 lists 755 selected associations. Apply European P < 0.05/15,307. For tests missing or failing that result, check cross-ancestry P < 0.05/16,447. Compare every row with `Meta_Tag`. Deduplicating by gene ID gives 376 European results and 29 additional genes, totaling 405. Gene names alone give 404. The 755 selected rows cannot serve as the study-wide correction denominator.
2. **Check fine-mapping.** Filter SD10 at PIP > .5. The supplied gene names yield 141 candidates for bulk expression FOCUS alone. SD23 is the authors’ integrated candidate list. Its 945 rows represent 441 IDs, of which 324 have a previously unreported annotation. This checks the annotation as supplied. No independent historical literature search was performed.
3. **Recalculate follow-up evidence.** For SD24 derive two-sided normal P values from b and SE, then apply each row's Bonferroni cutoff. In SD25 check that H0–H4 sum to one and filter H4 > .8. These lists have 283 and 88 IDs with 80 in common. Their union is 283 + 88 − 80 = **291**, including eight additional genes from colocalization alone. This matches the article. See `membership.csv` for individual membership.

**Exercise**. In `thresholds.csv` raising the H4 threshold to .95 leaves 38 colocalized genes and a union of 286. The published positive rows allow stricter thresholds. They cannot reveal how many unlisted genes would appear at .5. We do not retrain TWAS predictors, refit FOCUS or recompute regional posteriors from individual data.

## Case 2 · Rebuild the estimates and intervals behind Figure 5

Fragoso-Bargas et al., [The genetic and proteomic determinants of pediatric stature development and their link to adult height and type 2 diabetes](https://doi.org/10.1038/s41467-026-79465-x), 2026-11-22. [Publisher record](https://www.nature.com/articles/s41467-026-79465-x) · [Workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79465-x/MediaObjects/41467_2026_79465_MOESM1_ESM.xlsx) · [Public study summaries](https://doi.org/10.5281/zenodo.23210695) · [Independent script](case2.R). The authors report that no custom analysis code was created.

Measuring children and adults with one ruler still leaves two questions. What is the childhood association alone? What remains conditional on adult height? Multivariable MR (MVMR) aims to estimate a direct effect conditional on the other exposures under sufficient conditional strength and valid instruments. Instrument sets may change too.

- `S_22` supplies 55 LDSC genetic correlations with SEs. Check z and P and reconstruct 95% intervals. The first five pages separate developmental stages and retain distinct puberty trait labels from the sheet.
- `S_23` and `S_24` contain 45 and 72 coefficients. Recalculate all 117 two-sided normal P values from β / SE. Absolute differences from the workbook are below 10⁻¹². The primary analysis includes 15 univariable IVW and 24 multivariable IVW coefficients. Each multivariable pair has a child and an adult term. Pages 6–8 use an original layout.
- For the binary outcome, form β ± 1.96 × SE, then exponentiate the point and endpoints. The child terms below appear in `t2d-adjusted.csv`. The program uses the exact normal quantile. Reserve odds ratio (OR) interpretation for the binary endpoint. Continuous glucose and insulin plots retain β. `mr-all.csv` also preserves exponentiated values for comparison.

| Exposure | Reference OR from table coefficient | Recalculated OR and pointwise 95% interval |
|---|---:|---|
| Birth length | .8549 | .8549 [.8105, .9018] |
| Height at one year | 1.0217 | 1.0217 [.9750, 1.0707] |
| Height at seven years | 1.0973 | 1.0973 [1.0506, 1.1460] |
| Comparative size proxy at age ten | 1.4180 | 1.4180 [1.2240, 1.6427] |

Four-decimal references derive from exponentiating the supplementary β estimates. The one-year interval includes one. Do not translate these results into guidance on individual growth. In `S_24` the age-seven paired weighted-median terms for fasting insulin list 1,656 and 1,761 instruments. `discordant-instrument-counts.csv` preserves the discrepancy without editing either value. It concerns sensitivity estimates. Instrument counts agree within primary IVW pairs.

**Independent extension**. Match 179 SNPs in `S_5` to the 173 cross-study records in `S_6`. Check IDs, coordinates, both alleles and MoBa effect estimates. List six missing SNPs separately. Of 173 comparable effects, 164 agree in sign with the UK Biobank age-ten proxy and 166 with the adult trait. Removing palindromes gives 131/139 and 134/139. See `direction-check.csv` and the leave-one-chromosome-out analysis in `omit-chromosome.csv`. The workbook gives common allele coding. It cannot verify the original strand assignments. Different traits across ages, SNP selection and correlated effects limit generalization. This is a sign check. GWAS, LDSC and MR instrument selection were not rerun.

## Case 3 · Recover SMR for 6,970 blood probes

Francis et al., [Genome-wide analyses identify 240 novel loci for mosaic Y chromosome loss in the Million Veteran Program](https://doi.org/10.1038/s41467-026-79691-3), 2026-12-03. [Publisher record](https://www.nature.com/articles/s41467-026-79691-3) · [Workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79691-3/MediaObjects/41467_2026_79691_MOESM4_ESM.xlsx) · [Independent script](case3.R).

1. Read GWAS bY, sY and eQTL bX, sX from S37. Set b = bY/bX. Assuming independent estimation errors, the delta method gives `SE = √[(sY/bX)² + (b × sX/bX)²]`. Recalculate P from b / SE and apply BH across all 6,970 probes. Use the authors’ SMR columns only for comparison. See maximum absolute errors in `rounding.csv`. Rounded inputs give effect discrepancies up to about 0.00000493.
2. Of 470 probes with BH < .05, require published HEIDI P ≥ .05. Exclude 233 below threshold and three missing, leaving **234**. HEIDI was not recalculated from LD and multiple SNPs. Absence of detectable heterogeneity cannot establish mediation.
3. With study-wide `Bonferroni_all` < .05 in S34, S35 and S36, recover 117 blood, 191 brain and 683 cross-tissue ACAT association results. Match the 234 eligible probes by gene name. The blood intersection is **23**. The intersection with the union of all three sets is **51**, matching `IN_TWAS` row by row in S37. Avoid adding the lengths of overlapping lists.
4. **Independent check**. Matching on unversioned Ensembl IDs gives **57**. The file `discordant.csv` lists six differing IDs. Trace symbol history and annotation releases before interpreting them. Extra matches cannot automatically be claimed as new discoveries.

```r
d <- read.csv("results/04-papers/case3/smr-recomputed.csv")
with(d, table(adj < .05, heidi >= .05, useNA = "ifany"))
read.csv("results/04-papers/case3/thresholds.csv")
```

Raising the HEIDI minimum from .05 to .10 leaves 193 eligible probes and a name-based intersection of 37. This sensitivity check cannot resolve tissue relevance, instrument validity or cohort overlap.

## Selection, quartile and permissions

As of 2026-12-13, all three first journal online dates fall between October 1 and December 13, 2026, including online-first articles. Acceptance, issue assignment and preprint dates are separate events. All appeared in *Nature Communications*, eISSN 2041-1723. For JIF quartiles in Multidisciplinary Sciences, [Akaturk](https://akaturk.com/journals/19700182758?lang=en) reports JCR Q1 for data year 2025 and [JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html) lists 8/140. This is a public secondary-source cross-check without direct access to the licensed JCR record. For formal reporting verify the [quartile definition](https://supportcenter.clarivate.com/s/article/Journal-Citation-Reports-Quartile-rankings-and-other-metrics?language=en_US) and required edition.

Article 1 carries [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Articles 2 and 3 carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Inspect individual notices on attachments and third-party materials. The repository includes independently authored programs, explanations and references. Workbooks stay local. Verify applicable permissions before further distribution.
