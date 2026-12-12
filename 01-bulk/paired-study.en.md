# Public data lab · How many independent observations are in eight columns?

[中文](paired-study.md) · [Chapter 1](README.en.md) · [Analysis script](paired-study.R) · [Research worksheet](../docs/protocol.en.md)

**Predict the answer.** Four donors each contribute one cell line measured twice. A gene changes in the same direction in all four pairs. Can a simple two-sided sign-flip test reach P < 0.05?

Here we use real public data. The original paper highlighted CRISPLD2, so the target choice is retrospective. Ask how pairing affects an estimate and how the number of donors limits inference. **This exercise provides neither independent validation nor a new discovery.**

## 1 · Install once, then analyze

Start a fresh R session at the repository root. The first script installs missing Bioconductor packages into `local/study-library`. Installation requires internet access. Skip it once the packages are present. The second script works offline and overwrites the example files in `results/paired-study/`. Both locations are ignored by Git.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
source("01-bulk/study-install.R", encoding = "UTF-8")
source("01-bulk/paired-study.R", encoding = "UTF-8")
```

Alternatively, run `Rscript --vanilla 01-bulk/study-install.R` followed by `Rscript --vanilla 01-bulk/paired-study.R` in the terminal. Check [Bioconductor and R compatibility](https://bioconductor.org/install/) if packages fail to load. Reference versions were R 4.4.1, airway 1.26.0, limma 3.62.2 and edgeR 4.4.2. Read the plot below if you want to inspect the output before running.

![The left panel connects observations within each donor. The right panel compares the paired estimate with an unpaired fit and four leave-one-donor-out fits.](../docs/pairing.png)

Each line at left represents one cell line. Its color matches the fit at right that omitted that donor. The top estimate is primary. The grey estimate deliberately ignores pairing. Horizontal lines are pointwise 95% intervals. Omit 1–4 follow the row order in `pairs.csv`.

## 2 · Check the units first

The original [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) includes multiple conditions. [airway](https://bioconductor.org/packages/3.20/data/experiment/html/airway.html) contains a subset of human airway smooth muscle counts. We require albut to be untrt throughout, then compare dex trt with untrt. Each donor must appear once per condition. Sequencing records and repeated observations on the same person do not create new donors.

```r
res <- function(f) read.csv(file.path("results/paired-study", f))
s <- res("design.csv")
with(s, table(donor, group))
pairs <- res("pairs.csv")
pairs$treated - pairs$control
refits <- res("sensitivity.csv")
refits[, c("analysis", "log2FC", "lower", "upper", "BH")]
```

Expect four rows by two columns with a one in every cell. The script verifies that a shuffled sample sheet and a broken pair are rejected. For missing pairs or repeated conditions, revisit the design before adapting this analysis.

## 3 · Choose the model before reading P values

- Of 63,677 input rows, 14,332 reach 1 CPM in at least four samples. This filter ignores group labels. Use TMM in edgeR for effective library sizes, then [voom](https://pubmed.ncbi.nlm.nih.gov/24485249/) for precision weights on log₂ CPM. The primary model `~ donor + group` estimates a within-donor contrast.
- Moderate residual variances with limma and apply BH across all tested genes. CRISPLD2 (ENSG00000103196) has an estimated log₂ difference of **2.614**, pointwise 95% interval **2.215–3.013** and BH-adjusted P near **2.93 × 10⁻⁵**. The design gives `df_residual` of 3. The `df_moderated` value near 8.315 borrows information about variance across genes. There are still four donors.
- The comparison model `~ group` omits donor, yielding 2.637 with interval 2.063–3.211. The sampling design should determine the primary model. Avoid choosing a model by its smaller P value.
- Leave out each donor in turn, holding the tested gene set fixed while refitting normalization, weights and model. Point estimates span 2.476 to 2.874. These refits share observations and measure influence only.

## 4 · Why is there also a P value of 0.125?

```r
null <- res("sign-flips.csv")$mean_change
observed <- mean(pairs$delta)
c(patterns = length(null), extreme = sum(abs(null) >= abs(observed) - 1e-10))
range(refits$log2FC[startsWith(refits$analysis, "omit_")])
```

The equal-weight mean of four within-donor log₂ CPM differences is about 2.608. If labels within each pair are exchangeable under the null, or the independent differences are symmetric about zero, we can flip their signs independently. There are 16 patterns. All positive and all negative are equally extreme, giving a two-sided P of **2/16 = 0.125**. Even four concordant pairs cannot cross 0.05.

This is an unadjusted, equal-weight sensitivity analysis for one target. The primary weighted model borrows information across genes and uses different assumptions and a different reference distribution. Report both with their limitations. Keeping only the significant finding would hide the small sample size.

## 5 · What could support a new study?

[Himes and colleagues](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0099625) reported 316 differentially expressed genes. This workflow returns 4,847 rows below BH 0.05 in `all-genes.csv`. Quantification, filtering and modeling differ. The gap cannot be attributed to pairing alone or used to rank pipelines. Cite the original paper, the [airway package](https://doi.org/10.18129/B9.bioc.airway) and the methods. The package lists LGPL. Check underlying data rights separately. This repository distributes original scripts and an analysis plot.

**Exercise.** Save the original output, change `min_samples` from 4 to 5 and run again. Compare the number tested in `summary.csv`, the primary coefficient, interval and BH value. A different gene set can affect the multiplicity correction, TMM, mean–variance trend and variance moderation. Preserve both runs and restore the default.

External replication would require independent donors. Specify the cohort, treatment definition, identifier mapping and model. Rule out redeposited samples before checking effect direction, magnitude and uncertainty. This reanalysis uses one source only. The cell-line comparison cannot establish clinical benefit.
