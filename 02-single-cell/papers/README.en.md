# Read and recalculate · Three single-cell papers

[中文](README.md) · [Single-cell chapter](../README.en.md) · [Methods for beginners](../method-guide.en.md)

These exercises independently recalculate specific quantitative results using the authors’ real, publicly available intermediate data. **The scope is the statistical analysis of selected panels.** The scripts produce original plots and numerical checks. They omit upstream processing from sequencing reads and model training. Each lesson distinguishes published findings from additional checks.

| Suggested order | Question | Target | Input size |
|---|---|---|---:|
| [Case 3](case3.R) | Does the same annotation method lead in every dataset? | Kim et al., Fig. 2d–f | ~0.32 MB |
| [Case 2](case2.R) | Can we recover AUC from curve coordinates? | Madduri et al., Fig. 2a | ~14.1 MB |
| [Case 1](case1.R) | How stable are clusters after subsampling? | Miihkinen et al., Fig. 3G | ~5.8 MB |

## Setup and execution

Start R in the repository root. Install missing packages once. Only case 1 needs `arrow` to read columnar Parquet tables. Cases 2 and 3 use `readxl`. All use `digest` for SHA-256 validation. Locally verified on Windows with R 4.4.1, arrow 22.0.0, readxl 1.4.5 and digest 0.6.39.

```r
needed <- c("digest", "readxl", "arrow")
missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
```

Run any line independently in a terminal. Initial downloads require internet access. Subsequent runs use verified local files. In the R console you can also use `source("02-single-cell/papers/case3.R")` and change the case number.

```sh
Rscript --vanilla 02-single-cell/papers/case3.R
Rscript --vanilla 02-single-cell/papers/case2.R
Rscript --vanilla 02-single-cell/papers/case1.R
```

Open `results/02-papers/case1/`, `case2/` or `case3/`. `source.txt` records URL and digest, `session.txt` records versions, and `checks.csv` reports expected values, observations, absolute tolerances and pass status. Failed checks stop execution. For download errors, verify the publisher link. For a checksum mismatch, preserve the original file and investigate version changes before accepting new input.

## Case 1 · Sampling depth and cluster stability

[Extended lab for Figures 1–3](miihkinen.en.md) · Compare metadata versions, simulate richness, enumerate sample subsets and solve cluster assignments. The short exercise below covers Figure 3G.

Miihkinen M, Chu Y, Vakkilainen S et al. [Estimating the completeness of large-scale single-cell sequencing projects](https://doi.org/10.1038/s41467-026-78221-5). *Nature Communications* 17, 11444. 2026-10-08. [GitHub](https://github.com/mitroe/AtlasCompleteness) · [Zenodo](https://doi.org/10.5281/zenodo.21889282) · [Parquet](https://raw.githubusercontent.com/mitroe/AtlasCompleteness/4ed49afbd63b1fe4874acd4f0d56cbce816edb9c/code/stability_long.parquet) · [R](case1.R)

**Intuition.** Randomly remove people from a directory and rebuild their friendship groups. A group whose members still cluster together is stable under that subsampling. Entirely lost small groups are missing from any assessment restricted to matched groups.

**Calculation.** The authors subsampled human prefrontal cortex single-nucleus data, reclustered and matched old and new clusters using graph connectivity. Start with 1,991,060 aggregate rows at commit `4ed49afb`. `full` represents original connectivity, `inter` links original and sampled clusters and `assign` records matches. Join 49,967 pairs by sample, sampling depth, iteration and cluster indices. Row order cannot establish identity.

1. Use diagonal `full` entries for original within-cluster connectivity and matched `inter` entries for between-cluster connectivity. Average the smallest positive entry on each side to obtain the offset, here 0.001586.
2. Add that offset to both quantities, capping each at 1. Divide matched connectivity by original within-cluster connectivity, again capping at 1, to obtain cluster agreement (CA).
3. Average matched entries within sample and depth, then take the median across available samples. The seven samples selected by the authors are located by byte-sorted key position in the pinned table. Verify identities again if the source changes.

**Published target and observed result.** The text accompanying Fig. 3G reports a median CA above 0.95 at 3,000–4,000 cells per sample. In `stability.csv` the median is 0.966450 across seven samples at 3,000 cells and 0.969126 across six available samples at 4,000. Vertical ranges in `stability.pdf` show variation among samples. At 3,000 cells the minimum is about 0.933, below 0.95.

**Extra check.** Giving each iteration equal weight yields medians around 0.965977 and 0.969028. The participating samples change across depths, so these two points cannot determine an optimal sequencing target. This exercise does not rerun clustering, richness estimation or rare-population recall.

## Case 2 · Recover AUC from 120 ROC curves

Madduri AV, Ellis RJ, Lakhani CM et al. [Single-cell machine learning uncovers genetically anchored, cell-type specific programs of Alzheimer’s disease](https://doi.org/10.1038/s41467-026-77651-5). *Nature Communications* 17, 11124. 2026-11-09. [GitHub](https://github.com/AdiVM/TriSCOPE_RNASeq_Alzheimers_Analysis) · [Zenodo](https://doi.org/10.5281/zenodo.21793738) · [XLSX](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77651-5/MediaObjects/41467_2026_77651_MOESM29_ESM.xlsx) · [R](case2.R)

**Intuition.** Lowering an alarm threshold can capture more real events while also raising false alarms. The ROC curve records false-positive rate (FPR) and true-positive rate (TPR) over thresholds. Its area (AUC) measures ranking discrimination. Random ranking has expected AUC 0.5.

**Calculation.** Read only `Fig2a` and retain `individual_split` curves. Six brain cell types, four feature sets and five train/test splits give 120 curves. Preserve point order and sum each `increase in FPR × average endpoint TPR`. A diagonal from `(0,0)` to `(1,1)` should give 0.5. Average split areas with equal weights. The published spread uses the square root of mean squared deviations with denominator 5. R’s `sd()` uses 4 here. The output includes both.

**Published target and observed result.** For `APOE + Genes`, the paper reports mean AUCs across six classes ranging from 0.620 ± 0.072 to 0.695 ± 0.052. In `auc-summary.csv`, excitatory neurons give 0.620486 ± 0.072219 and inhibitory neurons give 0.694878 ± 0.052152. `auc-splits.csv` checks all split AUCs with maximum absolute error below 10⁻¹⁰. In `auc.pdf` each circle is a split and diamonds mark means.

**Extra check.** Curves have different numbers of points. Averaging the repeated `split_AUC` values across rows would implicitly weight denser curves more heavily. Splits may reuse donors, so their spread cannot directly provide a confidence interval. This checks published coordinates and summaries without training models or assessing clinical diagnostic utility.

## Case 3 · Compare annotation across 13 atlases

Kim S, Cheong S, Lee S et al. [PANGEA: an integrated cell atlas across diverse biological contexts enables systematic profiling of multicellular responses in human diseases](https://doi.org/10.1038/s41592-026-03295-4). *Nature Methods* 23, 2511–2524. 2026-11-12. [GitHub](https://github.com/srkim727/pangeapy) · [Zenodo](https://doi.org/10.5281/zenodo.14607972) · [XLSX](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03295-4/MediaObjects/41592_2026_3295_MOESM7_ESM.xlsx) · [R](case3.R)

**Intuition.** When sorting cards, accuracy scores each label. Adjusted Rand index (ARI) asks whether pairs of cards belong together and adjusts for chance agreement. Swapping the names of two groups can preserve perfect membership agreement and an ARI of 1.

**Calculation.** Read `Fig. 2d-f`. Require 13 datasets × four configurations × two metrics, exactly 104 rows with one record per combination. Give atlases equal weight. Estimate standard error as sample standard deviation divided by `sqrt(13)`. `scType_Target` denotes the organ-matched reference configuration.

**Published target and observed result.** The paper reports PANGEA leading on both mean scores. Below are recalculated `benchmark.csv` values. Precise values serve as regression checks for the pinned input. Segments in `benchmark.pdf` show one standard error on each side of the mean.

| Method | Accuracy ± SE | ARI ± SE |
|---|---:|---:|
| PANGEA | 0.9381 ± 0.0189 | 0.6341 ± 0.0813 |
| SingleR | 0.8148 ± 0.0380 | 0.5260 ± 0.0638 |
| scType | 0.4064 ± 0.0649 | 0.4088 ± 0.0501 |
| scType_Target | 0.5699 ± 0.0742 | 0.4306 ± 0.0556 |

**Extra check.** `paired-differences.csv` pairs scores within datasets. PANGEA exceeds SingleR accuracy in all 13, while ARI is higher in ten and lower in three. An average advantage cannot guarantee superiority in every tissue. Only the aggregation of published metrics is reproduced. Per-cell labels, retraining and generalization to new tissues remain outside this check.

## Dates, ranking and reuse

Dates are the journal articles’ first online publication dates between 2026-10-01 and 2026-12-13. Preprint and issue dates are separate. Rankings use the 2025 JIF year in the [2026 JCR release](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/). The values were cross-checked against public sources without access to subscription JCR.

- *Nature Communications* · Multidisciplinary Sciences · Q1, 8/140 · [JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html) · [Akaturk](https://akaturk.com/journals/19700182758?lang=en)
- *Nature Methods* · Biochemical Research Methods · Q1, 1/85 · [JournalCompass](https://journalcompass.com/en/journals/nature-methods-15487091.html) · [Akaturk](https://akaturk.com/journals/21100778827?lang=en)

Articles 1 and 3 display [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/), and article 2 displays [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Consult individual sources for separate data and code terms. The repository distributes no original supplements, paper figures or third-party source code. Keep downloaded workbooks local, including sheets unused by these analyses.
