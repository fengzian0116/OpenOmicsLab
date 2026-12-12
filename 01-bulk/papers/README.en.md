# Recalculating results from three Q4 2026 papers

[中文](README.md) · [Chapter 01](../README.en.md) · [Method guide](../method-guide.en.md) · [Sources and hashes](sources.csv)

**Pick a question first.** Case 1 counts genes and modules carefully. Case 2 pools published protein probe correlations across studies and identifies a discrepancy between text and tables. Case 3 redoes multiple-testing correction across three assay types to show how changing the testing family changes results for the same input P values.

The short exercises start from workbooks. Choose one study to explore figure by figure. Each guide lists inputs, coverage, reading exercises and unresolved questions. Participant access, instrument files and some intermediate matrices still limit full reproduction.

| Study | After `source("papers.R", encoding="UTF-8")` at the root, choose one call | Work performed |
|---|---|---|
| [Li · Figures 1–8](li.en.md) | `paper(1, 1, figures=TRUE, install=TRUE)` | Recalculate 97 differential comparisons, change comparators for 1,263 diversity scores and check 28 validation panels |
| [Barente · Figures 1–6](barente.en.md) | `paper(1, 2, figures=TRUE, install=TRUE)` | Rebuild 4,438 GO tests from annotations and compare two selection strategies |
| [Lou · Figures 1–4](lou.en.md) | `paper(1, 3, figures=TRUE, install=TRUE)` | Recover differential results and validation metrics and audit inconsistent cutoffs |
| [Lou · Refit from matrices](lou.en.md) | `paper(1, 3, refit=TRUE, install=TRUE)` | Refit three DESeq2 contrasts, protein and metabolite models, consensus clustering and fixed-panel validation |

Li has a separate academic non-commercial atlas extension. Lou uses published clinical sample matrices. Review the [data boundaries](lou.en.md) first. Keep downloads in a secure local directory.

## Run first

Open the repository root. Install two CRAN packages in R if needed. No other chapter is required.

```r
install.packages(c("readxl", "digest"), repos = "https://cloud.r-project.org")
```

Run these terminal commands individually. For one case, choose its line.

```sh
Rscript --vanilla 01-bulk/papers/case1.R
Rscript --vanilla 01-bulk/papers/case2.R
Rscript --vanilla 01-bulk/papers/case3.R
```

Alternatively use this R console block. Change 1 to 2 or 3 for the other cases.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
i <- 1
source(sprintf("01-bulk/papers/case%d.R", i), encoding = "UTF-8")
folder <- sprintf("results/01-papers/case%d", i)
read.csv(file.path(folder, "checks.csv"))
```

- First runs fetch seven workbooks totaling about 13.3 MB from the [PMC open data archive](https://pmc.ncbi.nlm.nih.gov/tools/cloud/). One case fetches only its files. The [shared helper](common.R) checks a SHA-256 fingerprint for every file. A verified cache permits offline reruns. Keep verification enabled.
- In folders such as `results/01-papers/case1/`, read `checks.csv` for expected, observed, tolerance and match. Counts must agree exactly. Rounded article values allow half a unit of the last printed decimal. A primary discrepancy stops execution. **Two secondary counts in Case 2 disagree with the published text** as detailed below.
- `sources.csv` records DOI, versioned download links and fingerprints. `session.txt` captures the software environment. Tested on Windows, R 4.4.1, readxl 1.4.5 and digest 0.6.39. Reruns replace matching outputs. If downloads fail, fetch the original attachments from the article’s PMC supplement section. Put them in `results/01-papers/cache/` with the [manifest](sources.csv) filenames. If hashes differ, retain the newer files separately and investigate the version change.
- All three studies appeared in *Nature Communications*, ISSN 2041-1723. [JournalCompass, June 2026 release](https://journalcompass.com/en/journals/nature-communications-20411723.html) and [Akaturk’s 2025 record](https://akaturk.com/journals/19700182758?lang=en) report **2025 JCR Q1, Multidisciplinary Sciences, 8/140**. These are public transcriptions of JCR data. Direct verification in the Clarivate subscription service was unavailable. Journal rank cannot guarantee a finding. Dates below use first online journal publication, between 2026-10-01 and 2026-12-13.

## 1 · Why can’t we add the gene lists across columns?

[Script](case1.R) · Li et al., [Whole blood transcriptomics atlas across human diseases](https://doi.org/10.1038/s41467-026-78440-w), 17, 11547. First online **2026-10-12**. [PubMed](https://pubmed.ncbi.nlm.nih.gov/43003845/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78440-w) · [PMC full text and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13748637/)

**Picture a library.** One book may appear on several course reading lists. Inventory counts unique books, while counting course assignments preserves repeated links. Disease associations and distinct genes likewise use different denominators.

1. Open `results` and `criteria` in Supplementary Data 2. The authors define specificity using mean expression by disease. Disease enrichment compares one condition with the others, group enrichment covers at most five conditions, and enhancement compares a condition with the overall mean. Consult the criteria sheet for thresholds and detection rules. This audit starts with assigned categories.
2. Check unique genes, fractions detected against numbers of conditions out of 98 and maximum average expression below 1 for undetected rows. Split disease lists at semicolons and compare their lengths with `n_enriched`. See `category-counts.csv` and `leading-conditions.csv`.
3. Count numbered WGCNA modules in Supplementary Data 3, excluding five unassigned rows. In Supplementary Data 4 restrict joint-network nodes to RNA before comparing with RNA clusters. Use the indices in the Results accompanying Figs. 4 and 5 to examine the overlap discussed in Fig. 6a.

| Article target | Paper | Recalculated |
| --- | ---: | ---: |
| Distinct enhanced, enriched or group-enriched genes | 4,266 | 3,526 + 623 + 117 = 4,266 |
| WGCNA co-expression clusters | 21 | 21 |

Leukemia ranks first for enriched and enhanced genes, with 395 and 987 respectively. **Try it**　Open `overlap.csv`. T-cell RNA cluster 5 has 1,379 members. Joint module 6 has 144 RNA members. They share 120. Relative to module RNA, overlap is 83.3%. Relative to the union, the Jaccard index is just 8.6%. Both descriptions use the same intersection. For B-cell cluster 16 and joint module 10, 16 of 16 RNA members overlap. Related input data underlie the two networks, so overlap cannot establish independent validation or causal regulation.

## 2 · Do two platforms rank samples similarly for a given protein?

[Script](case2.R) · Barente et al., [Systematic comparison of affinity plasma proteomic technologies across multiple cohorts reveals generalizability of proteomic prediction](https://doi.org/10.1038/s41467-026-78443-7), 17, 12066. First online **2026-10-08**. [PubMed](https://pubmed.ncbi.nlm.nih.gov/43099010/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78443-7) · [PMC full text and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13812479/)

**Imagine two judges.** One consistently awards higher scores yet both may rank competitors identically. Spearman correlation ρ describes rank association. Even with a high ρ, instruments can give quite different absolute values.

1. Supplementary Data 1 holds 33,637 probe-pair correlations across study comparisons. The pair of Olink ID and SomaSeq ID identifies 3,311 unique pairs. One cohort may supply multiple platform comparisons. There are 14 comparisons in 11 cohorts. For Fig. 1A coverage, count each pair–comparison combination once.
2. Calculate the median and sample standard deviation (SD) of each pair’s correlations. Compare every result with Supplementary Data 3. To reproduce this table retain all supplied rows. As a sensitivity check, first collapse repeated combinations to their median and recompute threshold counts in `cutoffs.csv`. Medians describe typical performance and SD quantifies variability. The summary here is unweighted by cohort sample size.
3. Independently subtract prenormalization ρ from normalized ρ in Supplementary Data 2. Check each difference, then take within-study medians in `normalization.csv`. These describe only the five comparisons provided.

| Target | Paper | Recalculated |
| --- | ---: | ---: |
| Pairs in at least 12 distinct comparisons | 1,654 | 1,654 |
| Median of pair-level median correlations | 0.27 | 0.270064 |
| Pairs with median ρ strictly above 0.3, 0.4 and 0.6 | 1,588, 1,394, 945 | 1,588, 1,394, 945 |
| Pairs in at least five cohorts and their median SD | 2,703 and 0.11 | 2,703 and 0.112079 |
| Minimum and maximum study median shifts after normalization | −0.0627, −0.0338 | −0.062732, −0.033779 |

**Two secondary counts did not reproduce.** For pairs in at least five cohorts with median ρ above 0.6, the text reports 431 and 757 pairs with SD below 0.1 and 0.2 respectively. Recalculating from Supplementary Data 1 and matching the numerical columns of Supplementary Data 3 yields **449 and 773**. These groups are nested. Do not add them. The files do not establish why the counts disagree. A primary `PASS` only covers the items in `checks.csv`. Running `Rscript --vanilla 01-bulk/papers/case2.R --strict` raises an explicit error with a nonzero exit status for the discrepancy.

**Try it**　From `agreement.pdf`, how many pairs are lost going from 0.3 to 0.6? The answer is 643. Probe-level summaries cannot rebuild individual prediction models or establish which platform is more accurate.

## 3 · How were the three feature lists constructed?

[Script](case3.R) · Lou et al., [Multi-omics profiling uncovers diagnostic biomarker panel, progression-associated subtypes, and prognostic signature in pediatric mitochondrial disease](https://doi.org/10.1038/s41467-026-78387-y), 17, 11476. First online **2026-10-09**. [PubMed](https://pubmed.ncbi.nlm.nih.gov/42988808/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78387-y) · [PMC full text and supplements](https://pmc.ncbi.nlm.nih.gov/articles/PMC13740305/)

**Imagine three exams with different class sizes.** The same score may have different ranks depending on who took the exam. Similarly, BH adjustment depends on both P value rank and the number of tests corrected together. Avoid choosing only the most appealing tests before adjustment.

1. Read three feature-level sheets from Supplementary Data 5 for the discovery comparison of disease versus controls. Define each testing family by rows with published adjusted values and recalculate BH from raw P values separately within each assay. Maximum absolute disagreement is below 10⁻¹⁰. This checks adjustment arithmetic without recovering the original RNA filtering decisions.
2. Retain adjusted P < 0.05 and `abs(log2FC) > log2(1.5)`. For decreases this corresponds to a ratio below 1/1.5. For metabolites, additionally require VIP > 1 as specified in Methods. VIP summarizes a feature's contribution to a projection model. We use published scores without refitting that model.
3. Only then check direction labels. The Fig. 1A caption mentions Welch tests, while Methods describes DESeq2, a protein t test and a metabolomics workflow. Summary statistics alone cannot resolve the upstream descriptions.

| Assay | BH eligible / total rows | Passing BH | Higher + lower | Article / recalculated |
| --- | ---: | ---: | ---: | ---: |
| Metabolites | 898 / 898 | 143 | 52 + 9 | 61 / 61 |
| RNA | 19,872 / 45,399 | 1,403 | 49 + 85 | 134 / 134 |
| Proteins | 821 / 821 | 0 | 0 + 0 | 0 / 0 |

**Try it**　Open `thresholds.csv`. A strict twofold cutoff leaves 29 metabolites and 13 RNAs. Keeping 1.5-fold but adjusting across all 45,399 RNA rows changes 134 to 116. This is a counterfactual sensitivity check. Choose the testing family independently of preferred results. The absence of passing proteins does not rule out real protein changes. This exercise cannot validate diagnostic performance, individual predictions or clinical applicability.

## Reuse boundaries

This project independently implements the code and plot designs. It distributes no workbooks, article figures, full texts or author code. Case 1 carries [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) for the article. Cases 2 and 3 carry [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) for the articles. Supplements, third-party material and data may have separate terms. Use locally within applicable permissions and review the relevant terms before sharing, adapting or using commercially. The repository license applies only to the project's original contributions.
