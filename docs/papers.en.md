# Twelve paper exercises · Q4 2026

[中文](papers.md) · [Learning path](guide.en.md) · [Machine-readable index](papers.csv) · [R launcher](../papers.R) · [Study protocol](protocol.en.md)

For a first reading exercise, try **01-3**. One supplementary workbook shows why the same raw P values can yield different numbers of discoveries. To begin with count matrices, use the GEO extension of **03-1**. To learn what could prevent others from reproducing your work, compare the text and tables of **01-2**.

**Looking for chapter 5?** `paper(5)` lists the [three chemistry workshops](../05-computational-chemistry/docs/manuscript.en.md) and [five further studies](../05-computational-chemistry/docs/papers-2026.en.md). These eight papers appeared before Q4. Their classroom demos use synthetic data and are tracked separately.

## Run one study in R

Open R at the project root. Read the linked lesson and review the terms of use first. `install = TRUE` installs the selected exercise's missing packages. The Lou refit uses Bioconductor and CRAN. The first run also downloads inputs from their original sources. Scripts verify SHA-256 on cached files. The repository does not redistribute upstream code or figures.

```r
source("papers.R", encoding = "UTF-8")
paper()                              # List 12 studies without downloading
paper(1, 3, install = TRUE)          # Chapter 1, study 3
# paper(1, 2, figures=TRUE, install=TRUE)
# paper(1, 3, refit=TRUE, install=TRUE)
# paper(2, 1, figures=TRUE, install=TRUE)
# paper(3, 1, geo = TRUE, install = TRUE)  # Optional, about 92.4 MB extra
# paper(4, 2, figures=TRUE, install=TRUE)
# paper(4, 1, genome="chr22", install=TRUE)
```

The final message points to the first plot. `paper(2)` lists just Chapter 2. A terminal alternative is `Rscript --vanilla papers.R 4 3 --install`. There is no default download of all papers. Exercise 03-2 carries EndoRISE restrictions on the purpose of endometriosis research. Read the [specific terms](../03-spatial/papers/haney.en.md).

**Scope**　All twelve have independent scripts, numerical checks and interpretation. Reproducing a figure from released data leaves questions about upstream processing, recruitment, experiments and other figures. Report matches, discrepancies and unavailable inputs separately.

| Lesson | Online | Paper | Starting point → reproducible result |
|---|---|---|---|
| [01-1 Whole-blood networks](../01-bulk/papers/li.en.md) | Oct 12 | [Li et al.](https://doi.org/10.1038/s41467-026-78440-w) | 97 contrasts and 28 validation panels. Two AUC discrepancies are retained |
| [01-2 Protein platforms](../01-bulk/papers/barente.en.md) | Oct 8 | [Barente et al.](https://doi.org/10.1038/s41467-026-78443-7) | 17 workbooks and versioned annotations → 4,438 GO tests and 357 coefficient counts |
| [01-3 Three assays](../01-bulk/papers/lou.en.md) | Oct 9 | [Lou et al.](https://doi.org/10.1038/s41467-026-78387-y) | Real matrices → DESeq2 refits, consensus clustering and a five-seed fixed-panel benchmark |
| [02-1 Atlas completeness](../02-single-cell/papers/miihkinen.en.md) | Oct 8 | [Miihkinen et al.](https://doi.org/10.1038/s41467-026-78221-5) | Figures 1–3 → 20 organs, an independent simulation, 130,918 subsets and 3,629 cluster assignments |
| [02-2 Classification](../02-single-cell/papers/README.en.md) | Nov 9 | [Madduri et al.](https://doi.org/10.1038/s41467-026-77651-5) | ROC coordinates → 120 AUCs in Fig. 2a and group summaries |
| [02-3 Cell annotation](../02-single-cell/papers/README.en.md) | Nov 12 | [Kim et al.](https://doi.org/10.1038/s41592-026-03295-4) | 13 atlases and four methods → mean accuracy and ARI, standard errors and paired comparisons |
| [03-1 Spatial bone structure](../03-spatial/papers/lin.en.md) | Oct 2 | [Lin et al.](https://doi.org/10.1038/s41467-026-77518-9) | 15 sheets plus five 10x matrices → QC for 29,290 sites, marker maps and composition sensitivity |
| [03-2 Endometriosis regions](../03-spatial/papers/haney.en.md) | Oct 9 | [Haney et al.](https://doi.org/10.1038/s41467-026-78453-5) | Four sheets → Figs. 2j, 4h, 5g and 5h and one caption discrepancy. Eligible research only |
| [03-3 Spatial benchmark](../03-spatial/papers/zhao.en.md) | Nov 3 | [Zhao et al.](https://doi.org/10.1038/s41467-026-78923-w) | Site labels and 15 workbooks → ARI, AMI, NMI and permutation comparisons |
| [04-1 Multiple ancestries](../04-post-gwas/papers/lyu.en.md) | Nov 4 | [Lyu et al.](https://doi.org/10.1038/s41467-026-79302-1) | 72,895,448 summary records → 147,256 matches, gene selection and supporting evidence |
| [04-2 Height and metabolism](../04-post-gwas/papers/height.en.md) | Nov 22 | [Fragoso-Bargas et al.](https://doi.org/10.1038/s41467-026-79465-x) | Six main figures → compare ages and cohorts, 39 IVW estimates and BH across two proteomic platforms |
| [04-3 SMR checks](../04-post-gwas/papers/francis.en.md) | Dec 3 | [Francis et al.](https://doi.org/10.1038/s41467-026-79691-3) | Rebuild fixed effects at 619 selected loci, 397 credible sets, 160 Wilson intervals and 6,970 SMR estimates |

## Selection and verification

- As of **2026-12-13 in Shanghai**, the inclusion window runs from 2026-10-01 through the review date. Each Crossref `published-online` date was checked against Europe PMC first publication metadata or the publisher's online date. Early online journal articles qualify. Preprints alone, acceptance dates and future issue dates do not. The [index](papers.csv) links to DOI records via their identifiers, publisher pages and verification sources. Early online versions may be revised. Checksums identify the inputs tested here.
- **Q1 depends on the journal, category and metric year.** See [Clarivate's 17 June 2026 JCR release](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/) and the [JIF quartile definition](https://supportcenter.clarivate.com/s/article/Journal-Citation-Reports-Quartile-rankings-and-other-metrics?language=en_US). We cross-checked public listings for the 2025 JIF year without signing in to subscription JCR. Quartiles provide no guarantee of reproducibility, reliability or acceptance.
- Eleven studies come from *Nature Communications*, eISSN 2041-1723, Multidisciplinary Sciences, publicly reported rank 8/140 and Q1 in [JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html), with Q1 also reported by [Akaturk](https://akaturk.com/journals/19700182758?lang=en). Study 02-3 comes from *Nature Methods*, eISSN 1548-7105, Biochemical Research Methods, rank 1/85 and Q1 in [JournalCompass](https://journalcompass.com/en/journals/nature-methods-15487091.html), corroborated as Q1 by [Akaturk](https://akaturk.com/journals/21100778827?lang=en). For formal evaluation check the ISSN, year, category and JIF Quartile in your institution's JCR and record the access date.
- These examples were selected for method coverage and available inputs. They concentrate on two journals and include studies with experimental components. They cannot estimate acceptance rates for purely computational work.

## Submit work someone can check

Record the input version, independent unit, rule, paper value, recomputed value, explanation or unresolved difference, and limits of inference. Redraw one plot and perform a sensitivity analysis specified in advance. Retain steps that could not be rerun. For new research, choose a falsifiable question, complete the [protocol](protocol.en.md) and arrange external validation separately.
