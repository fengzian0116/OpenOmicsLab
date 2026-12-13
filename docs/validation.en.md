# Chapters 1–4 · What was run and what remains unresolved

[中文](validation.md) · [Learning path](guide.en.md) · [Paper checklist](papers.en.md) · [GitHub Actions](https://github.com/fengzian0116/OpenOmicsLab/actions/workflows/check.yml)

For chapter 5 see the [CPU and integration record](../05-computational-chemistry/docs/validation.md). The separate [chemistry job](../.github/workflows/check.yml) checks both languages and the Word editions, creates a dedicated Python environment, runs the three labs from R and executes the offline tests.

## Scope

Local review on 2026-12-13 used 64-bit Windows, R 4.4.1 and Bioconductor 3.20. Run from the project root with UTF-8 and separate `Rscript --vanilla` processes. In PowerShell, set `$R = "D:\R\R-4.4.1\bin\Rscript.exe"` and run `& $R --vanilla tests/smoke.R`. Commands below assume `Rscript` on PATH. See [core setup](setup.en.md), [the paired study](../01-bulk/paired-study.en.md) and [paper exercises](papers.en.md) for package installation.

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla tests/paper-index.R
Rscript --vanilla lab.R run all
Rscript --vanilla lab.R advanced all
Rscript --vanilla gallery.R
Rscript --vanilla 01-bulk/paired-study.R
Rscript --vanilla tests/reproduce.R --geo
Rscript --vanilla tests/figures.R 01-1 01-2 01-3
Rscript --vanilla tests/figures.R 02-1
Rscript --vanilla papers.R 1 3 --refit
# Rscript --vanilla papers.R 1 1 --academic-atlas
Rscript --vanilla tests/figures.R 04-1 04-2 04-3
Rscript --vanilla papers.R 4 1 --chr22
# Rscript --vanilla papers.R 4 1 --autosomes  (~2.16 GB)
```

| Check | Local result | Limits |
|---|---|---|
| `tests/smoke.R` and `tests/paper-index.R` | Parse R files, R fences and local file links, check the first plot, simulated locus and 12 distinct DOI entries | Parsing alone cannot establish that all blocks run in isolation. Publication and quartile records require separate checks |
| `lab.R run all` | All four core simulations reached chapter tests and `gallery.R` redrew the preview | Supplied inputs only. Raw sequence processing, external tools and online services have separate requirements |
| `lab.R advanced all` | Four advanced scripts passed their built-in checks | The constructed counterexamples do not estimate real-world frequencies |
| `01-bulk/paired-study.R` | Read real counts from airway and fit paired, unpaired and leave-one-donor-out models | Reanalysis of eight samples from four donors |
| `tests/reproduce.R` | Ran all twelve case scripts and one GEO extension, checking exit status, output graphics and case-specific numbers | Thirteen executions include two levels of one study. They cover **twelve studies with targeted analyses**. Complete reproduction of every paper remains unverified |
| [Chapter 1 figure labs](../01-bulk/papers/README.en.md) | 19, 22 and 22 checks plus 6 portal and 14 refit checks | Li uses released scores. Barente reconstructs GO tests from archived annotations. Lou refits real matrices with a fixed feature panel |
| [Chapter 2 atlas lab](../02-single-cell/papers/miihkinen.en.md) | 20 checks passed starting with an empty input cache. Additional packages include `pdftools 3.6.0`, `clue 0.3-66`, `fossil 0.4.0` and `MASS 7.3-65` | Separate PDF readings, replacement metadata, a new simulation and reanalysis of released connectivity |
| [Chapter 4 figure labs](../04-post-gwas/papers/README.en.md) | Workbooks passed 14, 16 and 17 named checks. The genome extension matched 2,956 chromosome 22 records and 147,256 across all 22 autosomes | Summary statistics only. A matched discrepancy is a regression test of the audit, not agreement with the paper |

The paper integration checks need internet access or verified cached inputs. The default excludes 03-2. Include it with `--endometriosis` only for uses meeting the [EndoRISE terms](../03-spatial/papers/haney.en.md). `--geo` adds the bone matrix analysis. See `results/reproduction/runs.csv`. Source attachments, detailed outputs and controlled records stay outside version control.

See the [core version inventory](tested-packages.csv). Additional local versions were `airway 1.26.0`, `digest 0.6.39`, `readxl 1.4.5`, `arrow 22.0.0`, `Matrix 1.7.4`, `data.table 1.17.8` and `hdf5r 1.3.12`. The L-STAR label checks also used `mclust 6.1.2` and `aricode 1.0.3`. This is a record of direct dependencies. A full environment lock and installation of every dependency into an empty library have not been verified. Core runs completed with warnings about binaries built under R 4.4.3, Seurat's UMAP backend and name collisions during GenomicSEM imports.

The [Li atlas](../01-bulk/papers/li.en.md) extension is for permitted academic non-commercial use. The [Lou refit](../01-bulk/papers/lou.en.md) uses published sample matrices and must run in a protected local directory. Additional versions include `DBI 1.3.0`, `RSQLite 2.4.5`, `mixtools 2.0.0.1`, `DESeq2 1.46.0`, `edgeR 4.4.2`, `cluster 2.1.8.1` and `ranger 0.18.0`.

## Preserved differences

- [01-1](../01-bulk/papers/li.en.md) yields 26 matching AUCs across 28 panels. Two discrepancies fall within tie-breaking bounds. [01-3](../01-bulk/papers/lou.en.md) recovers AUC 0.962 from published scores, while five refits yield 0.913–0.936.
- [01-2](../01-bulk/papers/barente.en.md) yields 449 and 773 at two SD cutoffs, against 431 and 757 in the text. `Rscript --vanilla 01-bulk/papers/case2.R --strict` should fail after writing the comparison.
- [02-1](../02-single-cell/papers/miihkinen.en.md) finds 168 labels in the selected v5 metadata versus 137 reported types. For 3,000 cells the median CA is 0.966450 among matches and 0.902020 with unmatched references assigned zero.
- In [03-2](../03-spatial/papers/haney.en.md), Fig. 5g's 0.00119 disagrees with about 0.0119 in the public notebook and recalculation. Handling of repeated images also matters.
- In [03-3](../03-spatial/papers/zhao.en.md), mean historical costs and runtimes differ slightly from the approximate text. Alternative MI normalizations explain changes in method rankings.
- In [04-2 and 04-3](../04-post-gwas/papers/README.en.md), one pair of weighted median estimates reports different instrument counts. Matching by symbol or Ensembl ID yields 51 or 57 overlapping genes. Retain the discrepancy pending a versioned mapping.

## Hosted checks and next steps

[Continuous integration](../.github/workflows/check.yml) runs the base checks, index and first three advanced simulations on Linux R 4.4.1. It skips network downloads of paper inputs. Next, prioritize accessible sample- or variant-level sources and document provenance, terms, missing files and tolerances by figure. Controlled cohorts, missing intermediates and paid models require resources beyond the scripts.
