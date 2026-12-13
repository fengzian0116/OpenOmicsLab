# OpenOmicsLab · Learn omics analysis and computational chemistry

[简体中文](README.md) · **English** · [Download ZIP](https://github.com/fengzian0116/OpenOmicsLab/archive/refs/heads/main.zip) · [Setup and troubleshooting](docs/setup.en.md) · [Reuse and citation](docs/reuse.en.md)

Start with one table or plot. Chapters 1–4 use R to read data, fit models and check published results. Chapter 5 runs CPU experiments in a separate Python environment, with an optional R entry point. Try an example, interpret the output and change one parameter.

**Chapters 1–4** · [Choose a lab](docs/guide.en.md) · [Paired analysis of eight real samples](01-bulk/paired-study.en.md) · [Research and submission worksheet](docs/protocol.en.md) · [26 GitHub sources](docs/sources.en.md)

**Recalculate a published result** · [12 Q4 2026 papers](docs/papers.en.md) · [Run one exercise](papers.R) · [Validation and unresolved differences](docs/validation.en.md) · [Handoff](HANDOFF.en.md)

**Chapter 5 · Computational chemistry** · [Read a plot without installing](05-computational-chemistry/docs/first.en.md) · [Setup and CPU labs](05-computational-chemistry/README.en.md) · [Illustrated Word editions in English, Chinese and both languages](05-computational-chemistry/docs/README.md) · [3 workshops](05-computational-chemistry/docs/manuscript.en.md) · [5 further studies](05-computational-chemistry/docs/papers-2026.en.md)

## Make your first plot

1. Install [R](https://cran.r-project.org/) and extract the project. Open `OpenOmicsLab.Rproj` in RStudio. In plain R, choose the directory containing `start.R` as your working directory.
2. Paste this line into the **R console**. No additional packages are needed.

```r
source("start.R", encoding = "UTF-8")
```

Compare [the example plot](docs/first-result.png) with `results/start/effects.png`. The 16 simulated samples come from two batches. The adjusted difference for Feature_A is about 1.046 log₂ units, a ratio of about 2.06. In [start.R](start.R), change `shift` from 1.25 to 0 and run it again. Which point moved? Which columns also changed? [Check your answer](docs/setup.en.md#exercise-answer)

## Choose a starting point

| What you have | Tutorial | What to check |
|---|---|---|
| Counts, protein or metabolite intensities | [01 · Bulk and multi-omics](01-bulk/README.en.md) | Import and cleaning, batches, DESeq2 and limma, GO / KEGG / GSEA / GSVA, LASSO, SVM and WGCNA |
| Single-cell UMI matrix or 10X output | [02 · Single-cell RNA](02-single-cell/README.en.md) | QC, doublets, Seurat clustering, UMAP, markers, annotation and differential testing by donor |
| Counts with coordinates or classic Visium output | [03 · Spatial RNA](03-spatial/README.en.md) | Barcode matching, tissue masks, domains, neighborhood graphs, Moran’s I and reference mixtures |
| GWAS or QTL summaries and LD | [04 · Post-GWAS](04-post-gwas/README.en.md) | Allele alignment, MR, two meanings of PWMR, Genomic SEM, SuSiE and colocalization |
| A region to investigate further | [04 extension · External tools](04-post-gwas/external/README.en.md) | Which questions SMR / HEIDI, FUSION, FOCUS and FINEMAP can answer |
| Molecular structures, time series or energy tables | [05 · Computational chemistry](05-computational-chemistry/README.en.md) | What virtual screening ranks, molecular dynamics time steps and quantum chemistry energy curves can tell you |

## Install and run chapters 1–4

Run these lines from the project root in the R console. The second line lists package versions. The third requests missing dependencies and can be skipped if everything is installed. Replace `1` with `2`, `3` or `4` to change chapters.

```r
source("lab.R", encoding = "UTF-8")
lab("check", 1)
lab("install", 1)
lab("run", 1)
```

To run every core example, use `lab("install")` and `lab("run")`, followed by `source("gallery.R")` to reproduce this figure. Reruns overwrite example files under `results/`. Store personal inputs separately in an appropriately protected location.

![Four independent simulations show differential expression, a single-cell embedding, spatial expression domains and variant inclusion probabilities.](docs/gallery.png)

*The panels show separate simulations. Colors are specific to each panel.* [Rebuild the figure](gallery.R) · [Compare versions and results](docs/setup.en.md) · [Contributing](CONTRIBUTING.md)

## Chapter 5 · Start Python from R or use a terminal

Prepare [uv and the dedicated environment](docs/setup.en.md#chemistry). Skip the install line if already set up. Prefer a terminal? Use the [standalone instructions](05-computational-chemistry/README.en.md#first-run). Select chapter `5` explicitly. Existing `all` commands still run the four R chapters.

```r
source("lab.R", encoding = "UTF-8")
lab("install", 5)   # Creates a new environment or checks an existing one
lab("check", 5)     # Wait for READY
out <- lab("run", 5)
head(read.csv(file.path(out, "similarity", "ranking.csv")), 3)
```

Compare the first three rows. Ranks two and three swap when the radius changes. The two highest scores then tie. Check why in the [cross-chapter exercise](docs/guide.en.md#chemistry). Use `lab("advanced", 5)` for the next level. Reruns replace matching lab outputs under `05-computational-chemistry/results/`.

## Scope and verification

- The four core examples, optional GO analysis, SMR and FUSION ran on Windows with R 4.4.1 and Bioconductor 3.20. Once dependencies are installed, the core examples work offline. They start with quantified matrices or summary statistics. Raw read processing is outside these lessons.
- Online KEGG, real genome-wide LDSC, FOCUS and the FINEMAP executable are documented but have not been tested end to end. Part 4 runs stage two of Genomic SEM on simulated covariance inputs. Example effects and rankings are teaching results only.
- Chapter 5 has been tested on the CPU labs, advanced exercises and synthetic workshops. See [what ran](05-computational-chemistry/docs/validation.md). Its eight reading assignments are separate from the 12 Q4 papers in chapters 1–4.
- Original code and accompanying documentation use the [MIT license](LICENSE). External tools, databases and model weights retain their own terms and are excluded from the distribution. See [reuse and citation](docs/reuse.en.md).
