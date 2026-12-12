# OpenOmicsLab · Learn omics analysis with R

[简体中文](README.md) · **English** · [Download ZIP](https://github.com/fengzian0116/OpenOmicsLab/archive/refs/heads/main.zip) · [Setup and troubleshooting](docs/setup.en.md) · [Reuse and citation](docs/reuse.en.md)

Start with a table, even if you have never used R. Run a simulation, check the plot and replace the inputs. Each chapter includes runnable scripts, step-by-step explanations, bilingual comments, parameter exercises and examples of mistakes to catch.

**Chapters 1–4** · [Choose a lab](docs/guide.en.md) · [Paired analysis of eight real samples](01-bulk/paired-study.en.md) · [Research and submission worksheet](docs/protocol.en.md) · [26 GitHub sources](docs/sources.en.md)

**Recalculate a published result** · [12 Q4 2026 papers](docs/papers.en.md) · [Run one exercise](papers.R) · [Validation and unresolved differences](docs/validation.en.md) · [Handoff](HANDOFF.en.md)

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
| Separately maintained computational chemistry environment | [05 · Existing computational chemistry tutorials](05-computational-chemistry/README.en.md) | Maintained on another machine. See the [handoff](handoff/05-prompt.en.md) |

## Install and run one chapter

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

## Scope and verification

- The four core examples, optional GO analysis, SMR and FUSION ran on Windows with R 4.4.1 and Bioconductor 3.20. Once dependencies are installed, the core examples work offline. They start with quantified matrices or summary statistics. Raw read processing is outside these lessons.
- Online KEGG, real genome-wide LDSC, FOCUS and the FINEMAP executable are documented but have not been tested end to end. Part 4 runs stage two of Genomic SEM on simulated covariance inputs. Example effects and rankings are teaching results only.
- Original code and accompanying documentation use the [MIT license](LICENSE). External tools, databases and model weights retain their own terms and are excluded from the distribution. See [reuse and citation](docs/reuse.en.md).
