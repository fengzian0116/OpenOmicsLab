# 02 · Single-cell RNA sequencing, from barcodes to donors

[中文](README.md) · [Home](../README.en.md) · [Next, spatial transcriptomics](../03-spatial/README.en.md)

New to single-cell analysis? Start with the [method guide](method-guide.en.md) for everyday analogies, calculations and interpretation pitfalls.

[Three Q4 2026 paper exercises](papers/README.en.md) · Recalculate cluster stability, ROC areas and cell annotation scores from public data.

[Atlas completeness](papers/miihkinen.en.md) · Why can high agreement coexist with missing rare clusters?

[Advanced experiment · 1,200 cells from 8 or 40 donors?](advanced.en.md) Use base R to explore false positives from pseudoreplication.

Already have one 10X library per donor? Go to [your own data, from import to differential expression](CUSTOM.en.md). The simulated lesson below requires no external files.

**Within one cell class, which genes differ between groups of donors?** First assess, group and annotate individual cells. Then aggregate each donor’s cells of the same class for comparison. Start with a genes × cells count matrix. A UMI is a tag used to distinguish individual molecules. FASTQ inputs require upstream quantification matched to the platform, chemistry, species and reference genome.

## First run

Open R in the repository root. The install step needs internet access. Skip it if the [dependencies](packages.csv) are installed. Running the example replaces identically named teaching files in `results/02-single-cell/`.

```r
source("lab.R")
lab("install", 2)
lab("run", 2)
```

A terminal alternative is `Rscript --vanilla 02-single-cell/run.R`. To inspect objects between steps, start a fresh R session and run the following in order. Each script uses objects from earlier steps.

```r
source("02-single-cell/01-input.R", encoding = "UTF-8")
dim(raw)
with(unique(meta[c("donor", "capture", "condition")]), table(capture, condition))
source("02-single-cell/02-qc.R", encoding = "UTF-8")
print(limits)
table(qc$doublet_class, read.csv(file.path(out, "answer-key.csv"))$mixed)
source("02-single-cell/03-map.R", encoding = "UTF-8")
print(votes)
with(info, table(seurat_clusters, condition))
source("02-single-cell/04-pseudobulk.R", encoding = "UTF-8")
head(de, 10)
```

## 1 · Read the files and audit the design

[The input script](01-input.R) generates 800 invented genes, 1,200 barcodes and eight simulated donors. Each donor contributes 150 barcodes. Each group has four donors. Both pooled captures C1 and C2 include two case and two control donors. `counts.rds` preserves the sparse matrix. `cells.csv` has one row per barcode, a unique `cell`, an independent `donor`, a group `condition` and the shared technical `capture`.

The script deliberately shuffles metadata. `setequal` checks membership, `match` recovers the column order and `identical` verifies the result. Missing rows, duplicates or noninteger counts stop the script. Use `answer-key.csv` only to evaluate results after the analysis.

## 2 · Inspect distributions before choosing filters

Review [the QC script](02-qc.R) alongside `qc.pdf`. Each row shows one capture. Red lines come from `thresholds.csv`. Check whether a threshold cuts through the main peak and whether filtering disproportionately removes one group.

| Metric | Demo rule | What to review on new data |
|---|---|---|
| `umi`, `detected` | For total molecules and detected genes, back-transform the median minus 3 MADs on the `log1p` scale | Could small cells explain the low tail? Are there multiple modes? |
| `mt` | Flag mitochondrial percentages above the capture median plus 4 MADs | Check species and feature IDs. Nuclei and whole cells need separate review |
| `tracer` | Flag over 5% synthetic `Soup` counts | This tracer and cutoff exist only in the simulation. Inspect empty droplets, implausible expression across groups and sensitivity to ambient correction on real data |
| `doublet_class` | After core QC, scDblFinder applies a weighted neighborhood score within captures | `dbr = 0.04` is the planted rate. Calibrate to loading information and inspect high UMI counts and conflicting markers |

MAD measures spread around the median. `qc.csv` preserves every flag. Flags overlap, so adding the rejected columns in `qc-by-donor.csv` would double-count some cells. In one local run 1,041 barcodes passed. Of 80 doublet calls, 48 were planted mixtures and 32 were false positives. `not_tested` denotes a failed initial screen. This check illustrates why threshold sensitivity matters.

## 3 · From a low-dimensional map to interpretable labels

[The map script](03-map.R) rescales each cell to 10,000 counts and applies natural `log1p`. It pools the top 180 variable features from each capture, removes QC markers and scales the remaining features. `pca.csv` lists the standard deviation of each principal component. Change `pcs` from `1:10` to `1:6` and check stability.

The neighbor graph uses PCs. `k.param = 20` sets the neighborhood size and `resolution = 0.3` controls clustering granularity. `map.pdf` colors the same UMAP coordinates by cluster, label, capture and condition. Inspect capture mixing within cell classes. If technical batch dominates, keep an unintegrated baseline and compare against the Seurat integration workflow linked below. Check that expected biological differences survive. Complete confounding prevents separation of batch and condition effects.

`markers.csv` describes cluster-specific mean log-expression differences and detection frequencies. `labels.csv` compares three synthetic marker panels per cluster and leaves a cluster `unknown` if the two best scores differ by less than 0.5. The gap is uncalibrated. Four clusters mapped to three labels here. Two A clusters split by condition. Two islands alone cannot establish two cell types. Cross-check multiple positive and negative markers, donor representation and a matched independent reference.

## 4 · Test at donor level

[The differential script](04-pseudobulk.R) selects `target = "A"` and sums raw UMIs by donor in that class. Count the independent observations in `design.csv`. There are eight. The demo stops for review below 15 target cells per donor. Never encode an absent class as an all-zero library. `composition.csv` lists class counts. Changes in class proportions require separate donor-level composition analysis.

`pseudobulk.csv` enters edgeR. Filter low expression with the design, normalize library composition with TMM, estimate dispersion and perform a quasi-likelihood F test. The design `~ capture + condition` compares case against control while accounting for capture. In `case-vs-control.csv`, positive `logFC` means higher expression in cases on a log2 scale. `FDR` applies BH adjustment over tested genes. Check `donors.pdf` for a single influential donor driving `Shift1`. The eight planted `Shift` genes ranked first locally, with `Shift1` logFC about 3.65. Values and clusters may vary by software version.

## 5 · Import your own 10X files

[The optional reader](import-10x.R) assumes one donor per capture. Save a local `data/samples.csv` in the following format. Point each path at a folder with a matrix, feature table and barcodes. These two rows only demonstrate import.

```csv
capture,donor,condition,path
C1,D01,control,data/library1/filtered_feature_bc_matrix
C2,D02,case,data/library2/filtered_feature_bc_matrix
```

```r
source("02-single-cell/import-10x.R", encoding = "UTF-8")
z <- read_captures("data/samples.csv")
dim(z$raw)
head(z$meta)
```

In a local copy, replace the synthetic inputs with `z$raw` and `z$meta` and use a separate output directory. Redefine mitochondrial features and marker panels, remove the synthetic `tracer` logic, assess ambient RNA separately and replace `Shift1` in the plot. For multiplexed captures, first join demultiplexing assignments by barcode. With one capture per donor the demo design `~ capture + condition` is confounded. Consider `~ condition` with sufficient independent replication and no other confounding. For paired observations aggregate by donor and condition, then consider `~ donor + condition` after checking rank. Keep raw data and identifying information off GitHub.

**Exercise** Change the target to B and rerun the differential step in a separate directory. If low-expression filtering removes `Shift1`, plot a retained gene. The eight Shift genes should no longer rise together because only A carried the planted signal. Prespecify the multiple-testing family when testing multiple cell classes.

## Software and method references

[Seurat · Read10X](https://satijalab.org/seurat/reference/read10x) · [Clustering](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html) · [Integration](https://satijalab.org/seurat/articles/integration.html) · [Differential expression](https://satijalab.org/seurat/articles/de_vignette.html) · [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html) · [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
