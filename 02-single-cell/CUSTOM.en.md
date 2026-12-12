# Analyze your own single-cell 10X counts

[中文](CUSTOM.md) · [Back to the simulation](README.en.md)

[The functions](analyze.R) cover standard human whole-cell 10X gene counts from one capture and library per independent donor. Mapping works on its own. Differential testing is limited to two independent unpaired groups with reviewed cell labels and no additional batch or other confounding. Multiplexed, paired, batch-imbalanced, nuclear and spatial data require separate designs.

## 1 · Prepare a manifest

Create local `data/samples.csv` in the repository root. These four rows illustrate minimum replication. Two donors per group give limited information about variability. Plan adequate sample size for the expected effects and variance. Use pseudonymous IDs. Each directory holds the 10X matrix, barcodes and features in identical gene order. Use cell-called filtered raw UMI matrices after reviewing ambient RNA.

```csv
capture,donor,condition,path
L1,D01,control,data/D01/filtered_feature_bc_matrix
L2,D02,control,data/D02/filtered_feature_bc_matrix
L3,D03,case,data/D03/filtered_feature_bc_matrix
L4,D04,case,data/D04/filtered_feature_bc_matrix
```

## 2 · Inspect the initial screen

Run from R at the repository root. Skip installation when dependencies are present. Choose a new output directory for each rerun.

```r
source("lab.R")
lab("install", 2)
source("02-single-cell/analyze.R", encoding = "UTF-8")
sheet <- "data/samples.csv"
map_captures(sheet, "results/02-screen", qc_only = TRUE)
```

Open `results/02-screen/screen.pdf`, one page per library. Compare detected genes, total UMIs and mitochondrial percentages with `screen.csv`. Thresholds below are examples. `mt_pattern` matches symbols starting with `MT-` by default. Review gene identifiers if none match. The script does not estimate or remove ambient RNA. Inspect empty droplets and contamination across groups separately.

## 3 · Obtain maps, markers and retained barcodes

```r
out <- "results/02-custom"
map_captures(sheet, out, min_umi = 500, min_genes = 200, max_mt = 15,
             mt_pattern = "^MT-", dbr = NULL, pcs = 15, resolution = 0.4)
q <- read.csv(file.path(out, "qc.csv"))
with(q, table(capture, doublet_class))
head(read.csv(file.path(out, "markers.csv")))
```

`dbr = NULL` uses scDblFinder estimation. Supply a fraction only with a credible expected doublet rate. Leave `dbr_sd` at its default. The fixed rate in the test is specific to known synthetic data. The teaching function stops below 100 initially passing cells per capture to avoid automated doublet calls in very small libraries. This threshold cannot guarantee reliability. If a whole library fails, investigate loading, cell numbers, contamination and QC distributions before continuing.

Inspect the three pages of `umap.pdf` for clusters, donor patterns and condition effects alongside `embedding.csv`. Vary `pcs` and `resolution` to assess stability. `markers.csv` ranks up to 30 genes per cluster by mean log-expression difference. Review identities using independent references and established markers. Preserve uncertain labels. `cells.rds` stores the Seurat object with retained raw counts.

## 4 · Compare donors only with independently reviewed labels

Copy `labels-template.csv` to `data/reviewed.csv`. Keep every `cell` unchanged and fill `label` for each barcode. You can join independent reference annotations by barcode. Barcodes include the capture prefix, for example `L1:AAAC-1`. Use `unknown` where uncertain. Avoid defining a class by condition or by expression of a gene you will test. Replace `ClassA` with your actual label.

```r
de <- compare_donors(out, "data/reviewed.csv", target = "ClassA",
                     reference = "control", test = "case", min_cells = 20)
head(de)
```

Each donor must contribute enough target cells, at least 20 by default. `contrast/design.csv` records donors and cell numbers, `counts.csv` holds raw donor sums, and `de.csv` reports edgeR quasi-likelihood results. Positive `logFC` indicates higher expression in test than reference. `FDR` covers the genes tested in this contrast. Inspect individual donor influence. Use a fresh `destination` for another contrast and define the multiple-testing family in advance. Keep private input and results in protected local storage.

[The integration test](check-import.R) exercises eight simulated libraries and rejects blank annotations. It regenerates the simulation lesson’s input files.

```r
source("02-single-cell/check-import.R", encoding = "UTF-8")
```
