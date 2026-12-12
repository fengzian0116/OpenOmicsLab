# Classic Visium · From one outs directory to spatial maps

[中文](visium.md) · [Chapter 3](README.en.md) · [Analysis function](visium.R) · [Synthetic input](test-visium.R)

## 1 · Verify your environment

Install the chapter 3 dependencies from the repository root. Run the following in the R console. This extension also uses Seurat and its Matrix dependency for sparse operations.

```r
if (!requireNamespace("Seurat", quietly = TRUE)) install.packages("Seurat")
source("03-spatial/test-visium.R", encoding = "UTF-8")
```

The script creates a miniature input and an output directory ending in `-demo` under `results/03-visium/`. The reference run reads 119 barcodes. One zero-count spot and one off-tissue spot are excluded, leaving 117. Signal1 has Moran’s I near .736 with a one-sided P of .005 from 199 permutations. A second requested gene is intentionally absent. Tests cover shuffled coordinates, an extra position, invalid array parity and a disconnected spot. This validates the format and software on simulated input only.

## 2 · Analyze your own section

Run one classic Visium section at a time. Put `matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz` under `outs/filtered_feature_bc_matrix/` and a headered `tissue_positions.csv` under `outs/spatial/`. See the [10x coordinate specification](https://www.10xgenomics.com/support/software/space-ranger/2.1/analysis/spatial-outputs). HD, legacy headerless tables, H5 alone and image overlays are outside this adapter.

```r
source("03-spatial/visium.R", encoding = "UTF-8")
res <- run_visium(outs = "data/section1/outs", section = "section1",
                  min_umi = 300, min_genes = 80, n_features = 300,
                  n_pc = 8, k = 4, genes = NULL, permutations = 999)
head(res$spots)
res$moran
```

Change `outs` to your path and give `section` a unique label containing only letters A–Z or a–z, digits, underscores and hyphens. Choose a new label on each run to preserve previous outputs. A failed QC check may already have written `qc.csv`. Open `results/03-visium/<section>/`.

## 3 · Tune using the outputs

1. Open `qc.csv` and `maps.pdf`. The importer matches positions by count matrix barcode. Page one shows depth. Page two marks spots in tissue meeting both thresholds. `min_umi` sets the minimum total count and `min_genes` the minimum detected gene count. Adapt them to depth and morphology and check whether exclusions disproportionately remove a tissue region. Only spots present in the filtered matrix can be reviewed.
2. Inspect `pca-genes.csv`. Normalize per spot to 10,000, apply natural log1p and rank by variance. Only the top `n_features` genes enter the dense PCA matrix. `n_pc` retains at least two principal components. `k` sets the expression cluster count, from 2 to 12. Page three maps clusters in full-resolution pixels, y pointing down. Try a different k and compare boundaries. Clustering uses expression alone. Cell type assignment requires separate evidence.
3. Inspect page four and `neighbors.csv`. Horizontal neighbors differ by two array columns. Adjacent-row neighbors differ by one column. Connect only retained spots, recording both directions and at most six neighbors per spot. Check the pixel map for long edges crossing holes. `domains.csv` stores PCs, clusters, degree and Moran inclusion. `filtered.rds` stores raw and normalized assays.
4. `genes = NULL` shows the highest variance gene for exploration. Prespecify a small panel before testing, for example `genes = c("Signal1", "Signal2")` on the fixture. Look up actual names with `rownames(readRDS(file.path(res$directory, "filtered.rds")))`. `moran.csv` flags missing or constant genes and largest components with fewer than ten spots. `settings.csv` and `session.txt` record parameters and environment.

**Inference limits**. Compute global Moran’s I only on the largest connected component with symmetric binary weights. Hold edges fixed and shuffle spot expression for a one-sided test of positive spatial association. P is (1 + number of permutations at least as large as observed)/(1 + permutations). `permutations` accepts 99–99,999, with minimum possible P of .001 at the default. BH adjusts across the requested panel. Depth, composition or technical gradients can undermine spot exchangeability and invalidate the permutation interpretation. Inspect `in_moran` for omitted tissue islands. A single section cannot support between-donor comparisons.
