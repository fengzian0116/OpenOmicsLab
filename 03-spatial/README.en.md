# 03 · Spatial transcriptomics, from coordinates to tissue structure

[中文](README.md) · [Home](../README.en.md) · [Previous, single-cell](../02-single-cell/README.en.md)

[Methods through a city map](method-guide.en.md) · [Three paper replications](papers/README.en.md)

[Advanced experiment · How do we compare two groups across 24 sections?](advanced.en.md) Compare graphs and run an exact donor permutation test in base R.

**Do nearby spots have similar expression? Which sources may contribute to one spot?** Combine counts, coordinates and reference profiles on an artificial section. A spot is a spatial sampling unit that may capture multiple cells. This chapter describes one section. Population differences between groups require independent replication.

## Run and check

Start R in the repository root. Skip installation if the [required packages](packages.csv) are available. Only installation needs internet access. Repeated runs replace teaching files with matching names in `results/03-spatial/`.

```r
source("lab.R")
lab("install", 3)
lab("run", 3)
```

Alternatively run `Rscript --vanilla 03-spatial/run.R` in a terminal. Open `maps.pdf`. Look for an oval of high counts at the upper left, off-tissue and low-quality flags at the upper right, simulated Band1 expression below and three expression clusters beside it. To inspect intermediate objects, run each section below in order in a fresh R session.

## 1 · Check spot alignment first

```r
source("03-spatial/01-coordinates.R", encoding = "UTF-8")
dim(spe)
head(SpatialExperiment::spatialCoords(spe))
with(loc, table(in_tissue, pass))
```

[The generation and import script](01-coordinates.R) builds a 20 × 16 square grid and 180 simulated genes. `counts.csv` starts with gene IDs followed by raw counts per spot. `positions.csv` contains `barcode`, `x`, `y` and `in_tissue`. Here x increases to the right and y downward, in grid spacings. These units have no micron calibration.

Positions are deliberately shuffled. Check duplicates, missing records and noninteger counts, match by barcode and use SpatialExperiment to bundle raw counts, metadata and coordinates in `section.rds`. A transposed matrix, swapped axes or wrong image scale can still yield smooth patterns. Check tissue boundaries and at least two recognizable landmarks for orientation, scale and offsets on real sections.

Background counts average about 40. Tissue spots typically have over a thousand counts, with three planted shallow spots. Inspect `qc.csv`. The demo keeps on-tissue spots with at least 300 total counts and 80 detected genes. This leaves 245 of 320 spots. On real sections compare distributions across slides and regions. Investigate whether low signal reflects anatomy, damage or background before excluding naturally sparse regions.

## 2 · Cluster expression, then return to space

```r
source("03-spatial/02-domains.R", encoding = "UTF-8")
table(s$domain)
head(read.csv(file.path(out, "domain-markers.csv")))
```

[The clustering script](02-domains.R) normalizes each spot to 10,000 counts, applies `log1p`, selects the 80 highest-variance genes and runs centered PCA. K-means uses the first five PCs. `centers = 3` reflects the teaching design and `nstart = 30` explores multiple initializations. `domains.csv` holds unordered cluster IDs. `domain-markers.csv` records mean log-expression differences inside versus outside each cluster.

Coordinates stay out of clustering, so use the map to see whether expression groups occupy contiguous areas. Check markers, raw counts and tissue images before naming anatomical regions. Markers selected on the same data that defined clusters are exploratory.

## 3 · Measure local similarity with global Moran’s I

```r
source("03-spatial/03-moran.R", encoding = "UTF-8")
nrow(edges)
print(spatial)
```

[The test script](03-moran.R) links retained spots one grid step up, down, left or right, without bridging holes. `neighbors.csv` contains 898 directed unit-weight edges, two per neighbor pair. Let `z` denote centered expression, `n` the number of spots and `E` the directed edge count.

```text
I = (n / E) × sum_edges(z_i × z_j) / sum_spots(z_i²)
```

Like-signed neighbors contribute positive products. Hold the graph fixed and shuffle one gene’s values among retained spots on the section 999 times. The one-sided `p_positive` equals one plus the number of permuted values at least as large as observed, divided by 1,000. The smallest reportable value is 0.001. `BH` adjusts the eight prespecified genes. In a local run `moran.csv` gave Band1 I ≈ 0.766 and adjusted p ≈ 0.0027. Base1 had I ≈ −0.040 with little evidence of positive association.

This null requires exchangeability across spots. Depth gradients, technical batches and tissue compartments may themselves drive apparent associations. Build graphs separately per section. Avoid cross-section edges or unrestricted pooling. If the question requires adjustment for compartments, prespecify a suitable stratified permutation or spatial model and state the revised null.

## 4 · Compare continuous mixtures with discrete clusters

```r
source("03-spatial/04-mixtures.R", encoding = "UTF-8")
head(proportions)
colMeans(err)
```

[The mixture script](04-mixtures.R) uses three known profiles A, B and C from `reference.csv`. Align gene IDs and check that each profile sums to one, all entries are nonnegative and the matrix has full column rank. Convert each spot’s raw counts to fractions. Fit nonnegative least squares on a linear scale, then normalize coefficients to sum to one. Results can differ from fitting with a sum constraint imposed directly.

Compare `mixtures.pdf` with `maps.pdf`. Two sources often contribute near a cluster boundary. `rna-fractions.csv` estimates fractions of RNA. Differences in cellular RNA content prevent direct conversion to cell counts. Mean absolute errors in `accuracy.csv` were about 0.014–0.016. Generating and fitting with the same reference makes this an idealized illustration. Real data require independent validation of reference choice, missing classes, platform bias and collinearity.

## 5 · Import your own classic Visium files

**[Run QC, clustering, maps and six-neighbor Moran tests from classic Visium inputs](visium.en.md)**. Start with the miniature format test, then change paths and parameters.

[The optional adapter](import-visium.R) needs Seurat. Provide a local `outs/` containing `filtered_feature_bc_matrix/` and a headered `spatial/tissue_positions.csv`. The reader preserves sparse counts and selects matching rows from a potentially longer positions table by barcode.

```r
source("lab.R")
lab("install", 3, optional = TRUE)
source("03-spatial/import-visium.R", encoding = "UTF-8")
v <- read_visium_section("data/section1/outs", "section1")
xy <- SpatialExperiment::spatialCoords(v)
plot(xy[, 1], xy[, 2], asp = 1, ylim = rev(range(xy[, 2])), pch = 16, cex = 0.3,
     xlab = "x (full-resolution pixels)", ylab = "y (full-resolution pixels)")
```

Full-resolution pixel columns give x and rows give y. Apply the appropriate image-specific scale factor for downsampled overlays. Classic Visium has a six-neighbor layout. Construct edges from the array rows and columns, then draw the edges to verify them. Do not pass pixel values directly to `grid_edges()`. Legacy headerless files, HD bins and segmented cells need different adapters. Keep large matrices sparse and limit features entering PCA to avoid dense whole-matrix copies.

**Exercise and troubleshooting** Set `centers` to 4 and rerun steps 2 through 4. Clusters may split. Moran’s I should stay unchanged because its inputs depend only on expression and coordinates. `Constant feature` means the statistic is undefined for a gene without variation. For failed graph checks, inspect coordinate units, holes and isolated spots. Document the handling decision before testing.

## Software and method references

[SpatialExperiment](https://bioconductor.org/packages/release/bioc/html/SpatialExperiment.html) · [Space Ranger spatial outputs](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs) · [Seurat spatial tutorial](https://satijalab.org/seurat/articles/spatial_vignette.html) · [Moran permutation test in spdep](https://r-spatial.github.io/spdep/reference/moran.mc.html)
