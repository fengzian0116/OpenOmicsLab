# Single-cell methods · From a barcode to a differential result

[中文](method-guide.md) · [Run the basic lesson](README.en.md) · [Your 10X counts](CUSTOM.en.md) · [Pseudoreplication experiment](advanced.en.md)

**Start with three questions.** Which cells resemble each other? Build a graph from normalized expression. Which cell fractions change? Use each donor’s retained cells as their own denominator. Which genes change within a cell class? Return to raw counts and use independent donors as replicates. Each question calls for a different table.

You can read without running any code. To check the numbers yourself, run the basic lesson in R from the repository root, then copy each exercise in order. All genes and panels are invented. Example values come from one R 4.4.1 run and may vary by version.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
source("lab.R")
lab("run", 2)
folder <- "results/02-single-cell"
read_table <- function(name) read.csv(file.path(folder, name), check.names = FALSE)
```

## Part 1 · Which observations can we use?

### 1. Barcodes, UMIs and sparse counts

**Picture a mailbox.** The box number tells you where a letter arrived. The serial number on the letter helps identify photocopies.

**What the method does.** A cell barcode identifies a droplet. A unique molecular identifier (UMI) tags a molecule. Error correction and deduplication within barcode and gene yield a count. Matrix rows represent genes and columns represent barcodes. Sparse storage keeps mainly nonzero entries and their positions.

**Check.** `counts.rds` has 800 rows and 1,200 columns. A zero means no molecule was observed and can result from limited sampling. A barcode can represent an empty droplet or several cells. Multiple reads can come from a single molecule.

### 2. Metadata alignment and replication

**Picture a baggage claim.** Two belts deliver bags in different orders. Match the tags before assigning owners.

**What the method does.** `cell` uniquely identifies a barcode, `capture` records a technical capture channel, `donor` identifies an independent person and `condition` marks the group. Check for duplicates and missing values before joining with `match()`, then verify order. Prefix barcodes by capture when libraries reuse IDs.

**Check.** [The input lesson](01-input.R) deliberately shuffles `cells.csv`. A positional join preserves row counts but silently assigns cells to the wrong people. A pooled capture needs independent demultiplexing information to identify donors.

### 3. Quality control and MAD

**Picture schoolbags.** A light bag may have missing books. A heavy one may hold two sets. Different grades carry different loads.

**What the method does.** `umi` sums a column, `detected` counts its nonzero genes and `mt` is 100 times the mitochondrial fraction. The median absolute deviation (MAD) takes the median distance from the median. R scales it by about 1.4826 by default. For each capture, the demo sets lower bounds at the median minus three MADs on the `log1p` scale for the first two metrics. The upper mitochondrial bound uses the median plus four MADs on the percentage scale.

**Check.** Look at the red lines in `qc.pdf`. C1 thresholds are about 200, 146 and 2.61%. These are simulation-specific. Small cell classes can naturally have low counts. Nuclei and other tissues need fresh review. With all-zero `mt`, check gene IDs and prefixes first.

### 4. Ambient RNA and doublets

**Picture an audio recording.** Background music may appear in every interview. Two people sharing one microphone produce a different kind of mixture.

**What the method does.** Free molecules contribute ambient RNA. A known synthetic `Soup` tracer above 5% illustrates a filter. The real-data reader performs no automatic decontamination. A doublet contains two cells in one droplet. `scDblFinder` builds artificial mixtures and evaluates similarity in reduced-space neighborhoods. Here a weighted score is used within each capture. `dbr` encodes an expected doublet fraction.

**Check.** [The QC script](02-qc.R) uses a known 4% mixture rate. Of 80 flagged barcodes, 48 were true mixtures. False positives occur, and mixtures of similar cells may escape detection. Inspect high counts, conflicting markers, empty-droplet backgrounds and donor retention before excluding rare cells.

```r
qc <- read_table("qc.csv")
answer <- read_table("answer-key.csv")
stopifnot(identical(qc$cell, answer$cell))
table(qc$doublet_class, answer$mixed)
with(qc, table(donor, passes_QC))
```

## Part 2 · From expression to a cell map

### 5. Library normalization and log transformation

**Picture rates per 10,000 residents.** A common denominator helps compare towns of different sizes. Log transformation compresses unusually large values.

**What the method does.** `NormalizeData` with LogNormalize divides each gene count by the cell total, multiplies by 10,000 and takes `ln(1+x)`. Both 2/500 and 4/1,000 become `log1p(40)`, about 3.71. Adding one keeps zeros at zero.

**Check.** `counts` stores raw counts. `data` supports exploration of relative expression. Scaling assumes total-count differences contain technical variation worth removing. It may conceal real shifts in total RNA. Never sum the `data` layer for an edgeR count analysis.

### 6. Variable features and scaling

**Picture a survey.** A question answered the same way by everyone rarely separates respondents. Different scoring scales also need a common reference.

**What the method does.** Count variance often rises with the mean. Seurat’s default `vst` approach estimates the mean–variance trend and prioritizes features varying more than expected. The demo takes 180 per capture and forms a union. `ScaleData` centers and scales each selected gene across cells for PCA.

**Check.** `features.txt` lists features used for the graph. Stress-related technical variation can also dominate. A gene missing here can still be tested for differential expression. Restricting all tests to variable features would change the testing family.

### 7. Principal components and batch integration

**Picture a group photograph.** Another viewing angle may reveal people hiding behind others. Correcting the color cast of two cameras requires common reference objects.

**What the method does.** Principal component analysis (PCA) finds the linear direction of greatest variance, then orthogonal directions of remaining variation. Loadings describe gene contributions. Scores locate cells along each direction. The demo computes 20 components and graphs the first ten. If similar cells split by batch, compare the unintegrated result with an alignment based on shared populations. Such alignment requires comparable populations and is omitted here.

**Check.** Review `pca.csv` and the capture view of `map.pdf`. Compare six and ten components. Sequencing depth can drive a leading axis. If batch and condition coincide, alignment cannot distinguish them and may erase biology.

### 8. Neighbors, shared-neighbor graphs and clusters

**Picture friendship circles.** Knowing each other creates one link. Sharing many friends provides another clue about community membership.

**What the method does.** `FindNeighbors` looks for 20 neighbors per cell in PC space. The shared nearest-neighbor graph (SNN) measures overlap by dividing the intersection size by the union size. Two lists of 20 sharing ten neighbors yield Jaccard similarity `10 / 30`. `FindClusters` finds communities with relatively dense internal links.

**Check.** `resolution = 0.3` sets clustering granularity. Try 0.5 and inspect markers and donor coverage in smaller clusters. Large neighborhoods can absorb rare populations. Cluster IDs can change order. Cluster 2 implies no developmental stage.

### 9. UMAP visualization

**Picture a subway map.** Adjacent stations are easy to recognize. Distances on paper cannot be converted directly to kilometers.

**What the method does.** UMAP optimizes a low-dimensional layout using neighborhood relationships in higher dimensions. The example uses ten PCs, cosine distance and `n.neighbors = 25`. Clustering and UMAP both start from PCs. Clustering never consumes the two-dimensional layout.

**Check.** `embedding.csv` holds the two map coordinates. Rotation, reflection or seed changes may alter appearance. Island area cannot estimate cell fractions, and distances between islands have no time units.

### 10. Markers and annotation

**Picture identifying a sports team.** Jerseys, badges and the roster together are more informative than one color.

**What the method does.** In `markers.csv`, `mean_log_diff` subtracts mean log expression outside the cluster from the mean inside. `fraction_in` and `fraction_out` are detection proportions. Five synthetic markers per class form mean cluster scores. A margin `gap` below 0.5 yields `unknown`.

**Check.** In this run about 95% of cluster 0 expressed Beta12 versus 7% outside. The five-feature panel also supported B. The gap carries no probability interpretation and marker ranks are descriptive. Real labels require positive and negative markers, matched references and donor consistency. Defining a class by the very gene being tested creates circular evidence.

```r
cells <- read_table("embedding.csv")
with(cells, table(seurat_clusters, label))
with(cells, table(label, donor))
head(read_table("markers.csv"), 3)
```

## Part 3 · From a cell map to group comparisons

### 11. Composition versus expression

**Picture music classes.** More pupils enrolling and longer practice times per pupil answer different questions.

**What the method does.** `composition.csv` counts cells by donor and class. Divide the class count by all retained cells for that donor. For formal sample-level inference on fractions consider methods such as propeller in [speckle](https://bioconductor.org/packages/release/bioc/html/speckle.html). The exercise is descriptive.

**Check.** D1 has 44 A cells among 129 retained cells, about 34%. Losing B can raise the fraction of A even if its absolute number stays constant. Compare donor fractions separately before summarizing groups. Recovery, filtering and mislabeling can affect the denominator.

```r
counts <- xtabs(Freq ~ donor + label, data = read_table("composition.csv"))
print(counts)
round(prop.table(counts, margin = 1), 3)
```

### 12. Biological replicates and pseudobulk counts

**Picture household spending.** Many receipts share one household budget. A comparison between households needs household-level replication.

**What the method does.** Select a cell class, then sum raw UMIs gene by gene across that donor’s cells in the class. This yields pseudobulk counts. Between-donor variance describes differences among people. Within-donor variance captures variation among cells of one person. A shared donor offset correlates those cells.

**Check.** Removing the gene column from `pseudobulk.csv` leaves eight independent donor columns. A missing cell class contributes no expression evidence and should never be filled with an all-zero sample. Paired data require donor-by-condition aggregation and a paired model. See the [simulation experiment](advanced.en.md).

### 13. Design matrices, confounding and expression filtering

**Picture two stores across seasons.** Sales in both stores during both seasons help distinguish store effects from seasonal changes.

**What the method does.** `~ capture + condition` encodes an intercept, capture and group as numeric columns. Full column rank allows these coefficients to be distinguished. `filterByExpr()` uses library sizes and the design to require informative expression in enough samples.

**Check.** Both groups occur in both captures. If one capture contains only cases and the other only controls, group and capture cannot be separated. Avoid revising expression filters repeatedly after inspecting significance.

### 14. TMM and negative binomial counts

**Picture two grocery budgets.** One expensive purchase can shrink every other item’s share. Comparing regular purchases may benefit from limiting the impact of extreme items.

**What the method does.** TMM takes gene log ratios relative to a reference library, trims extreme ratios and abundances, then weights the remaining values to estimate a scaling factor. Effective library size equals the library total times that factor. The model accounts for depth and composition via this size. A negative binomial count model permits more variability than Poisson sampling, often expressed as `variance = μ + φ × μ²`, with expected count μ and dispersion φ.

**Check.** For μ of 100 and φ of 0.05, variance is 600. TMM requires representative stable genes or broadly balanced changes. A global shift may require external controls or another design. TMM cannot recover absolute molecule numbers.

### 15. edgeR quasi-likelihood tests, fold changes and FDR

**Picture uncertainty in class scores.** Estimating variability in a tiny class is difficult. Information from comparable classes can stabilize estimates without adding pupils to the original class.

**What the method does.** edgeR models additional variability on top of the count model and borrows strength across genes via empirical Bayes moderation of quasi-likelihood dispersions. `glmQLFTest()` tests whether the group coefficient is zero after accounting for capture. `robust = TRUE` limits the influence of unusually dispersed genes on shared estimates. Under valid p-values and suitable dependence assumptions, BH controls the expected false discovery proportion across multiple tests.

**Check.** In `case-vs-control.csv`, `logFC` is on a log2 scale, `logCPM` summarizes average abundance and `F` is the test statistic. `PValue` measures how often a statistic at least this extreme would occur under the null. `FDR` is a BH-adjusted p-value. A `Shift1` logFC around 3.65 corresponds to roughly 12.6-fold relative expression. An FDR cutoff of 0.05 does not assign 95% truth probability to a specific gene. Check each donor in `donors.pdf`.

```r
d <- read_table("design.csv")
with(d, table(capture, condition))
X <- model.matrix(~ capture + condition, d)
stopifnot(qr(X)$rank == ncol(X))
de <- read_table("case-vs-control.csv")
subset(transform(de, fold = 2^logFC), gene == "Shift1")
```

## Check your understanding

1. Does a larger A fraction prove that `Shift1` increased within A? No. Compare expression within A across donors.
2. Do two distant UMAP clusters establish two cell types? No. Inspect multiple markers, donors and capture representation.
3. One group has a single donor. Can we split cells into three sets? Splits can help algorithm exercises, but all sets still share one person and cannot supply three independent donors.

## Method references

[Seurat · LogNormalize](https://satijalab.org/seurat/reference/normalizedata) · [Variable features](https://satijalab.org/seurat/reference/findvariablefeatures) · [Neighbor graph](https://satijalab.org/seurat/reference/findneighbors) · [Clustering](https://satijalab.org/seurat/reference/findclusters) · [Integration](https://satijalab.org/seurat/articles/integration.html) · [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html) · [edgeR user guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
