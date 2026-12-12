# Spatial methods · What does each point represent?

[中文](method-guide.md) · [Follow the analysis](README.en.md) · [Classic Visium](visium.en.md) · [Multiple donors](advanced.en.md)

Imagine a city map. Residents are cells, addresses are positions and collected letters are captured RNA. A mailbox can serve several homes and one resident can send many letters. Use that picture to understand the questions. Then check the statistical definitions and their limits.

## Which observations belong together?

### 1. Spatial objects and barcodes

**Intuition**　A mailing list is sorted by surname and a map by street. Joining the first rows would deliver mail to the wrong house.

**Method**　Columns of the expression matrix are sampling locations. Match coordinates and annotations by barcode. SpatialExperiment holds counts, row and column metadata and spatial coordinates together. Check uniqueness and reorder coordinates against count columns. Use section plus barcode as a composite key across sections.

**Check**　The [reader](import-visium.R) allows additional locations outside the filtered matrix. Every expression column must have coordinates. Never draw edges across separate sections.

### 2. Tissue mask, capture depth and detection

**Intuition**　A river holds few mailboxes. Quiet suburbs may receive little mail but still contain residents. Cutting all low-volume addresses would erase part of the city.

**Method**　The mask marks positions on tissue. Total UMI approximates captured molecules and nonzero genes measure detected diversity. Inspect distributions per section and region against histology. The simulation uses thresholds of 300 and 80 for teaching.

**Check**　Overlay retained and removed locations to find selective loss at edges and sparse regions. A mask cannot eliminate ambient RNA. A filtered matrix cannot recover previously removed spots.

### 3. Normalization and log1p

**Intuition**　Two neighborhoods each have 100 greeting cards per 10,000 letters even if one receives twice as much mail.

**Method**　Compute `log(1 + 10000 × count / total)` per spot. Both 10/1,000 and 20/2,000 give log(101), about 4.615. Adding one handles zeros. The logarithm compresses large values. Keep original counts in another assay.

**Check**　Handle zero libraries first. A relative abundance depends on other genes. Total scaling cannot remove all capture differences and may hide shifts in total RNA.

## How do regions arise?

### 4. Variable features and PCA

**Intuition**　Mail categories that barely vary cannot separate neighborhoods well. Choose variable categories, then describe combinations that change together.

**Method**　The example takes the 80 largest variances across normalized spots. Principal component analysis finds mutually orthogonal directions explaining successively maximal variation in centered data. Scores locate spots on these axes and loadings describe contributions of genes. The core lab clusters on five components.

**Check**　Compare components with depth, batch and section identity. Noise can produce large variance. Change feature and component counts to assess stability. An entire component can reverse sign.

### 5. k-means and cluster markers

**Intuition**　Group neighborhoods by mail composition without seeing the map. Then check if similar ones are nearby.

**Method**　k-means minimizes the sum of squared distances to assigned centers in score space. `nstart` sets the number of initializations. Differences in average log expression inside versus outside clusters describe markers. Cluster numbers are unordered.

**Check**　Change k from 3 to 4. Boundaries may move. Moran’s I computed without cluster labels should stay fixed. Markers selected on the same data that defined clusters are exploratory. Anatomical names require morphology, external references or independent sections.

### 6. Coordinates and neighbor graphs

**Intuition**　Walking a square grid gives four immediate directions. Honeycomb seating has six neighbors. Enlarging the picture changes neither.

**Method**　Nodes are sampling sites and edges define neighbors. The core exercise uses four grid neighbors. The advanced lab adds diagonals. Classic Visium uses a staggered array with six neighbors. Array indices define adjacency, while full-resolution pixels show locations. The image y axis usually points down. Verify units and spacing for each platform.

**Check**　Draw edges and inspect duplicates, loops, isolates, disconnected islands and long jumps. The classic Visium lab tests the largest connected component. Record excluded islands. A change of weights or neighbors changes the spatial scale under study.

## How much clustering is there?

### 7. Compute global Moran’s I on four points

**Intuition**　Two high or two low neighbors give positive products after centering. One high and one low give a negative product. Rearranging identical values changes their neighbor similarity.

**Method**　Let z denote scores minus the section mean, W the weights and S₀ their sum. `I = n/S₀ × (zᵀWz)/(zᵀz)`. Four points in a line have three links counted both ways, so the total weight is six. Try this in base R.

```r
score <- function(x) {
  stopifnot(length(x) == 4, var(x) > 0)
  z <- x - mean(x)
  (4 / 6) * 2 * sum(z[1:3] * z[2:4]) / sum(z^2)
}
c(block = score(c(1, 1, 3, 3)), alternating = score(c(1, 3, 1, 3)))
```

Both means are 2. The block gives I = 1/3 and the alternating pattern gives I = −1. A constant vector has zero denominator. Limits of I depend on the graph. The range of a conventional correlation coefficient need not apply. A global statistic cannot locate hotspots.

### 8. Permutation, P values and BH

**Intuition**　Keep the streets in place, shuffle bags of letters between houses and count how often that creates at least as much clustering.

**Method**　Fix the graph and permute scores among exchangeable sites. For 999 random permutations the upper-tail P is `(1 + number at least as extreme)/1000`. BH adjusts for testing a prespecified family. It controls the false discovery rate under independence or suitable positive dependence.

**Check**　With zero exceedances report 0.001. If compartments or depth gradients invalidate exchangeability, revise the null, stratify or use an appropriate model. Choosing the most striking gene after looking and treating it as the sole test ignores the selection process.

### 9. Donor contrasts, negative controls and sensitivity

**Intuition**　Ten photos of one city still show one city. Compare cities by gathering each city's photos first.

**Method**　Compute I for each section, average within donor and give each donor one contribution. In the advanced lab, 12 people have two sections each. There are 924 allocations of six case labels among 12 donors. Compare absolute group differences. The original allocation is already included in full enumeration. Omit one donor at a time to assess influence.

**Check**　Shuffling locations within sections is a negative control. Changing the graph tests sensitivity. Both reuse donors. Independent replication needs new people. Perfect group and batch confounding cannot be removed by permutation.

## How much does each source contribute?

### 10. Nonnegative least squares, RNA fractions and error

**Intuition**　Use three known juice recipes to infer what went into a blend. Identical recipes cannot be distinguished by taste alone.

**Method**　Align genes. Let y denote proportions at a spot and R the reference matrix. Find nonnegative coefficients b minimizing `sum((y − Rb)²)`, then divide them by their sum. This may differ from enforcing a sum of one during fitting. With simulated truth, mean absolute error averages the absolute deviations from that truth.

**Check**　Two cells contributing 100 and 300 molecules represent equal cell counts but RNA fractions of 25% and 75%. Check rank, near collinearity, missing reference types and platform effects. Validation with the generating reference is optimistic.

[SpatialExperiment](https://bioconductor.org/packages/release/bioc/html/SpatialExperiment.html) · [Permutation reference](https://r-spatial.github.io/spdep/reference/moran.mc.html) · [Reading map](../docs/sources.en.md)
