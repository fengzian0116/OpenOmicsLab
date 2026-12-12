# 02-1　How many cell types might the atlas have missed?

[中文](miihkinen.md) · [Three short exercises](README.en.md) · [Run the analysis](case1-figures.R) · [Files and checksums](../../docs/figure-inputs.csv)

[Miihkinen et al., Nature Communications, 8 October 2026](https://doi.org/10.1038/s41467-026-78221-5) ask two questions. When you sample fewer cells, how stable are the clusters you can still match? When you collect fewer samples, which clusters disappear altogether? Imagine counting birds at a pond. Common birds visit daily. A rare bird visits on just two days. Comparing only the birds present on both visits could make the survey seem more complete than it is.

## Run once, then change the question

Start in the repository root. The short exercise needs only a 5.8 MB connectivity table. The extension runs independently and downloads up to 76.4 MB. It uses `arrow`, `digest`, `data.table`, `pdftools`, `clue`, `fossil`, `Matrix` and `MASS`.

```r
source("papers.R", encoding = "UTF-8")
# paper(2, 1, install = TRUE)  # Figure 3G only
out <- paper(2, 1, figures = TRUE, install = TRUE)
s <- read.csv(file.path(out, "fig3-saturation.csv"))
s[s$samples %in% c(3, 8, 17), c("samples", "observed_mean", "chao_mean", "p_all")]
s$samples[which(s$p_all >= 0.90)[1]]
```

On page three of `figures.pdf`, the solid curve on the right gives the chance of finding all 30 known clusters. Replace 0.90 with 0.95. Does the minimum sample count change? The answer is conditional on these samples and labels. Inspect 20 tests in `checks.csv`, the environment in `session.txt` and input fingerprints in `sources.csv`.

## Figure 1　How similar are two organs?

[The grid and counting script](atlas-grid.R) keeps numerical readings from the [published PDF](https://pmc.ncbi.nlm.nih.gov/articles/PMC13736995/) separate from [Tabula Sapiens metadata v5](https://doi.org/10.6084/m9.figshare.14267219.v5). Read just the organ and cell ontology columns. Of 483,152 cells in 24 tissues, 365,991 remain in 20 organs, with 168 labels. The paper reports 137 types. Without the exact 20 input workbooks, the roles of version changes, label merging and filtering remain unresolved.

| Panel | What to do | What to check |
|---|---|---|
| 1A, 1D | Think of intersections as names appearing on the same set of rosters. Read dots and bar lengths, using the printed 18 for the first broken axis | The 40 displayed intersections represent 114 types. Leave unshown combinations unknown. Panel D gives 88 organ-specific types. Salivary gland and lymph node read 1 and 4 in A, then 4 and 1 in D. Retain both readings |
| 1B, 1C | Recompute the Jaccard index from metadata. Divide the number of shared types by the number seen in either organ | `fig1-similarities.csv` has 190 pairs. Adding cells to an existing type leaves the index unchanged. Changing the label dictionary may change it |
| 1D, 1E | Separate counts, proportions and abundance correlations. Compare Pearson correlations after filling absences with zeros and after retaining shared types only. Estimate displayed values against the color scale | Eye has 18/31 and heart 4/6. Eye has more unique types and a lower fraction. Leave shared correlations missing with fewer than three shared types or zero variance |
| 1F, 1G | Estimate bars longer than two PDF points only. Log positive counts and measure the maximum distance between the empirical and fitted Gaussian cumulative distributions using KS | In `fig1-organ-comparison.csv`, eye has distance 0.0774 and P about 0.896 after 499 simulations with refitting. The study reports 0.07 and 0.99. Short bars are missing. A large P value cannot establish the distribution |

## Figure 2　Test estimators against a known population

[Our simulation](atlas-simulation.R) follows the roughly five-trillion-cell branch in the [pinned source](https://github.com/mitroe/AtlasCompleteness/tree/4ed49afbd63b1fe4874acd4f0d56cbce816edb9c/code). Imagine filling a bag with beads, recording how many colors it contains and asking friends to estimate that number from a few handfuls. We use the replacement metadata above because we lack the original simulated population. Exact curve agreement is out of scope.

1. **2A–C** Start with abundance correlations across 20 organs. Repair the covariance matrix with `nearPD`, generate 1,500 candidate types, exponentiate, round and scale. Seeds 892, 1181 and 2261 yielded 420, 497 and 499 nonempty types locally. `fig2-populations.csv` measures how the simulated correlations depart from the input. Both matrix repair and rounding can change them.
2. **2D–F** Fix the first population and use organs 9, 20 and 2. At eight sampling fractions from 10⁻¹¹ to 10⁻⁴, run ten repeats with six multinomial samples each. Multiply the fraction by 100 to obtain percent. A planned size that rounds down to zero remains unestimable. Inspect `valid` and sample sizes in `fig2-trials.csv`.
3. A direct count can miss rare types. Chao2 infers unseen diversity from types detected once or twice. ICE estimates coverage of infrequent types. First- and second-order jackknife estimators use low frequencies to correct sampling bias. Compute these with [fossil](https://cran.r-project.org/package=fossil) and keep the next section's rule separate. Compare signed error `100 × (estimate − truth) / truth` with absolute error to avoid cancellation. PDF page two shows local linear fits for two organs with a pointwise approximate interval for the Chao2 fitted mean. The tables include all three organs.

## Figure 3　Samples, cells and stability

**3A–C**　The study analyzed 17 samples and 79,586 nuclei after QC. [GSE261983](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE261983) covers a broader collection. We could not identify the exact integrated object, sample labels and clustering inputs. Embedding and clustering remain unreproduced.

**3D–E**　[The enumeration script](atlas-richness.R) reads Figure 3D at 216 and 288 dpi and requires identical calls in all 17 × 30 squares. There are 396 presences. Clusters 28, 26 and 29 appear in 11, 14 and 11 samples. For each cluster count the samples containing it. Let S denote observed clusters, with Q1 and Q2 counting clusters seen in exactly one and two samples. The archived rule uses `S + Q1²/(2Q2)` for positive Q2 and returns S otherwise. Compare it with `S + Q1(Q1−1)/(2(Q2+1))`, especially when Q2 is zero.

- Use seed 22 and the displayed order to draw 100 subsets per size. Then enumerate all 130,918 subsets of 3 through 17 samples and independently check mean observed richness with hypergeometric probabilities. Shading shows the standard deviation across subsets.
- Three samples yield 28.53 observed clusters and mean Chao2 of 29.77, yet only 76/680 subsets contain every cluster, about 11.18%. The rarest cluster occurs twice. Its miss probability is `choose(15,3)/choose(17,3)`, about 66.9%. With eight samples, the chance of seeing every known cluster reaches 68.85%.
- With all 17 samples, Q1 is 0, Q2 is 1 and the estimate is 30. This conditional analysis cannot rule out a population missed by every sample.

**3F–G**　[Recompute the optimal assignments](atlas-agreement.R). Place each original-to-new connectivity in a matrix. Give each cluster at most one partner while maximizing the total score. Re-solving 3,629 problems yielded 49,967 pairs. In 54 runs the local solver returned different pairs with the same optimal score. Use released pairs and the [short exercise's adjustment](README.en.md) for the original agreement statistic CA. Then score unmatched reference clusters as zero to test sensitivity to the denominator.

| Cells sampled | Available samples | Median CA among matches | Median with zeros | Mean matched coverage |
|---:|---:|---:|---:|---:|
| 3,000 | 7 | 0.966450 | 0.902020 | 93.30% |
| 4,000 | 6 | 0.969126 | 0.923227 | 94.73% |

Pool the pairs within each sample before taking the median across samples. Average coverage over runs and then samples. A ratio of maximum labels can differ from a ratio of counts because labels start at zero. Different samples contribute at the two depths, limiting generalization to another experiment.

**Reproduction and credit.** If the PDF fingerprint, page dimensions or repeated grid readings disagree, inspect file versions and Poppler rendering and retain the failure. Keep the decision thresholds fixed. Cite [The Tabula Sapiens Consortium, Science 376, eabl4896 (2022)](https://doi.org/10.1126/science.abl4896), [data v5](https://doi.org/10.6084/m9.figshare.14267219.v5), [the study](https://doi.org/10.1038/s41467-026-78221-5) and [the archived code](https://doi.org/10.5281/zenodo.21889282). Observe the terms of each source. The repository provides original teaching code and explanations. Keep the article, figures and cached data local.
