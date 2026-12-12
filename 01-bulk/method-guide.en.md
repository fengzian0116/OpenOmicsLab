# Chapter 01 method guide · What can an expression table tell you?

[中文](method-guide.md) · [Run the analyses](README.en.md) · [Paired study](paired-study.en.md) · [Validation lab](advanced.en.md)

Picture a school report with subjects in rows and students in columns. Replace the subjects with genes, proteins or metabolic features and the students with samples. What each number measures and who contributed each column determine which questions you can ask.

**Read just the first paragraph of each topic on your first pass.** On the second, open the named CSV or figure, check the formal explanation and look for the common mistake. Examples use the default simulations except for the public human cell-line study in section 7.

| Your question | Read | Open first |
| --- | --- | --- |
| Are these data comparable? | [1. Import and QC](#qc) | `qc.pdf` |
| How large is a difference and how uncertain? | [2. Differential analysis](#de) | `rna_de.csv` |
| Should protein and metabolite intensities be treated as counts? | [3. Intensities](#intensity) | `protein_detection.csv` |
| Do sets of genes change together? | [4. Gene sets](#sets) | `ora.csv`, `gsea.csv`, `gsva_de.csv` |
| Can we classify new samples? | [5. Prediction and validation](#prediction) | `split.csv`, `held_out.csv` |
| Which features move together? | [6. Co-expression](#network) | `modules.csv`, `membership.csv` |
| What if one person supplied two columns? | [7. Paired designs](#paired) | `pairs.csv`, `sensitivity.csv` |

Follow script links for bilingual comments. Main demo results live under `results/01-bulk/`. In the notation below x is a measurement, n counts independent samples and μ is an expected mean. A one-unit increase on a log2 scale corresponds to doubling on the original scale.

<a id="qc"></a>

## 1. Import and quality control

### 1.1 IDs, replication and missing values

**Match exam papers to a roster.** The piles may be in different orders. Student IDs keep your marks attached to you. Photocopying one paper three times adds paper, while the class size stays the same.

**Formally**　The [reader](common.R) checks unique IDs and identical sample sets, then reorders matrix columns by ID. For population inference the independent unit is often the donor. Technical replicates share their origin and paired observations require a model that accounts for dependence. In raw RNA counts zero means none counted. NA means unknown.

**Common mistake**　Joining by row number. The simulator deliberately shuffles `samples.csv`. Check `identical(colnames(x), rownames(s))` after alignment. Even perfectly aligned IDs cannot rule out mislabeled tubes.

### 1.2 Library size, CPM and low-count filtering

**Compare two polling stations.** Candidate A wins 10 of 1,000 votes at one station and 20 of 2,000 at another. The share is identical.

**Formally**　Library size is the column sum. Counts per million (CPM) rescale to a million counts. Both stations give 10,000 CPM. The [QC script](01-read-qc.R) uses log2(CPM+1) for plots. A separate raw-count filter requires at least 10 counts in at least 32 samples, retaining 420 rows. Filtering removes very low-information tests. Choose thresholds in advance using design and depth.

**Common mistake**　Interpreting CPM as absolute molecules. A few abundant genes can shrink other genes’ shares. Keep the unfiltered matrix, thresholds and retained IDs.

### 1.3 PCA, distances and heatmaps

**Photograph a pile of building blocks.** Choose the angle showing the most variation, then a second perpendicular view. Two blocks next to each other in a photo may still be far apart in depth.

**Formally**　Principal component analysis (PCA) forms linear combinations of features, successively maximizing sample variance along orthogonal axes. We center each gene and retain differences in variance. The percentage on an axis is its share of total variance. The distance heatmap uses Euclidean distance across all retained expression dimensions. A dendrogram progressively merges similar samples.

**Common mistake**　Removing a distant point on sight. Check group colors, batch shapes, depth and labels. In a row-standardized heatmap, colors encode deviations from each gene’s own mean. Cross-gene comparisons of absolute abundance require a different display.

<a id="de"></a>

## 2. Differential analysis and uncertainty

### 2.1 Design, contrast and confounding

**Compare the same item at two shops.** If one shop opens only on weekdays and the other only on weekends, a price gap cannot distinguish shop from day. Opening on the same dates gives a basis for comparison.

**Formally**　`~ batch + group` allows separate batch baselines and estimates a common group effect. We compare cases with controls. Complete batch–group confounding makes the design matrix rank deficient, meaning multiple parameter combinations fit equally well. If effects vary across batches, examine interactions and data support.

**Common mistake**　Choosing the reference after seeing significance. Reversing the contrast reverses its sign. Read `design.csv` and `contrast.csv`, then state the numerator and denominator.

### 2.2 DESeq2, size factors and dispersion

**Two observers count people on one street.** One records an hour, the other two. To compare flow, account for unequal observation effort and allow for real day-to-day variation.

**Formally**　The [DESeq2 script](02-deseq2.R) models raw counts as negative binomial with variance μ + αμ², where α denotes gene dispersion. Size factors use median ratios to gene-wise geometric means and need enough stable features or reasonably balanced changes. The model borrows information across genes to stabilize dispersion estimates. This script applies no additional shrinkage to reported log2 fold changes.

**Common mistake**　Rounding TPM, log intensities or normalized fractions to integers. This changes the measurement scale and mean–variance relationship. Additional reads also cannot supply missing biological replicates.

### 2.3 Log2 fold change, Wald test and intervals

**Read the thermometer and its uncertainty.** A two-degree drop is more convincing with a precise instrument than with a highly variable one.

**Formally**　`log2FoldChange` is the batch-adjusted log2 ratio. G029 has about −2.00, corresponding to 2⁻² = 0.25, or one quarter of control. The Wald statistic is approximately the estimate divided by its standard error `lfcSE`. The default two-sided null is zero effect. The approximate per-gene 95% interval extends about 1.96 standard errors on either side.

**Common mistake**　Treating an estimate above 1 with P below 0.05 as evidence that the increase exceeds twofold. Specify a magnitude threshold explicitly to test that hypothesis.

### 2.4 Multiple testing, BH and FDR

**Imagine checking a thousand smoke detectors.** Some may sound even in smoke-free rooms. One detector’s false-alarm probability does not describe the reliability of the entire alarm list.

**Formally**　For 1,000 true nulls with correctly calibrated continuous P values, a raw threshold of 0.05 gives about 50 false positives on average. Benjamini–Hochberg (BH) ranks P values to control the false discovery rate (FDR) under independence or suitable positive dependence. FDR is the expected false fraction among discoveries across repeated studies, taking that fraction as zero when there are no discoveries. Define the family of tests first.

**Common mistake**　Reading `padj=0.03` as a 3% probability that a particular gene is a false positive. Independent filtering and outliers can also produce missing adjusted P values. Keep NA and document why.

### 2.5 VST, MA and volcano plots

**Mark both foot traffic and change on a map.** Two extra people can greatly alter a ratio on a quiet street. Read the baseline to judge support.

**Formally**　The variance-stabilizing transformation (VST) uses the mean–dispersion relationship to reduce the dependence of variance on abundance for visualization and networking. An MA plot shows mean abundance horizontally and log2 fold change vertically. Our volcano plot shows effect against −log10 adjusted P. A value of 0.01 reaches height 2.

**Common mistake**　Using the top-25 heatmap in `de.pdf` as validation. Choosing rows using group labels and then demonstrating separation is circular. VST values cannot serve as raw DESeq2 counts either.

<a id="intensity"></a>

## 3. Protein and metabolite intensities

### 3.1 Detection, missingness and median centering

**Record the same song with several microphones.** One may be louder overall, which a volume adjustment can handle. If one missed the quiet notes, turning up the volume cannot recover them.

**Formally**　The [intensity script](03-intensities.R) assumes positive linear intensities. Each group needs at least 75% observed values and remaining rows must support the design for each feature. Apply log2 then align sample medians, assuming most features stay stable. Partial NA values are allowed. When low abundance leads to nondetection, observed values alone may overestimate the mean.

**Common mistake**　Replacing every missing value with zero or logging already logged measurements. Check internal standards, injection order, pooled QC and `*_detection.csv`. Confirm units, peak identification and protein summarization.

### 3.2 limma and empirical Bayes

**Estimate how widely grades vary in each class.** If a small class happens to get identical marks, claiming zero future variation is risky. Similar classes can inform a more stable estimate.

**Formally**　limma fits a linear model per feature. Empirical Bayes moderates residual variance toward a prior trend estimated across features and produces a moderated t statistic. Here the variance trend depends on average intensity. An appropriate error structure and design still matter. Protein p001 has `logFC` about 1.05, roughly a 2.06-fold ratio.

**Common mistake**　Counting borrowed information on variance as additional donors. Check `CI.L`, `CI.R`, `adj.P.Val` and the observed counts by group. Metabolite peak identity requires separate confirmation.

<a id="sets"></a>

## 4. Functions and gene sets

### 4.1 IDs, GO and KEGG

**One book can belong on several shelves and appear on multiple reading lists.** GO uses hierarchical terms for processes, functions and locations of gene products. KEGG pathways place molecules in connected process maps.

**Formally**　The [human annotation extension](07-human-annotation.R) maps input IDs to Entrez and retains one-to-one matches in both directions. GO BP, MF and CC mean biological process, molecular function and cellular component. The KEGG example specifies human hsa. Both provide set definitions. Choose the statistical test separately. Check species, version, background coverage and [terms of use](https://www.kegg.jp/kegg/rest/).

**Common mistake**　Treating overlapping terms as independent evidence. Examine `human_mapping.csv`, `geneID` and shared members. The synthetic ID G001 has no human annotation.

### 4.2 Over-representation analysis (ORA)

**Draw a handful of marbles.** The bag contains few red marbles, but your hand is nearly all red. How often would random draws be at least this extreme?

**Formally**　The [set script](04-gene-sets.R) uses genes eligible for selection as background. With fixed hit count and set size, the hypergeometric upper tail gives the probability of at least the observed overlap. Set_A covers 32 of 420 eligible genes. All 24 upregulated hits belong to it. Random draws would yield about 24 × 32 / 420 = 1.83 on average.

**Common mistake**　Using the entire genome as background. Expression, length and detectability can affect selection probability, challenging the random-draw reference. Investigate bias and analyze directions separately.

### 4.3 Preranked GSEA

**Look for members of a club near the top or bottom of a ranking without drawing a passing line.** A concentration near the top may be interesting even if no member finishes in the top ten.

**Formally**　Rank eligible genes by signed Wald statistic. Walk down the list, increasing the running score for members and decreasing it for nonmembers. Member weights depend on absolute statistic size. An extreme departure gives the enrichment score. Normalizing against a random reference gives the NES. Set_B scores about −2.65, indicating concentration near the negative end. leadingEdge lists major contributors.

**Common mistake**　Ranking only significant genes or using absolute values for the ranking. The fgsea preranked test here uses a random gene-set reference that cannot automatically account for all gene correlations. NES direction depends on the contrast.

### 4.4 Sample-level GSVA scores

**For each student, summarize how math-related subjects rank within the report card.** Now compare these summaries across two classes.

**Formally**　GSVA combines each feature's distribution across samples with within-sample rankings to turn a gene-by-sample matrix into set-by-sample scores. We use a Gaussian kernel on continuous VST values, then compare scores with limma adjusting for batch. Set_A has a score difference around +0.245 and adjusted P around 0.087.

**Common mistake**　Calling score differences fold changes, reaction rates or direct activation. ORA asks about hit counts, GSEA about rankings and this GSVA analysis about sample scores. They may disagree.

<a id="prediction"></a>

## 5. Prediction, selection and validation

### 5.1 Training, cross-validation and leakage

**Put the final exam away first.** Practice tests can improve study methods. If a teacher reads the final answers before choosing the practice topics, final grades can become misleading.

**Formally**　The [classification script](05-classifiers.R) sets aside 16 people and uses stratified four-fold cross-validation on the rest. Each fold takes a turn as internal assessment data. The other three determine filters, means and SDs. Standardization subtracts the training mean and divides by training SD. After tuning, refit on all training rows and lock the model before assessing the holdout.

**Common mistake**　Selecting differential genes on everyone first. The list carries label information even after fresh splits. Keep related or repeated observations together. For simultaneous model selection and generalization estimates use an independent test set or nested CV.

### 5.2 Logistic LASSO

**Write an abstract under a word limit.** Each item costs space. When two items convey similar information, one may be dropped.

**Formally**　Logistic regression maps a weighted sum of features to a number between zero and one. LASSO adds a penalty of λ times the sum of absolute coefficients to the loss, shrinking some coefficients to zero. Larger λ generally shrinks more. Here `alpha=1` and internal validation selects λ. The default result has three nonzero terms.

**Common mistake**　Equating zero coefficients with biological irrelevance. Correlated variables can substitute for one another. A nonzero coefficient describes a predictive association conditional on the other terms.

### 5.3 Linear support vector machine (SVM)

**Lay the widest possible path between two groves of trees.** The nearest trees constrain the boundary. Allowing a few trees across the path can produce a more stable separation.

**Formally**　A linear SVM finds a separating hyperplane in standardized feature space, trading margin width against margin violations. Support vectors determine the boundary. Increasing cost penalizes violations more. We rank absolute feature weights. The highest-ranked G370 has no planted group effect.

**Common mistake**　Treating weights as significance, probabilities or portable single-gene effects. Units, collinearity and tuning affect them. Nonlinear kernels also lack this straightforward linear-weight interpretation.

### 5.4 Metrics, external validation and uncertainty

**Test a door access system.** Admitting residents and keeping strangers out are separate tasks. Overall correctness alone can hide failures in one group.

**Formally**　Sensitivity is the fraction correct among positives, specificity the fraction correct among negatives. Balanced accuracy averages them. The [validation lab](advanced.en.md) assigns each standardized observation to its nearer group centroid. After freezing the model, site B has 80/100 positives and 171/200 negatives correct, giving 0.8275 balanced accuracy. A stratified bootstrap resamples participants with replacement within classes to quantify validation-sample uncertainty conditional on the frozen model.

**Common mistake**　Assuming one external score guarantees transport to other platforms. Instrument shift reduces specificity to 0.145 at site C. With a perfect score in one class, resampling cannot generate errors there. Check binomial intervals at the boundary. Null simulations can expose leakage, but one random result cannot establish correctness.

<a id="network"></a>

## 6. WGCNA co-expression networks

### 6.1 Correlation, soft thresholds and modules

**Find books often borrowed together.** Two books may share a topic if they frequently accompany the same books, even with little direct association.

**Formally**　The [network script](06-network.R) uses VST values and removes estimated batch effects when multiple batches exist, preserving group effects. Signed adjacency transforms correlation r to `((1+r)/2)^power`. Topological overlap quantifies shared neighbors. Clustering produces modules. Grey marks unassigned features.

**Common mistake**　Copying power=6 universally. Check mean connectivity and fit together. The example fit R² there is only about 0.008, giving little support for a scale-free structure. Check outliers and module stability.

### 6.2 Eigengenes and kME

**Listen for a choir’s main melody.** A singer following it closely can represent that part. This observation cannot identify the conductor.

**Formally**　The module eigengene is its first expression principal component. kME is the correlation between a gene and its module eigengene. Check group association and cross-module adjustment in `modules.csv`, then inspect genes with high absolute kME within each module in `membership.csv`.

**Common mistake**　Calling members regulators. Differences in group means can themselves induce correlations. Examine within-group patterns and seek independent replication. Principal component direction also depends on sign conventions.

<a id="paired"></a>

## 7. Paired designs and small samples

### 7.1 Pairing, TMM, voom and empirical Bayes

**Measure four people before and after changing shoes.** Comparing within each person keeps natural height differences from obscuring heel height. More precise readings can receive more weight.

**Formally**　The [public-data reanalysis](paired-study.en.md) uses four donors with two cell-line measurements each. `~ donor + group` fits individual baselines. TMM estimates library composition factors from weighted mean log ratios after trimming extreme abundance and ratio values. voom estimates precision weights for log2 CPM observations using a mean–variance trend. limma then borrows variance information across genes. CRISPLD2 has three residual degrees of freedom and about 8.32 moderated test degrees of freedom. Its log2 fold change is about +2.61.

**Common mistake**　Counting eight columns as eight donors or treating moderated degrees of freedom as new participants. TMM also needs reasonably balanced changes across many genes. Global absolute shifts require additional evidence.

### 7.2 Sign flips and leave-one-donor-out checks

**Swap the two labels within each pair.** Each person gives two possibilities. Four people give just 16. When all four differences have one sign, all-positive and all-negative patterns are equally extreme.

**Formally**　Here we test the equal-weight mean paired log2 CPM difference. Under the null, independent within-pair label exchangeability or independent differences symmetric around zero allow enumeration of all sign patterns. The minimum two-sided P value is 2/16 = 0.125. The weighted model uses a different statistic, variance assumptions and reference distribution, so it can yield a smaller P value. Leaving out one donor refits after removing both of their samples to measure influence.

**Common mistake**　Choosing the more favorable P value or removing a donor for a better result. Keep every sensitivity analysis. The original study already highlighted this gene. Reanalyzing the same data cannot provide independent validation.

## Three checks before moving on

1. Can you describe the independent unit, groups and contrast direction in one sentence?
2. Can you explain a result using effect size, interval, adjustment and remaining uncertainty?
3. Which preprocessing steps would change if labels disappeared? Did you repeat supervised steps inside training folds?

Continue with the [walkthrough and sources](README.en.md), [DESeq2 tutorial](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html), [limma guide](https://bioconductor.org/packages/release/bioc/html/limma.html) and [public resources in the validation lab](advanced.en.md).
