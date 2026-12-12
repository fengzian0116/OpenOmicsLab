# 01 · From counts to candidate features
[中文](README.md) · [Home](../README.en.md) · [Runner](run.R)

**Research cases · [Targeted reproductions from three Q4 2026 papers](papers/README.en.md)** Check blood RNA modules, cross-platform protein correlations and multiple testing in three assays. The lab preserves two secondary discrepancies in the second paper.

**New to omics? Start with the [method guide](method-guide.en.md).** Use report cards, polling stations and a choir to understand the ideas, then check assumptions and common pitfalls against actual outputs.

**Public data · [How many independent observations are in eight columns?](paired-study.en.md)** Compare paired and unpaired fits, omit each donor in turn and explain why two tests return different P values.

**Advanced lab · [How can cross-validation score 87% with no signal?](advanced.en.md)** Run a negative control, then validate a locked model on two independent simulated cohorts. Explore leakage, instrument shifts and uncertainty using only base R. The lab runs independently.

Start with three questions. **Which features differ between groups? Which sets shift together? Which features predict group membership in held-out samples?** You may get three different lists. This lesson simulates 64 independent samples with known signals so you can find out why.

## First run

Open an R console at the repository root. Installation requires internet access. The main example runs offline and replaces files of the same name under `results/01-bulk/`. Use the separate directory below for your own inputs.

```r
source("lab.R")
lab("install", 1)
lab("run", 1)
```

In a terminal use `Rscript --vanilla lab.R install 1`, then `Rscript --vanilla 01-bulk/run.R`. TRUE in the [manifest](packages.csv) marks required packages. Tested with Windows, R 4.4.1, DESeq2 1.46.0 and GSVA 2.0.7. Compare your environment with `session.txt`. After `PASS`, start with four outputs.

| Open | Inspect | Local example |
| --- | --- | --- |
| `qc.pdf` | Library size, detected features, PCA and distances | 16 samples per group within each of two batches |
| `rna_de.csv` | `log2FoldChange`, `padj`, `call` | 420 genes passed, 24 up, 24 down |
| `gsea.csv` | Sign of `NES`, `padj` | Set_B concentrated at the negative end |
| `metrics.csv` | Held-out balanced accuracy | LASSO 0.75, SVM 0.875 |

Expect variation across package versions and machines, especially Monte Carlo estimates and module colors. The groups, gene sets and G-prefixed IDs are fictional. Scores illustrate a workflow.

## 0 · Read files and substitute your data

Start with **quantified** matrices. [00-simulate.R](00-simulate.R) creates the examples and deliberately shuffles sample metadata. For step-by-step execution, copy this into one R session. The first line handles Windows sessions that report invalid input under a non-UTF-8 locale.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
lesson <- function(name) source(file.path("01-bulk", paste0(name, ".R")), encoding = "UTF-8")
options(openomics.bulk.input = NULL)
lesson("00-simulate")
head(read_sheet(input("samples.csv")))
read_sheet(input("counts.csv"))[1:3, 1:5]
```

**For your own data**, skip simulation, place authorized, de-identified UTF-8 CSV files under `data/bulk/`, then run `options(openomics.bulk.input = "data/bulk")` before the relevant lesson. Outputs go to `results/01-bulk/custom/`. Repeat upstream steps for every new dataset so that old RDS files cannot mix with new results. Use `options(openomics.bulk.input = NULL)` to return to the demo.

| File | Example header | Contents |
| --- | --- | --- |
| `samples.csv` | `sample_id,batch,group` | One biological replicate per row, e.g. `S01,A,control`. Group names must be control and case |
| `counts.csv` | `feature_id,S01,S02,...` | Genes in rows, samples in columns, raw nonnegative integers without missing values |
| `protein.csv`, `metabolite.csv` | Same layout | Positive linear intensities, NA or blank for missing values. Lesson 3 runs without the count matrix |
| `sets.csv` | `set,feature_id` | A set–gene pair per row, e.g. `Set_A,G001`. Only needed for lesson 4 |

[common.R](common.R) preserves leading zeros and headers, rejects duplicate IDs and matches expression columns by sample ID. Investigate whether repeated gene names represent transcripts, aliases or replicate measurements. Technical replicates cannot stand in for independent samples. Paired donors require a revised design and donor-level train/test splits. The template assumes two independent groups with at least three samples each. These are exercise constraints. Plan sample sizes based on power. For a confirmed single batch, enter A for every batch value. The scripts then use ~ group and skip batch adjustment. Unknown batch history cannot establish a single batch.

Run the following block first when substituting your data. For multiple batches use the actual labels, such as A, B and C. A printed formula of `~batch + group` compares groups conditional on batch. If it prints `~group`, confirm there really is only one batch. Lessons 2, 3, 4 and 6 share this rule. Batch adjustment below refers to the multi-batch example. The classifiers in lesson 5 exclude batch as a predictor.

```r
lesson("common")
meta <- read_samples(input("samples.csv"))
table(meta$batch, meta$group)
analysis_formula(meta)
```

## 1 · Can we compare these groups?

Run [01-read-qc.R](01-read-qc.R).

```r
lesson("01-read-qc")
read.csv(out("design.csv"))
head(read.csv(out("qc.csv")))
```

1. Count subjects per group in each batch. If batch A contains only controls and B only cases, the model cannot distinguish batch from group. The script stops. Revisit the study design.
2. `min_count = 10` requires at least ten counts in as many samples as the smaller group contains, across the cohort. Inspect `filter.csv` and predefine thresholds according to depth and study goals.
3. Open all pages of `qc.pdf`. PCA uses log2(CPM+1), color denotes group and shape denotes batch. Investigate atypical samples using labels, depth, alignment rate, strandedness, annotation release and processing records. Document exclusion criteria independently of plot position.

## 2 · Explain one gene with DESeq2

[02-deseq2.R](02-deseq2.R) models the raw integer counts saved in lesson 1 with a negative binomial design `~ batch + group`. The contrast is case relative to control. This input excludes TPM, FPKM, VST and rounded continuous values. For transcript-level estimates see [DESeq2 import guidance](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html).

```r
lesson("02-deseq2")
d <- read.csv(out("rna_de.csv"))
table(d$call)
head(transform(d, ratio = 2^log2FoldChange), 3)
```

In the demo, G029 has a `log2FoldChange` near −2.00. Its estimated expression in cases is about one quarter of that in controls. `baseMean` is the mean normalized count across samples, `lfcSE` is the standard error and `lower95` and `upper95` are approximate per-gene limits. `stat` is the signed Wald statistic. `pvalue` tests zero effect, and `padj` uses BH multiple-testing correction by default. Independent filtering or outlier handling can yield NA. Preserve it.

`alpha = 0.05` and `effect_cutoff = 1` screen adjusted P values and estimated effect sizes together. Testing an effect against a magnitude threshold requires a separate call such as `results(..., lfcThreshold = 1, altHypothesis = "greaterAbs")`. Review the volcano, MA, dispersion and row-standardized top-25 heatmap pages in `de.pdf`. Selection used group labels, so the heatmap cannot independently validate prediction. DESeq2 may automatically switch to local dispersion fitting for the simulation. Inspect the trend plot.

## 3 · Protein and metabolite intensities

[03-intensities.R](03-intensities.R) reads sample metadata and two intensity tables independently. For protein data alone, set `assays <- "protein"` in the script. Start after instrument QC and peak or peptide summarization.

```r
lesson("03-intensities")
head(read.csv(out("protein_de.csv")))
head(read.csv(out("metabolite_detection.csv")))
```

- Check `*_detection.csv`. Each group needs at least 75% observed values, and the remaining samples must still support the model for that row. NA values stay missing. Detection-limit censoring can bias estimates. Study detection separately if an entire group is missing. Distinguish actual zeros, undetected peaks and log2 inputs.
- Sample median centering after log2 assumes most features are stable. Compare the panels in `*_qc.pdf`. For global shifts or previously normalized inputs, review internal standards, pooled QC and injection order before choosing `center_medians`. Already logged inputs also require edits to the scale check and transformation.
- [limma](https://bioconductor.org/packages/release/bioc/html/limma.html) models batch and group, then stabilizes variances via empirical Bayes. Read `logFC`, `CI.L`, `CI.R` and `adj.P.Val`. Protein p001 has an estimated change near +1.05, or about 2.06 times the control intensity. A metabolite peak needs separate identification before assigning a molecule name.

## 4 · What do ORA, GSEA and GSVA each ask?

[04-gene-sets.R](04-gene-sets.R) follows lesson 2. The simulation defines sets in advance and includes no GO or KEGG records.

```r
lesson("04-gene-sets")
read.csv(out("ora.csv"))
read.csv(out("gsea.csv"))[, c("pathway", "NES", "padj")]
read.csv(out("gsva_de.csv"))[, c("set", "score_difference", "adj.P.Val")]
```

| Method | Input and calculation | Interpretation |
| --- | --- | --- |
| Over-representation analysis (ORA) | Upper-tail hypergeometric test for upregulated hits among features with finite padj. Set_A has 24 hits among 32 members, with 24 hits among 420 background genes | Depends on a hit threshold. Switch the hits condition to down and keep the background fixed for a downregulated analysis |
| Preranked GSEA with [fgsea](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html) | Rank genes with valid raw P values and finite signed Wald statistics. NES is the normalized enrichment score. leadingEdge lists members driving enrichment | Include genes across the full ranking. Enrichment can occur without individually significant genes. Correlation among genes can affect results |
| [GSVA](https://bioconductor.org/packages/release/bioc/vignettes/GSVA/inst/doc/GSVA.html) | Apply a Gaussian kernel to continuous VST expression, obtaining a set-by-sample matrix. Use limma to estimate the group difference with batch adjustment | `score_difference` is measured in score units. Be cautious comparing absolute scores across batches or cohorts |

Each method recalculates set sizes within its eligible background. The default range is 10–500, and this exercise needs at least two eligible sets. Check species and ID types. Duplicate set-member pairs are collapsed. Set_B has zero upregulated ORA hits yet negative GSEA enrichment, a coherent result. Set_A has GSVA adjusted P around 0.087 here. A strong ORA result cannot justify skipping multiple-testing correction.

## 5 · LASSO and linear SVM

[05-classifiers.R](05-classifiers.R) starts again from metadata and all raw counts, with at least ten independent samples per class. Using a gene list selected above would leak test labels into feature selection.

```r
lesson("05-classifiers")
read.csv(out("metrics.csv"))
w <- read.csv(out("features.csv"))
subset(w, lasso_beta != 0)
head(w, 10)
```

1. Compute log2(CPM+1) separately per sample. Stratify by class, reserve roughly a quarter for final evaluation, then use four-fold cross-validation on training rows. Fold 0 in `split.csv` denotes holdout. Estimate detection and variance filters, means and standard deviations on each training fold only.
2. For [glmnet](https://glmnet.stanford.edu/articles/glmnet.html) logistic regression set alpha=1. Higher lambda usually sets more coefficients to zero. For a linear [e1071 SVM](https://cran.r-project.org/web/packages/e1071/index.html), cost sets the misclassification penalty. Select the highest mean balanced accuracy in `cv.csv`, taking the first grid value in a tie.
3. Refit both models on all training samples and inspect `held_out.csv` once. Balanced accuracy averages sensitivity and specificity. With only eight held-out samples per class here, a 0.125 difference amounts to two predictions. An independent evaluation is needed to claim superiority.
4. `features.csv` reports standardized LASSO coefficients and absolute linear SVM weights. The demo selects three nonzero LASSO terms. The top SVM feature G370 has no planted group effect. Correlated features can substitute for each other. Resample within training data to assess selection frequency and check whether batch, center or sample origin predicts labels.

## 6 · WGCNA co-expression modules

[06-network.R](06-network.R) uses the VST matrix from lesson 2 and requires at least 20 samples. The aim is to find groups of genes varying together. No group-based differential filter selects network inputs.

```r
lesson("06-network")
read.csv(out("modules.csv"))
members <- read.csv(out("membership.csv"))
head(subset(members, module != "grey"))
```

1. For the exploratory network, remove estimated batch effects while preserving the group signal. Transpose to samples in rows and genes in columns. [WGCNA](https://cran.r-project.org/web/packages/WGCNA/index.html) checks missingness and zero variance.
2. Signed adjacency maps correlation r to `((1+r)/2)^power`. Read `powers.csv` and `network.pdf` together for fit, slope and mean connectivity. We fix power at 6 for instruction. The simulated fit R² there is about 0.008, providing little support for a scale-free interpretation. Try 4, 6 and 8 to check module stability.
3. Cluster by topological overlap using `minModuleSize = 18` and `mergeCutHeight = 0.2`. Grey marks unassigned genes. A module eigengene is its first expression principal component. Model each eigengene by group and batch, then apply BH adjustment across modules.
4. In `membership.csv`, kME measures correlation between a gene and its module eigengene. Review high absolute kME within each module. Group mean differences can themselves induce co-expression. Check within-group patterns, sensitivity and replication. Neither associations nor predictive weights establish causation.

## 7 · Connect set analysis to GO and KEGG

The optional [07-human-annotation.R](07-human-annotation.R) uses [clusterProfiler](https://bioconductor.org/packages/3.20/bioc/html/clusterProfiler.html), AnnotationDbi and org.Hs.eg.db. Run `Rscript --vanilla lab.R install 1 --optional` first. The code below samples 4,000 human IDs from the local annotation package, assigning 200 mock hits to practice GO Biological Process over-representation analysis. Its invented labels and P values have no biological interpretation.

```r
options(openomics.bulk.input = NULL)
lesson("07-human-annotation")
practice <- go_practice()
head(practice[, c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust")])
```

**For authorized human data**, run lessons 0–2 on your inputs to create `custom/rna_de.csv`. The demo G001-style IDs have no human mapping. Set `from` to ENSEMBL, SYMBOL or ENTREZID. For Ensembl, only a terminal numeric version suffix is stripped. Retain one-to-one mappings and examine the rate and distribution of unmapped or ambiguous IDs in `human_mapping.csv`.

```r
options(openomics.bulk.input = "data/bulk")
lesson("07-human-annotation")
d <- readRDS(out("expression.rds"))$de
mapped <- map_human(d, from = "ENSEMBL")
bp <- human_ora(mapped, direction = "up", database = "GO", ont = "BP")
head(bp[order(bp$p.adjust), ])
# mf <- human_ora(mapped, direction = "up", database = "GO", ont = "MF")
# cc <- human_ora(mapped, direction = "down", database = "GO", ont = "CC")
```

Filenames include ontology and direction, for example `GO_BP_up.csv`. Try `go_practice(ont = "MF")` on the mock input. BH adjustment applies within each run. If reporting multiple ontologies or directions jointly, predefine the testing family and adjustment strategy.

- `GeneRatio` reports the member fraction in the effective hit list. `BgRatio` gives the fraction in its effective background. Database coverage can change denominators. Read `Count`, `geneID` and `p.adjust` together to see if overlapping terms are driven by the same genes. Change `ont` to MF or CC for molecular function or cellular component. Record testing scope, species, package version, analysis date and [GO citation and license requirements](https://geneontology.org/docs/go-citation-policy/).
- **Optional online KEGG step**. Read the [API rules](https://www.kegg.jp/kegg/rest/) and [usage terms](https://www.kegg.jp/kegg/legal.html). The public REST API is for academic use by academic users, up to three requests per second. Non-academic users and service providers should verify applicable licenses. Enable the following line only after confirming permissions and client rate compliance. R arguments were checked locally. No online request was tested. Keep mappings, caches and third-party results local.

```r
# kegg <- human_ora(mapped, direction = "up", database = "KEGG", kegg_permitted = TRUE)
```

## Exercises and troubleshooting

- **Why can G029 decrease yet be absent from LASSO?** Differential analysis estimates one association per gene. Joint prediction allows correlated variables to share or replace predictive information.
- **What changes if `effect_cutoff` increases to 1.5?** Repeat lessons 2 and 4. Calls and ORA can change. Wald rankings should stay the same. GSEA and GSVA do not depend on this cutoff.
- **How do I test invalid inputs?** See [checks.R](checks.R). Temporary examples check that batch confounding, fractional counts and duplicate identifiers are rejected.
- **Missing `gsvaParam`**. Check `packageVersion("GSVA")` for the parameter-object API. A `%dopar% sequentially` warning indicates serial execution. If `cor` reports unused arguments, run all of lesson 6 in a fresh session so WGCNA can attach its correlation function.
- Use `citation("DESeq2")` and analogous calls for package citations. Retain input versions, filtering rules, model design, parameters, full result tables and session details. Keep individual-level data and results outside public commits.
