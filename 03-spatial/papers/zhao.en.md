# 03 · How similar are two maps with different colors?

[中文](zhao.md) · [Setup](README.en.md) · [Zhao et al.](https://www.nature.com/articles/s41467-026-78923-w) · [Author repository](https://github.com/Williamzcy0929/L-STAR/tree/f1ee09c736ccdc5cc52031a56cd45d31495b7fc6) · [Run the analysis](case3.R)

*Nature Communications*, first online 2026-11-03, [DOI](https://doi.org/10.1038/s41467-026-78923-w). The authors use a vision-language model to compare spatial partitions, then derive consensus clusters from highly ranked methods. We reconstruct the evaluation from four main and eleven supplementary workbooks in the [Source Data archive](https://pmc-oa-opendata.s3.amazonaws.com/PMC13848832.1/41467_2026_78923_MOESM6_ESM.zip). The code reads tables locally. No API keys, paid inference or transmission of tissue data are required.

## Step 1 · Compare classmates before colors

A teacher groups students by interest and calls the groups A, B and C. An assistant uses red, yellow and blue. Their assignments could be identical even if none of the names match. Pick two students. Do both lists put them together? Considering all pairs avoids the naming problem.

```r
source("03-spatial/papers/star-labels.R", encoding = "UTF-8")
truth <- c("A", "A", "B", "B")
partition_scores(truth, c(9, 9, 7, 7))
partition_scores(truth, c(9, 7, 9, 7))
```

The first partition scores 1 across the board. The second splits both groups and gives ARI = −0.5. Agreement can fall below chance with fixed cluster sizes. Keep the negative value. Follow the [independent formulas](star-labels.R).

| Method | Intuition | Definition and check |
|---|---|---|
| Adjusted Rand index (ARI) | How often do two lists group the same pair? | Each cell of size m in the contingency table contributes m(m−1)/2 jointly grouped pairs. Derive expected overlap from row and column margins. Subtract the expectation from the observed overlap and divide by the mean within-group pair count across lists minus the expectation |
| Mutual information (MI) | How much less uncertain are you about the teacher's list after seeing the assistant's? | Sum each joint probability times the logarithm of its ratio to the product of marginal probabilities. Ignore zero cells. Finer partitions can increase MI |
| Normalized MI (NMI) | Express information gained as a fraction | Use the larger label entropy as in [aricode](https://cran.r-project.org/web/packages/aricode/refman/aricode.html). `NMI_mean` uses the arithmetic mean instead. Keep definitions aligned across methods |
| Adjusted MI (AMI) | Deduct information expected by chance | Each cell count follows a hypergeometric distribution with fixed margins. Sum the probability-weighted contributions to get expected MI, E. The script computes (MI−E)/(larger entropy−E) and also saves the mean-entropy variant |

## Step 2 · Rebuild Figs. 4, 5 and 6c from labels

```r
source("03-spatial/papers/case3.R", encoding = "UTF-8")
p <- "results/03-papers/case3"
load_table <- function(name) read.csv(file.path(p, name), na.strings = "")
a <- load_table("partition_scores.csv")
subset(a, (panel == 4 & subset == "annotated") | (panel == 5 & subset == "all"))
load_table("normalization_check.csv")
```

Open `domains_4.pdf` and `domains_5.pdf`. Colors encode labels within each panel. Compare boundaries across panels. The two author-selected windows in each workbook define the original coordinate bounds for the local scores in `upper` and `lower`. These windows share observations with the full map and cannot serve as independent validation sets.

| Dataset and rule | Sites | L-STAR ARI | GraphST ARI | Spatial_MGCN ARI |
|---|---:|---:|---:|---:|
| Human cortex, annotated sites | 3,611 | 0.60724 | 0.63267 | 0.55606 |
| Mouse embryo SeqFISH, retain low-quality class | 19,416 | 0.45810 | 0.29446 | 0.45359 |

Why start with 3,611 of 3,639 cortical sites? Fig. 4 contains 28 literal `"NA"` labels. Treating them as one class gives an L-STAR ARI of 0.60655. Treating them as unlabelled leaves 3,611 sites. In the mouse example, `Low quality` is a named class of 1,645 sites. Removing it raises the L-STAR ARI to 0.51265.

**Check the convention.** The paper linearly normalizes scores to 0–1 within each dataset. Site labels are available for only three methods, so we cannot recover the raw extrema across all methods. Positive linear transformations preserve relative spacing. Take these three methods and rescale the raw scores and the normalized scores in Fig. 3b and Supplementary Figs. 3c/d separately using `(value−minimum)/(maximum−minimum)`. The six maximum differences are all below 10⁻⁷ with the rules above. Keeping unlabelled human sites or dropping the mouse low-quality class fails the check. This identifies a compatible convention without uniquely recovering every preprocessing decision.

With `mclust` and `aricode` installed, the script verifies the independent formulas against both packages. On the annotated human data, maximum-entropy AMI is about 0.7180 for L-STAR and 0.7144 for GraphST. Mean-entropy AMI gives 0.7284 and 0.7305, reversing the order. Specify the formula and software version before comparing methods.

## Step 3 · Two apparently conflicting P values in Fig. 3

**Intuition.** Six contests each produce a shortlist. A hit means the true champion appears in the first k names. Shuffling the lists 5,000 times lets us ask how precisely we know the average random performance, or how often random rankings equal or beat the observed result. These questions use different denominators.

```r
load_table("recall.csv")[c("k","hits","observed","permuted","log10_p","upper_tail")]
head(load_table("methods.csv"), 3)
load_table("leave_one_out.csv")
```

1. The published recalls imply 1, 2, 4, 5 and 6 hits for k from 1 to 5. For each k the original analysis uses a two-sided one-sample t test of the 5,000 shuffled recalls against the observed recall. Recompute means, t values, 95% intervals and P values. `pt(..., log.p = TRUE)` avoids underflow. The base-10 log P at k = 1 is about −468.33.
2. For the chance of matching or exceeding the observation, count the b random results at least as good. The empirical upper tail (b+1)/(5000+1) is about 0.410 at k = 1 and 0.005 at k = 5. These are descriptive comparisons for each k. More shuffles improve Monte Carlo precision. There are still six datasets. An extremely small t-test P cannot establish equally strong generalization to future studies.
3. Equal weighting across the 6 × 15 scores in Fig. 3b gives 0.95990 for L-STAR and 0.85831 for BayesSpace. Fig. 3c uses dense ranks such as 1, 2, 2, 3. All 90 rankings agree. Competition ranks such as 1, 2, 2, 4 change 46 rows. Dropping any one dataset leaves L-STAR first on the remaining mean score. This describes sensitivity on these tasks.

## Step 4 · Fig. 6 and the supplementary analyses

Fig. 6b measures annotation similarity using the cosine between text embeddings. Like comparing arrows by direction, their lengths cancel. Related names cannot establish anatomical boundary accuracy. The authors provide domain scores and shuffled means. Averaging 71 domains directly gives 0.53517. First averaging within each dataset and giving five datasets equal weight recovers 0.55726. All 10,000 random means fall below the observation. The plus-one upper tail is 1/10,001. This rechecks the published draws without fitting a text model.

The [supplementary script](star-supplement.R) separates new checks from published inputs.

| Panels | Outputs and interpretation |
|---|---|
| S1–3, S7 | `additional_benchmarks.csv` and `additional_recall.csv` recalculate means, ranks or recall for model selection, k, AMI/NMI and cost-effective mode. S2 has the largest mean at k = 5 among five settings. Using the same tasks for tuning and evaluation can be optimistic |
| Fig. 6a, S4–6 | `keywords.csv` matches the 120 main-panel proportions to the extended table. `historical_cost.csv` gives 3.6901 and 0.2724 USD, 2.122 and 0.088 hours. The text reports about 3.70 and 0.29 USD, 2.12 and 0.10 hours. Complete billing records are unavailable. Keep the difference and avoid using these historical costs as current prices |
| S8–11 | `robustness_by_dataset.csv` summarizes palette changes, rank comparisons and co-assignment. Thirty runs form 435 pairs that share runs. `difference_interval.csv` recomputes a mean of −0.0481 from six differences, with 95% interval −0.1201 to 0.0240 and two-sided P = 0.1469 |

## Figure map and remaining inputs

- **Figs. 1–2** describe the strategy. The [upstream implementation](https://github.com/Williamzcy0929/L-STAR) documents comparisons, voting and consensus. We do not send inputs to an external model, rerun selection or generate annotations.
- **Figs. 3–5** cover reported recall, random draws, rankings and site labels for two maps. The paper states that some initial assignments came directly from the original benchmark team. The preprocessed [DLPFC](https://doi.org/10.6084/m9.figshare.28200299.v1) and [SeqFISH](https://doi.org/10.6084/m9.figshare.28195694.v1) inputs do not guarantee all intermediate outputs. A full rerun requires labels, versions, rankings and model records across the remaining datasets.
- **Fig. 6** checks keywords, the permutation tail and cortical labels. `labels_crosswalk.csv` cross-tabulates references and predicted names. Regenerating similarities requires prompts, models and the embedding environment. Semantic agreement and biological accuracy are separate questions.

**Exercise**　Before inspecting a held-out dataset, specify the metric, missing-label rule, candidate k values and independent test data. Once you have seen the results, call further analyses retrospective sensitivity checks.
