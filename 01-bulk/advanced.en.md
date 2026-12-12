# 01 advanced lab · How can cross-validation score 87% with no signal?

[中文](advanced.md) · [Back to the introductory lessons](README.en.md) · [Complete bilingual script](advanced.R)

**Make a prediction before running the code.** You have 120 independent people, 1,800 random features each and randomly assigned groups. Keep the 24 features with the largest standardized differences between groups, then evaluate a classifier by five-fold cross-validation. What accuracy do you expect?

Compare two routes on identical samples, folds and classifiers. One change isolates a common mistake. **Who gets to see the validation labels during feature selection?** All inputs are simulated locally. This lab requires only base R and runs independently of the introductory analyses.

## First run

From the repository root, run `Rscript --vanilla 01-bulk/advanced.R` in a terminal. To continue the experiments interactively, use the following lines in a fresh R session instead.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
source("01-bulk/advanced.R", encoding = "UTF-8")
round(colMeans(null[, -1]), 3)
read.csv(path("null_gap.csv"))
```

Open the left panel of `results/advanced/01-bulk/validation.pdf`. Balanced accuracy on the vertical axis averages sensitivity and specificity. The dashed line marks chance performance. Each box covers 30 independently simulated null experiments. These are the default results on R 4.4.1.

| No-signal experiment | When selection happens | Mean balanced accuracy |
| --- | --- | ---: |
| `leaky_cv` deliberate mistake | All development labels contribute before folding | 0.867 |
| `foldwise_cv` | Only the training people within each fold contribute | 0.493 |
| `external` new people | Lock features, weights and threshold after training, then generate 300 independent people | 0.499 |

**Why can a classifier appear to predict random labels?** Among 1,800 random features, some align with these 120 labels by chance. Using all labels to choose features lets the list carry information from 24 validation participants per fold, even if fitting excludes those people. Compare `full_panel` and `panels[[f]]` inside `develop()`. Both branches fit weights on training rows. Only the second repeats selection inside the fold.

**Check the arithmetic.** In the separate signal experiment below, site B has 80 correct predictions among 100 positives and 171 among 200 negatives. Balanced accuracy is (0.80 + 0.855) / 2 = 0.8275. Raw accuracy is 251 / 300, giving the larger negative group more influence. Verify these counts directly.

```r
pred <- read.csv(path("external_predictions.csv"))
with(subset(pred, startsWith(id, "B-")), table(truth = y, prediction = predicted))
read.csv(path("summary.csv"))
```

## Beginner experiment · Same model, different instrument

For a separate signal experiment generate development cohort A. Cases have a mean shift of 0.85 in the first eight features, with noise SD 1. After development on 120 people in A, the script serializes the model as `frozen.rds` before generating two independent evaluation cohorts. B uses the original measurement process. C adds 1.1 to the first eight features for everyone, simulating an instrument offset. Each has 100 positives and 200 negatives. Read the right panel alongside `summary.csv`.

| Evaluation | Sensitivity | Specificity | Balanced accuracy |
| --- | ---: | ---: | ---: |
| A, screening everyone first, biased demonstration | 0.933 | 0.900 | 0.9167 |
| A, foldwise screening | 0.717 | 0.750 | 0.7333 |
| B, independent evaluation | 0.800 | 0.855 | 0.8275 |
| C, independent evaluation after offset | 1.000 | 0.145 | 0.5725 |

The model correctly classified every positive at C, yet mislabeled 171 of 200 negatives. A shift toward positive scores can do this with a fixed threshold. Sites B and C also sampled different people. To isolate the offset, keep the random seed fixed for another synthetic cohort D and vary only the offset. This paired sensitivity exercise reuses the same simulated people across all four columns.

```r
offsets <- c(0, .4, .8, 1.2)
stress <- sapply(offsets, function(offset) {
  d <- cohort("D", 1707, 100, 200, effect, offset)
  metrics(d$y, predict_margin(locked, d$x))
})
colnames(stress) <- offsets
round(stress, 3)
```

With defaults specificity falls from 0.855 to 0.070. Change `offsets` to `c(-1.2, -.8, -.4, 0)`. Predict which metric will fall before running it. If labels from a site guide a threshold change, that site has participated in development. Obtain another independent evaluation.

## Research audit · Four choices that change the conclusion

### 1. Selection belongs to the model

Divide the absolute difference in group means by the feature SD across training rows and take the top 24. For one selected feature with group means a and b, training SD s and a new value x, the score contribution is `(x - (a+b)/2) * (b-a) / s^2`. Sum contributions and call a nonnegative score positive. This is nearest-centroid classification in standardized space. The margin has no probability interpretation.

`frozen.rds` stores feature IDs, midpoints, scales, weights, threshold and training IDs. `predict_margin()` aligns columns by name without needing labels, means or variances from the validation cohort. Each five-fold fit trains on 96 people. Final development uses 120. Different training sizes and sampling variability allow a single B estimate to exceed internal performance.

Here k is prespecified. To select k, LASSO lambda or SVM cost using performance, use inner folds within each outer training fold. Refit imputation, scaling and screening in the inner loop. Reserve outer assessment rows for scoring. Keep repeated samples from one donor together. To study transport to new centers, consider holding out whole centers.

### 2. What varies inside an interval?

In `summary.csv`, resample people with replacement within each true class of the external cohort 1,000 times. Take the 2.5th and 97.5th percentiles of balanced accuracy. Site B gives about 0.783–0.873. Conditioning on the frozen model excludes retraining variability and uncertainty about future instrument shifts. CV intervals stay blank because training rows overlap across folds.

At C all 100 positive participants are correct. Resampling these people cannot generate a false negative, so the percentile interval may be too narrow. In `conservative_intervals.csv`, compute exact 97.5% binomial intervals for sensitivity and specificity separately. Bonferroni gives at least 95% simultaneous coverage within each site. Average corresponding endpoints for a conservative balanced accuracy interval. At C it is about 0.525–0.605. This assumes independent, identically distributed binary decisions within class. Clustered studies need resampling and inference at an appropriate independent unit.

### 3. Audit impressive performance against known truth

`selection.csv` records the ground truth and fold selection frequency for every feature. With defaults all eight signals are selected, but 24 slots also admit 16 null features to the frozen model. Training rows overlap, so fold counts cannot stand in for independent replications.

```r
with(read.csv(path("selection.csv")), table(planted, in_frozen))
q <- read.csv(path("null_repeats.csv"))
gap <- q$leaky_cv - q$foldwise_cv
c(mean_gap = mean(gap), mcse = sd(gap)/sqrt(length(gap)))
```

Compare the two routes within each null experiment. The average gap is about 0.373 with Monte Carlo SE about 0.011. This quantifies simulation precision under this generator. It cannot establish a universal 37-point bias in real studies. Try changing `p` or `k` near the top, one at a time. Save earlier outputs before rerunning. `settings.csv` and `session.txt` record parameters and environment.

### 4. Test that invalid inputs fail

The script checks four specific failure reasons and verifies that reordering columns preserves scores. These commands should return `participant_overlap` and `missing_feature`. Investigate if they return predictions.

```r
tryCatch(predict_margin(locked, discovery$x), error = conditionMessage)
one_missing <- site_b$x[, colnames(site_b$x) != locked$features[1]]
tryCatch(predict_margin(locked, one_missing), error = conditionMessage)
```

Other tests reject nonfinite input and single-class evaluation. Distinct IDs rule out obvious duplicates only. For real cohorts, investigate aliases, relatedness and specimen provenance.

**A defensible conclusion.** Under the specified simulation, selecting on all participants inflated internal estimates. The locked classifier retained some discrimination in independent data measured the same way, but specificity fell sharply after an instrument shift. This exercise cannot establish diagnostic utility or causal mechanisms for selected features.

## Teaching ideas and primary research

- [scikit-learn common pitfalls](https://github.com/scikit-learn/scikit-learn/blob/main/doc/common_pitfalls.rst) motivates checking selection leakage under a null signal. This exercise adds paired repetitions, new cohorts and measurement shifts.
- [tidymodels rsample tutorial](https://github.com/tidymodels/rsample/blob/main/vignettes/Common_Patterns.Rmd) covers data splitting and resampling. Here we retain participant-level assessment predictions for independent recalculation.
- [Tidy Modeling with R on workflows](https://github.com/tidymodels/TMwR/blob/main/07-the-model-workflow.Rmd) discusses evaluating the entire modeling process. We explicitly store each learned quantity using base R.
- [Ambroise and McLachlan, PNAS, 2002](https://pubmed.ncbi.nlm.nih.gov/11983868/) examined selection bias in gene expression classification.

The scripts, prose, simulations and plots are original. The links above provide further reading.
