# Advanced experiment · Do 1,200 cells count as 1,200 replicates?

[中文](advanced.md) · [Single-cell basics](README.en.md) · [Local 10X analysis](CUSTOM.en.md) · [Full script](advanced.R)

You want to compare a cell-type score between two groups of people. Design A samples 150 cells from each of eight people. Design B samples 30 cells from each of 40 people. Both groups are equally sized. **If there is no true difference, which analysis will often raise false alarms?** Write down a prediction.

## Run in one step

Open R at the repository root and paste this block. Only base R and its standard packages are needed. You can run this before installing Seurat. Repeated runs replace teaching files of the same name.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
source("02-single-cell/advanced.R", encoding = "UTF-8")
path <- "results/advanced/02-single-cell"
read_result <- function(name) read.csv(file.path(path, name))
read_result("worked-test.csv")
read_result("rates.csv")
```

Alternatively, run `Rscript --vanilla 02-single-cell/advanced.R` in a terminal. Open `replication.pdf` in the results directory. Each faint point on the left is a cell. Each diamond represents one donor’s mean. The dashed orange line on the right marks the 5% target false-positive rate under the null.

## 1 · Reconstruct the first experiment

Every row in `cells.csv` carries a synthetic continuous score. The model adds a group effect, an offset shared by all cells of a donor and independent cell noise. The first experiment sets the group effect to zero. Donors still differ, so cells from the same person are correlated.

```r
x <- read_result("cells.csv")
with(x, table(donor, group))
a <- aggregate(score ~ donor + group, data = x, FUN = mean)
print(a)
with(a, t.test(score[group == "case"], score[group == "control"], var.equal = TRUE))
```

Confirm that `donors.csv` gives the same eight means. Both rows in `worked-test.csv` estimate case minus control at about −0.069. Equal cell numbers per person make the weights coincide. The naive cell calculation gives a standard error of 0.066 and 1,198 degrees of freedom. Using donors gives 0.502 and six degrees of freedom. Neither test rejected in this particular experiment. One example cannot tell us how often a procedure fails.

Counting correlated observations from the same person as independent replicates is **pseudoreplication**. We use an equal-variance, two-sided t test because the simulator sets equal variances in both groups. With unequal cell numbers, a cell-level comparison would also give more weight to people contributing more cells and could change the estimated difference itself.

## 2 · Judge the methods across 5,000 experiments

For each scenario, generate 1,000 independent cohorts and their cells. Each experiment gets two tests on the same data. `rejection_rate` is the fraction with p below 0.05. These are the default seeded results from R 4.4.1.

| Scenario | Donors per group | Cells per person | Naive cell test | Donor test |
|---|---:|---:|---:|---:|
| Null, no shared offset | 4 | 150 | 4.6% | 4.7% |
| Null, shared offset | 4 | 150 | 75.2% | 5.6% |
| Null, shared offset | 20 | 30 | 54.2% | 5.8% |
| Shift 0.60, shared offset | 4 | 150 | 90.7% | 17.4% |
| Shift 0.60, shared offset | 20 | 30 | 98.6% | 77.2% |

For the first three rows, rejection rates estimate the false-positive probability for one test. The first row switches off the shared offset as a negative control. Both methods are near 5%. Adding donor variation in row two makes the naive test frequently confuse variation across people with group differences. The last two rows contain a real signal. Donor-level detection rises from 17.4% to 77.2%. The naive test’s high rejection rate under the null undermines any claim of superior detection.

`MCSE` is the Monte Carlo standard error, approximately `sqrt(p * (1 - p) / B)`. The 5.6% donor result has a simulation standard error of about 0.73 percentage points. These percentages depend on this model. They cannot estimate a real project’s power or genome-wide FDR.

## 3 · Why does donor variation persist as cell counts rise?

Let `ICC` be the within-donor correlation and `m` the number of cells per donor. For this balanced random-intercept model the following identities apply.

```r
tau <- 0.65
sigma <- 1
m <- c(30, 150, 1500)
ICC <- tau^2 / (tau^2 + sigma^2)
data.frame(m, donor_mean_variance = tau^2 + sigma^2 / m,
           design_effect = 1 + (m - 1) * ICC)
```

Only the cell-noise term in `donor_mean_variance` decreases as `m` rises. The `design_effect` compares true group-mean variance with the theoretical variance under independent cells having the same marginal variance. At the default ICC of about 0.297, the design effect is about 45.3 for 150 cells per donor. This is a variance ratio. Never multiply a p-value by it.

**Try a change** Set `n_per_arm` near the top of the script to `c(6L, 12L)` while retaining 1,200 cells. This gives 100 or 50 cells per donor. Increasing `B` to 4,000 approximately halves MCSE at a fixed rejection probability. Save the previous `rates.csv` before rerunning. This exercise leaves out rare cell recovery, library costs and QC failures, all important for recruitment decisions.

## 4 · Return to real data

`rejected-inputs.csv` records three intentional failures. Duplicate cell IDs suggest a join problem. A donor in both groups may indicate pairing, requiring separate donor-by-condition summaries and explicit paired modeling. One donor per arm cannot estimate within-group population variability. More cells from that person cannot supply independent replication.

This lesson isolates a single continuous score. For [UMI differential expression](04-pseudobulk.R), sum raw counts within a cell type for each donor and model library size, dispersion and relevant covariates using count methods. Define the multiple-testing family across features and cell types.

## Further reading on GitHub

- [Satija Lab · Seurat differential expression](https://github.com/satijalab/seurat/blob/main/vignettes/de_vignette.Rmd) contrasts individual-cell tests with sample-level aggregation. Track the change in the unit of inference.
- [Harvard Chan Bioinformatics Core · Pseudobulk tutorial](https://github.com/hbctraining/Pseudobulk-for-scRNAseq/blob/18c06cfef4a91c870e1cf39aedf8e3d082e4f937/lessons/03_pseudobulk_DESeq2.md) connects donor, condition and cell-type metadata to count columns.

The score simulation, comparisons and plots here are generated independently by this repository’s script.
