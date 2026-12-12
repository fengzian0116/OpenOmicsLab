# Chapter 4 · Turning GWAS summary statistics into testable hypotheses

[中文](README.md) · [Home](../README.en.md) · [SMR, HEIDI, FINEMAP, FUSION and FOCUS](external/README.en.md)

**[Reanalyze three Q4 2026 papers](papers/README.en.md)**. Download public supplements to check TWAS and colocalization overlap, developmental MR intervals and SMR with HEIDI filtering.

**New to statistical genetics?** Start with the [method guide from analogies to equations](method-guide.en.md) and learn which questions each method can answer.

**[Advanced lab · Why can the same genetic evidence fit two causal stories?](advanced.en.md)** Compare five simulated mechanisms with one command and check interval coverage over 10,000 repetitions.

Start with the question you want to answer. In this chapter you will change an allele, a covariance or a prior and watch the inference change. All samples, traits, variants and signals are synthetic. They provide no evidence about a real population.

| Question | Start here | First output to open |
|---|---|---|
| Which genetic instrument influences the estimated exposure effect most? | [Two-sample MR](01-mr.R) | `mr/leave-one-out.pdf` |
| How many tests did I plan when scanning proteins or outcomes? | [Two meanings of PWMR](02-pwmr.R) | `pwmr/proteome.csv` |
| Can one common factor describe genetic covariance across four traits? | [Genomic SEM](03-sem.R) | `sem/small-paths.csv` |
| Which variants have support in a region? Do two traits share a signal? | [SuSiE and coloc](04-region.R) | `region/region.pdf` |
| How do expression, association and fine-mapping fit together? | [External tools](external/README.en.md) | Prepare inputs separately and see that lesson for verification status |

## First run

Open a terminal at the repository root. The first command installs dependencies over the network. Use only the second if they are already installed.

```sh
Rscript --vanilla lab.R install 4
Rscript --vanilla lab.R run 4
```

In RStudio, restart R, choose the repository root as your working directory and run the equivalent commands in the Console.

```r
source("lab.R")
lab("install", 4)
lab("run", 4)
```

Look under `results/04-post-gwas/`. Rerunning replaces teaching outputs. The four core lessons run offline. Look for `checks passed` at the end. External software runs separately. The R examples below put objects in the current session, so start each lesson in a fresh session and work down the page. Blocks marked **Your data** require additional inputs and are optional.

Tested on Windows with R 4.4.1, MendelianRandomization 0.10.0, GenomicSEM 0.0.5, susieR 0.14.2 and coloc 5.1.0. Results may vary by version. See `session.txt` for your actual environment.

## 1 · Start MR with two tables

### 1.1 What does a row represent?

One SNP has an estimated association in the exposure study and another in the outcome study. The studies may involve different participants. First ask if the associations refer to the same allele. For an A/G variant, if one study reports effects per A and the other per G, reverse the sign of the outcome beta.

```r
source("04-post-gwas/01-mr.R", encoding = "UTF-8")
table(a$audit$status)
s
loo[order(loo$Q), c("omitted", "estimate", "Q", "Q_p")][1:3, ]
```

The script writes `mr/exposure.csv` and `mr/outcome.csv`, shuffling outcome rows before matching by ID. Use these files as templates. `mr/audit.csv` records the first exclusion reason or alignment status for every exposure row. Only `a$keep` goes into the model.

| Columns | Meaning and checks |
|---|---|
| `id, build, chr, pos` | Biallelic SNP ID, genome assembly, chromosome and one-based position. Require unique IDs and coordinates per table. Resolve assembly and forward-strand orientation first. |
| `ea, oa, eaf` | Effect allele, other allele and effect allele frequency. Use uppercase A/C/G/T. A swap changes EAF to 1 − EAF. |
| `beta, se` | Association per extra copy of the effect allele and its positive standard error. Both traits here are standardized continuous variables. Logistic regression requires log(OR) and its SE on the same scale. |

Of 20 candidates, 12 match and 2 are reversed. The six exclusions represent an absent variant, conflicting coordinates, a palindromic SNP, incompatible alleles, discrepant frequencies and a weak instrument. The SE of `IV3` stays unchanged when its beta flips. We conservatively exclude A/T and C/G pairs without inferring strand or finding proxies. Duplicates, multiallelic rows, missing fields, nonpositive SEs or mixed assemblies stop the run. `max_eaf_diff = .10` is an adjustable example threshold. Ancestry differences can also affect frequency.

### 1.2 Choose instruments before looking at the outcome

Write down the exposure, outcome, units, target population, sample overlap and testing plan. MR assumes that instruments predict the exposure, are independent of exposure–outcome confounders, and affect the outcome only through the exposure. Examine population structure, family effects, selection bias and horizontal pleiotropy. Approximate a single-SNP F statistic by (beta / SE)². Screening at 10 cannot establish instrument validity. Consider inflated associations in discovery studies and the joint effects of weak instruments and sample overlap.

The simulated instruments are independent by design. Real candidates often exhibit linkage disequilibrium (LD). After the preceding block, try this three-SNP exercise. Rank by absolute exposure z and skip candidates whose squared correlation with any selected instrument exceeds the threshold.

```r
panel <- x[1:3, ]
panel$beta <- c(.20, .10, .01)
R <- diag(3)
dimnames(R) <- list(panel$id, panel$id)
R[2, 1] <- R[1, 2] <- -.8
select_iv(panel, R, max_p = 5e-8, max_r2 = .001)$audit
```

The first passes. The second is removed because r² = .64. The third fails the exposure P threshold. `R` is a signed correlation matrix, with both axes in input ID order. `select_iv()` compares all pairs in a small candidate set. At genome-wide scale, use ancestry-matched LD and validated window or block-based selection, recording the window, threshold and panel version. If retaining correlated variants, choose a model that uses their correlation matrix. The independent instrument estimator in this lesson assumes you removed such dependencies.

### 1.3 Compare estimates and investigate disagreement

1. Divide each outcome association by its exposure association. With one instrument report the Wald ratio. Its first-order SE divides the outcome SE by the absolute exposure association, treating the denominator as fixed.
2. For multiple independent instruments, inverse variance weighting (IVW) fits a line through the origin. This script uses multiplicative random effects and inverse outcome variance weights. In `ivw.csv` the slope is about 0.346, with a 95% interval of 0.226 to 0.465 outcome SDs per exposure SD. The simulation uses 0.30.
3. Read `sensitivity.csv`. The weighted median is about 0.287. It generally needs valid instruments to contribute over half the weight. MR-Egger allows an intercept. Its slope assumes, among other things, independence of instrument strength and direct effects, and may suffer from error in exposure estimates. An intercept P near 0.59 cannot rule out horizontal pleiotropy.
4. Inspect heterogeneity Q, about 69.0 on 13 degrees of freedom. Leaving out `IV1` drops Q to about 22.5 and changes the slope to 0.313. The dashed line marks the full estimate. Change `direct` from 0.095 to 0, rerun and compare Q and interval widths. We know IV1 has a direct effect because we added it. In research, investigate influential instruments and report both primary and sensitivity results. Choosing instruments based on the result biases inference.

**Your data**. Keep authorized inputs in the local `private/` folder. Use the columns above and an LD matrix in exposure candidate order, with row names in the first CSV column. This example assumes a common assembly and forward-strand biallelic SNPs. Inspect both audit tables before interpreting the effect.

```r
source("04-post-gwas/mr-functions.R", encoding = "UTF-8")
xx <- read.csv("private/x.csv")
yy <- read.csv("private/y.csv")
ld <- as.matrix(read.csv("private/ld.csv", row.names = 1, check.names = FALSE))
selected <- select_iv(xx, ld)
aligned <- align_iv(selected$keep, yy, max_eaf_diff = .10, min_F = 10)
print(selected$audit)
print(table(aligned$audit$status))
estimate_mr(aligned$keep)
```

See the [MR guidelines](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384151/), [TwoSampleMR allele guide](https://mrcieu.github.io/TwoSampleMR/articles/harmonise.html), [MendelianRandomization package](https://cran.r-project.org/package=MendelianRandomization) and [STROBE-MR](https://jamanetwork.com/journals/jama/fullarticle/2785494).

## 2 · Two common meanings of PWMR

[Proteome-wide MR](https://github.com/globalbiobankmeta/multi-ancestry-pwmr) varies the protein exposure. [Phenome-wide MR](https://pmc.ncbi.nlm.nih.gov/articles/PMC12219178/) holds the exposure fixed and varies the outcome. Spell out your definition in the methods. Here they are separate designs, each with eight planned tests.

```r
source("04-post-gwas/02-pwmr.R", encoding = "UTF-8")
subset(wide_protein, k < 2)
subset(wide_outcome, p_BH < .05)
scan_mr(list(P1 = proteins$P1), list(Y = py))
```

- **Proteome**. Each protein has its own independent simulated instruments. P1 has four, with IVW around 0.402. P5 has one and a Wald estimate around −0.889. Between-instrument heterogeneity cannot be tested for P5. Both P8 instruments are weak. Keep its row with NA results. In applications distinguish cis and trans pQTLs, examine assay platform, coding effects on binding and linked signals, then assess colocalization.
- **Phenome**. Align the same nine instruments separately to each of eight outcomes. In `phenome.csv` Trait2 and Trait6 have BH-adjusted values below .05, with opposite estimated directions. Record units, cohorts and overlap per outcome. Missing variants and coding differences may change the retained set.
- **Adjustment**. `p_BH` controls the false discovery rate under independence or appropriate positive dependence conditions. `p_Bonf` controls the chance of at least one false rejection across the family. Keep failed estimates in the planned test count. Compare the last line above with P1 in the full scan. The estimate stays fixed while the adjusted value changes. Avoid splitting a family after seeing the results. If you planned all protein–outcome combinations, pass both named lists to one `scan_mr()` call to adjust over the whole grid.

To replace inputs, make each list element a table in the Section 1 format. Preselect independent instruments for each exposure and retain corresponding candidates in each outcome. Both scans repeat single-exposure MR. Estimating direct effects adjusted for other exposures requires a different design.

## 3 · Model shared genetic structure with Genomic SEM

Structural equation models can target different covariance structures. Here we model genetic covariance, accounting for uncertainty in its estimates. An ordinary phenotypic correlation matrix lacks that information.

```r
source("04-post-gwas/03-sem.R", encoding = "UTF-8")
read.csv(file.path(out, "small-fit.csv"))
read.csv(file.path(out, "large-fit.csv"))
subset(read.csv(file.path(out, "small-paths.csv")), op == "=~")
```

**Inputs**. Stage one typically applies multivariable LD score regression (LDSC) to genome-wide summary statistics. Stage two uses `S`, a 4×4 genetic covariance matrix whose diagonal contains genetic variances. Its lower triangle including the diagonal contains ten unique entries. Their sampling covariance is the 10×10 matrix `V`. We simulate both matrices and start at stage two with `GenomicSEM::usermodel()`. Preserve the jointly estimated off-diagonal entries and original ordering in real analyses. A list of individual standard errors cannot reconstruct V.

**Model**. `F1 =~ Trait1 + Trait2 + Trait3 + Trait4` loads four traits on one latent genetic factor. Fix the factor variance at one and estimate four loadings plus four residual variances. That leaves 10 − 8 = 2 degrees of freedom. Read loadings on `=~` rows and variances on self-paired `~~` rows. Trait1 has a `STD_All` loading near 0.811. Squaring gives about 0.66, the proportion of Trait1 genetic variance explained under this model. Reversing the factor sign as a whole preserves the fit.

**Misfit**. Raising the extra covariance between traits 1 and 4 from .014 to .065 increases SRMR from about .010 to .042 and reduces the chi-square P from .72 to .0042, while CFI remains near .990. A single indicator can miss local misfit. Set the perturbation to 0 and check residuals. Investigate estimation precision, data and specification when facing nonconvergence, negative residual variances or serious departures from positive definiteness. A common factor cannot establish causal direction between traits.

**Your data, stage one template, untested on real GWAS**. First run the opening block in this section to define `fit_factor` and `model`. In a fresh `private/sem/` directory create Trait1.tsv through Trait4.tsv for four quantitative traits. Include SNP, A1 (effect), A2, BETA, P and N per variant, optionally INFO and MAF. Obtain authorized SNP lists and ancestry-matched LD scores and weights using the official guide. Here both reference types share one directory and sample sizes come from per-SNP N. Inspect logs, retained SNPs, heritabilities and errors before fitting the model. Binary traits require attention to sample and population prevalence, effective sample size and scale. Avoid reusing the NA settings for them.

```r
run_ldsc <- function() {
  folder <- normalizePath("private/sem", mustWork = TRUE)
  previous <- setwd(folder)
  on.exit(setwd(previous))
  traits <- paste0("Trait", 1:4)
  files <- paste0(traits, ".tsv")
  ref <- normalizePath("reference/ld", mustWork = TRUE)
  stopifnot(all(file.exists(files)), file.exists("reference/hm3.snplist"))
  GenomicSEM::munge(files = files, hm3 = "reference/hm3.snplist",
                    trait.names = traits, N = rep(NA_real_, 4),
                    info.filter = .9, maf.filter = .01, overwrite = FALSE)
  munged <- paste0(traits, ".sumstats.gz")
  stopifnot(all(file.exists(munged)))
  GenomicSEM::ldsc(traits = munged, sample.prev = rep(NA_real_, 4),
                   population.prev = rep(NA_real_, 4), ld = ref, wld = ref,
                   trait.names = traits)
}
covs <- run_ldsc()
print(covs$S)
print(dim(covs$V))
fit_factor(covs$S, covs$V, model)
```

See [GenomicSEM software and versions](https://github.com/GenomicSEM/GenomicSEM) and its [genome-wide models guide](https://github.com/GenomicSEM/GenomicSEM/wiki/3.-Genome%E2%80%90wide-Models).

## 4 · Fine-mapping and colocalization

For regional analysis keep densely measured, quality-controlled variants and their correlation structure. Restricting the region to significant SNPs discards information that helps explain the signal.

```r
source("04-post-gwas/04-region.R", encoding = "UTF-8")
head(fine$variants[order(-fine$variants$pip), c("snp", "z", "pip")])
fine$cs
fit_region(A, R, L = 1, in_sample = TRUE)$cs
post[c("pair", "p12", "H3", "H4")]
```

### 4.1 SuSiE allocates support among correlated variants

Each simulated cohort has 1,800 samples and 72 SNPs. Trait A carries signals at v16 and v57. The script fits a marginal linear regression with an intercept for each variant. It passes z = beta / SE, sample size and the genotype correlation matrix from those same samples to `susie_rss`.

- In `variants.csv` the PIP is the posterior inclusion probability of a variant given the model and data. The PIP for v56, about .66, exceeds that of the simulated v57 signal. Correlation between neighboring variants makes a ranking alone unreliable.
- `sets.csv` reports credible sets for individual effects and their actual cumulative probability. Target coverage is .95 and minimum absolute correlation is .5. The reference run gives two groups, v15–v18 and v56–v58. The coverage refers to the set as a whole. `L = 4` caps the number of effects. Try 1 to constrain the model to at most one set. If there are no sets, examine signal strength, LD and purity requirements.
- In `diagnostic.csv` intentionally reversing the largest absolute z increases the LD consistency diagnostic s from roughly .00058 to .60. This suggests inconsistent inputs. The statistic alone cannot pinpoint a cause or supply a universal cutoff. Check variant order, counted alleles, sample source and covariate adjustment.

**Your data**. Harmonize assembly, positions, forward strand and variant membership first. Resolve palindromes. Use `snp,position,ea,oa,beta,se,n` in `region.csv` for a single region with constant sample size. In `ld-alleles.csv` provide `snp,ea,oa` in LD order, where ea is the allele counted in the genotype matrix. `ld.csv` must contain signed r with row and column names. Squared correlations lose the sign. `orient_ld` reorders and changes both row and column signs. Keep `in_sample = FALSE` for external reference LD. Consider TRUE only for matched in-sample LD, accounting for equivalent residualization when the marginal models include covariates.

```r
source("04-post-gwas/region-functions.R", encoding = "UTF-8")
d <- read.csv("private/region.csv")
coding <- read.csv("private/ld-alleles.csv")
panel <- as.matrix(read.csv("private/ld.csv", row.names = 1, check.names = FALSE))
ld <- orient_ld(d, panel, coding)
susieR::estimate_s_rss(d$beta / d$se, ld, d$n[1])
fit <- fit_region(d, ld, L = 4, coverage = .95, in_sample = FALSE)
fit$cs
```

See the [SuSiE-RSS tutorial](https://stephenslab.github.io/susieR/articles/finemapping_summary_statistics.html) and [LD diagnostics](https://stephenslab.github.io/susieR/articles/susierss_diagnostic.html).

### 4.2 Do two traits share a regional signal?

B and C share v16 with opposite effects. D has its signal at v57. The three traits come from separate simulated cohorts and each has a single regional signal, so we use `coloc.abf`. Supply SE² for `varbeta`. Use `sdY = 1` only for standardized continuous traits. Work over densely covered common variants and check signal strength in both studies.

In `coloc.csv` H0 means neither trait has a signal. H1 and H2 mean only the first or second does. H3 means two distinct variants. H4 means a shared variant. Hold single-trait prior parameters p1 and p2 at 10⁻⁴. Reducing the shared prior p12 from 10⁻⁵ to 10⁻⁷ drops B–C H4 from about .986 to .405, while B–D H3 stays near .998. Report the full hypothesis distribution and prior sensitivity. Limited information can also produce low H4. Shared variants cannot establish mediation.

Trait A has multiple effects and is excluded from the single-signal comparison. For multiple signals use aligned LD specific to each study. See [coloc data requirements](https://chr1swallace.github.io/coloc/articles/a02_data.html) and the [coloc.susie guide](https://chr1swallace.github.io/coloc/articles/a06_SuSiE.html).

## 5 · Checks, troubleshooting and reporting

```sh
Rscript --vanilla 04-post-gwas/run.R
Rscript --vanilla 04-post-gwas/tests.R
```

The first command already runs the tests. The second rechecks existing default outputs. Restore default simulation settings before running regression checks. They include a hand calculation of IVW, rejection of duplicate IDs, mixed assemblies, nonpositive SEs, shuffled LD or invalid diagonal entries, plus checks on multiplicity and posterior probability sums.

- Our installation reported 23 `replacing previous import` warnings while loading GenomicSEM. These involve name conflicts inside the package namespace. Read `warnings()` for additional messages, especially nonconvergence or nonpositive definite matrices.
- For LD order or ID errors, check both axes and the allele table. Read with `check.names = FALSE` to preserve names. Overwriting labels alone can hide misalignment.
- Record population, overlap, genome assembly, scale, reference panel, row counts before and after selection, models and priors, intervals, sensitivity analyses, failures and software versions. Third-party software and data retain their original terms. Keep restricted inputs and identifiable data out of uploads.

Continue with [SMR / HEIDI, FINEMAP, FUSION, FOCUS](external/README.en.md).
