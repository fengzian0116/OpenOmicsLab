# How are variants, expression and a trait related at one locus?

[中文](README.md) · [Back to part 4](../README.en.md)

Open a terminal at the repository root. This lab runs independently of the main part 4 workflow. Substitute your Rscript path if needed. **Start with the preparation script**, which works offline with base R.

```sh
Rscript --vanilla 04-post-gwas/external/prepare.R
```

[prepare.R](prepare.R) simulates 24 variants. The GWAS and in-sample LD use 1,200 individuals. A separate sample of 800 supplies molecular associations. Both traits depend on `sim009`. The phenotype equation contains no effect of the molecular trait. Remember this when interpreting the results. All files appear under `results/04-post-gwas/external/`.

| Question | Method and inputs | Verification |
|---|---|---|
| Are the genetic associations of a probe and trait compatible? | SMR + HEIDI using GWAS, QTL and LD | Ran SMR 1.3.1 on Windows |
| Is predicted expression associated with the trait? | FUSION using signed GWAS Z, weights and LD | Ran upstream code and checked independently in R |
| Which variants might explain regional association? | FINEMAP using marginal effects, standard errors and LD | Generated and read back inputs. External command untested |
| Which correlated models might explain the TWAS signal? | FOCUS using harmonized GWAS, model database and LD | Separate environment and data template, untested |

## 1 · SMR and HEIDI

Choose a release compatible with your platform and permitted use from [Yang Lab](https://yanglab.westlake.edu.cn/software/smr/index.html). Put the executable on PATH or replace `smr` with its full path. Use `& "path"` for a quoted program path in PowerShell. Compare the headers of `exposure.txt` and `trait.ma`. The first has associations of one probe with multiple variants. The second has one row per variant. Both `freq` and `b` refer to A1. For an odds ratio, obtain log(OR) and its standard error on the corresponding scale.

```sh
cd results/04-post-gwas/external
smr --qfile exposure.txt --add-n 800 --make-besd --out qtl
smr --bfile panel.1 --beqtl-summary qtl --gwas-summary trait.ma --out shared
cd ../../..
Rscript --vanilla 04-post-gwas/external/check.R smr
```

1. The converter records a QTL sample size of 800 and produces `.besd`, `.epi` and `.esi` files with a common prefix. Keep both indices in their original order. Pass the prefix `panel.1` for the [PLINK](https://www.cog-genomics.org/plink/1.9/formats) trio without the `.bed` suffix.
2. Check the log for 24 retained SNPs before opening `shared.smr`. The top instrument is sim009. The effect ratio `b_SMR` is about 0.3619 / 0.6341 = 0.571 with `p_SMR` near 1.01 × 10⁻¹¹. Account for all tested probes in real studies.
3. HEIDI uses 14 variants with `p_HEIDI` near 0.425. There is little evidence of heterogeneity. Horizontal pleiotropy and limited power remain possible. The simulation shows why passing common filters cannot establish expression-mediated causality.
4. For empty output check genome build, allele frequencies, cis window and strong QTL availability in order. If `p_HEIDI = NA`, inspect the number of usable variants and LD filters. Treat the test as unavailable. Changing `--peqtl-smr` changes probe eligibility. Prespecify and report this choice. See the [option reference](https://yanglab.westlake.edu.cn/software/smr/download.html).

## 2 · Three FUSION predictors

See the [pinned upstream source](https://github.com/gusevlab/fusion_twas/tree/9346c1222bffbb34499fa7a8e23c1b701b55cb05) and [method guide](https://gusevlab.org/projects/fusion/). The first shell command downloads two source files and the license at that revision, verifies SHA-256 and stores them in the ignored `local/fusion/` directory. Review them before the next command. Only load trusted R workspaces and weight files.

```r
# R console / R 控制台
need <- setdiff(c("here", "optparse", "digest"), rownames(installed.packages()))
if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")
```

```sh
Rscript --vanilla 04-post-gwas/external/fetch-fusion.R
Rscript --vanilla 04-post-gwas/external/fusion.R
Rscript --vanilla 04-post-gwas/external/check.R fusion
```

- [fusion.R](fusion.R) starts a separate process in the upstream directory. `trait.sumstats` contains SNP, A1, A2 and Z. `toy.pos` lists three models and their files. The `--ref_ld_chr` prefix ends in `panel.` because the program appends the chromosome number. For missing `utils` or `panel.1.bed` check the working directory and prefix.
- After allele alignment, let w denote weights, z SNP statistics and R the signed correlation matrix. The score is `sum(w * z) / sqrt(t(w) %*% R %*% w)`. Compare the independent `expected.tsv` with the official `twas.tsv`. The TWAS.Z values are about 8.41, 8.40 and 2.79. The check allows for rounding to three significant digits.
- ToyA and ToyB have correlation 0.9988 in `predictor-correlation.tsv`. Counting them as independent hits would overstate the evidence. `--force_model toy` selects fixed teaching weights only. CV fields are empty and the HSQ placeholder is uninterpretable. Replace them with licensed, validated tissue models for real work, remove that flag, and check prediction performance, overlapping SNPs, the fraction of imputed Z values and multiple testing across models.

## 3 · FINEMAP variant fine-mapping

We interpret FINMAP as the [FINEMAP 1.4 series](https://christianbenner.com/). Review the download page for license and platform terms. This example assumes a Unix executable named `finemap`. On Windows open the project in Linux or WSL. Consult the installed version's help for options and required file extensions.

```sh
cd results/04-post-gwas/external
finemap --sss --in-files toy.master --n-causal-snps 2 --log
cd ../../..
Rscript --vanilla 04-post-gwas/external/check.R finemap
```

1. Each line of `toy.master` represents one region. Semicolons separate fields and paths are relative to the working directory. The GWAS provides `n_samples=1200`. In `toy.z`, maf is the smaller allele frequency. The headerless `toy.ld` follows `ld-order.tsv` on both axes. Use signed r. Squaring loses orientation. Flipping an effect allele requires flipping its effect, its row and its column of LD together.
2. `--sss` searches configurations. `--n-causal-snps 2` sets an upper bound. Check the log and convergence, then inspect prob in `.snp` for marginal posterior inclusion probability, `.config` for configuration probabilities and `.cred*` for credible sets. With multiple signals the sum of inclusion probabilities can exceed one. [check.R](check.R) checks only output IDs and probability ranges.
3. Exercise. Duplicate the master file, change every output prefix and repeat with a bound of one. Use the SuSiE lesson to interpret sets. Check priors, bounds, sample and LD if the lists change. The two labs simulate different datasets, so do not compare IDs or probabilities directly. Use the planted variant for evaluation and avoid tuning thresholds to recover it.

## 4 · FOCUS gene fine-mapping

Use the [maintained FOCUS / MA-FOCUS project](https://github.com/mancusolab/ma-focus) in a dedicated Python environment with versions compatible with upstream instructions. Obtain authorized example data through the upstream guide. The following **filename template** assumes matching GRCh38 European-ancestry input on chromosome 22. Neither our artificial weight files nor a FUSION output table can be used as direct inputs here.

```sh
git clone https://github.com/mancusolab/ma-focus.git local/ma-focus
git -C local/ma-focus checkout f3a38fd70e7fa3f3c43a05c641201fdc45f1ab46
python -m pip install ./local/ma-focus
focus finemap --help
focus finemap private/study.tsv.gz private/ld.22 private/weights.db --chr 22 --locations 38:EUR --prior-prob gencode38 --credible-level 0.90 --out results/04-post-gwas/external/study
```

1. `study.tsv.gz` is a munged GWAS file. Check `focus munge --help` and verify chromosome, position, SNP, A1/A2, signed Z, sample size and P. `ld.22` is a PLINK prefix and `weights.db` a compatible model database. `38:EUR` selects partitions and `gencode38` sets a prior option. Changing build or population requires compatible partitions, LD, coordinates and weights.
2. Check the log for regions, available models, missing variants and exclusions before opening `study.focus.tsv`. Compare model and tissue IDs, TWAS Z, posterior inclusion probabilities and membership in the 90% credible set. Record support for the null model when available. Correlated predictors can split posterior support. A top rank cannot establish causality.
3. Exercise. Use a fresh output prefix and repeat at 0.95. Hold other inputs constant and explain changes in set membership. For empty output first check that significant SNPs lie inside the region, models cover the locus and variant IDs agree. Empty data after filtering provide no effect estimate.

**Record for replication** the commands, versions, input sources and permissions, build, sample size, LD ancestry, allele alignment log, testing burden and sensitivity analyses. Share only material with explicit redistribution rights.
