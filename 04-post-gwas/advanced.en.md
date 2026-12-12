# If MR and colocalization agree, does X cause Y?

[中文](advanced.md) · [Chapter 4](README.en.md) · [Full R code](advanced.R)

Imagine a regional MR ratio of 0.54 with an interval entirely above zero and a posterior probability of 99.97% for a shared variant. What evidence would you still need before writing that changing X will change Y?

## Three steps for a first run

1. Run the command below at the repository root. Only base R and the chapter's coloc package are needed. If missing, run `install.packages("coloc")` in R.
2. Open the first page of `results/advanced/04-post-gwas/evidence.pdf`. Cover the row labels and find the two hardest rows to distinguish. The left panel shows one instrument's ratio with a 95% confidence set. The right panel uses all 42 variants in the region.
3. Compare `start-here.csv` with `answer-key.csv` in the same directory. One reports estimated evidence and the other records the simulation mechanism. Rerunning replaces these teaching outputs.

```sh
Rscript --vanilla 04-post-gwas/advanced.R
```

Alternatively, run this in the RStudio Console to inspect the more distant linked signal.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
source("04-post-gwas/advanced.R", encoding = "UTF-8")
path <- "results/advanced/04-post-gwas"
d <- read.csv(file.path(path, "evidence.csv"))
subset(d, scenario == "linked_far", c(n_y, p12, wald, H1, H3, H4))
```

### One-minute exercise

Open [advanced.R](advanced.R) and change `near_gap <- 1L` to `near_gap <- 7L` near the top. Save and rerun. This moves only the variant affecting Y in `linked_near` from one to seven indices away from the instrument. Predict whether H4 or the ratio will change more. Restore 1 and rerun when done.

<details>
<summary>Reveal the reference answer</summary>

With 4,000 outcome samples and p12 = 10⁻⁵, the LD correlation drops from about .974 to .837. The Wald ratio falls from .530 to .462, while H4 falls from .999 to .204. Neither run has a causal path from X to Y. Distance changes the correlation structure in this simulation. It does not uniquely determine LD on real chromosomes.

</details>

## Experiment A · Different mechanisms, similar evidence

The genotypes are correlated diploid dosages. Independent cohorts supply 2,600 exposure samples and 4,000 outcome samples. The script prespecifies v14 as the only instrument before inspecting any associations. Each trait has at most one genetic signal in the region. Both continuous traits have population SD one. Regression coefficients are per extra copy of the counted allele.

| Mechanism | True change in Y for a unit intervention on X | Wald ratio and 95% confidence set | Regional evidence at p12 = 10⁻⁵ |
|---|---:|---|---|
| mediated, through X | 0.5 | 0.543 [0.437, 0.662] | H4 ≈ .9997 |
| pleiotropic, horizontal pleiotropy | 0 | 0.543 [0.437, 0.662] | H4 ≈ .9997 |
| linked_near, neighboring v15 affects Y | 0 | 0.530 [0.425, 0.648] | H4 ≈ .9988 |
| linked_far, v23 affects Y | 0 | 0.443 [0.341, 0.555] | H3 ≈ .9934 |
| null, only noise in Y | 0 | 0.067 [−0.028, 0.163] | H1 ≈ .963 |

These values are from one fixed-seed simulation. H0 means neither trait has a signal, H1 only X, H2 only Y, H3 both with distinct variants and H4 both with a shared variant. Reporting all five helps distinguish insufficient evidence for a Y signal from evidence for two distinguishable signals. The figure rounds probabilities. CSV outputs retain more digits.

### Why do the first two rows match even after the decimal point?

Let G be standardized v14 dosage. U and E are independent standard normal variables, both independent of G. Set a = 0.32, b = 0.5, c = √(1 − a²) and d = √(1 − b²). Both models use X = aG + cU.

- In the mediated model, Y = bX + dE. Increase X by one unit holding G, U and E fixed. Y increases by b.
- In the horizontal pleiotropy model, Y = baG + bcU + dE. G and a common environmental factor U affect Y directly. Changing X alone leaves Y unchanged.

Substituting the expression for X in the first model yields exactly the same observed data in both worlds. The script checks equality for every simulated participant. Collecting more observations of the same kind cannot distinguish the two models. Identification requires extra assumptions or evidence, such as additional justified instruments operating through independent pathways or separate intervention data.

The third row illustrates another failure. An instrument correlated with the variant affecting Y can give a precise ratio while violating exclusion. Even a well-specified colocalization analysis can assign high posterior support to the wrong explanation when variants are highly correlated. Row four shows how H3 can challenge the impression given by a single instrument when the data separate the signals. Row five is a negative control. A single null result cannot establish false-positive control.

### Read the second page across priors and sample sizes

Hold p1 and p2 at 10⁻⁴. Move horizontally to reduce the per-variant sharing prior p12 from 10⁻⁵ to 10⁻⁷. Compare the full cohort to its first 500 participants vertically. The two samples overlap and cannot count as independent replication.

- For `linked_far`, reducing the Y sample from 4,000 to 500 raises H4 from .007 to .969 at the default sharing prior. The smaller sample gives stronger support to an incorrect shared-variant explanation in this example.
- For `mediated` with 500 participants, H4 declines from .984 to .375 under the smaller sharing prior. Reporting only results crossing a threshold would obscure prior dependence.
- Scenarios reuse random draws to facilitate comparisons. The 30 rows of `evidence.csv` combine five mechanisms, two sizes and three priors. They do not represent 30 independent studies. Resist selecting the most appealing row. Real regions with multiple signals require an appropriate multi-signal model and study-specific LD.

## Experiment B · Do 95% confidence sets cover 95% of the time?

Open `coverage.csv`. In this separate experiment each row summarizes 10,000 pairs of exposure and outcome effect estimates drawn from a bivariate normal model without significance selection. Both standard errors sx and sy equal .02. The parameter ρ describes correlation between the two estimation errors. Sample overlap may contribute to this correlation. **The fraction of overlapping participants does not give ρ.** Real studies need additional information to justify a value.

For each candidate effect t, test the difference between the outcome estimate by and t × bx. Keep every t satisfying the following inequality to form a Fieller-type 95% confidence set.

`(by − t × bx)² ≤ 1.96² × (sy² + t² sx² − 2t ρ sx sy)`

The script uses the exact normal quantile. `first_order` ignores denominator error. `assumed_independent` incorporates denominator uncertainty while setting ρ to zero. `known_rho` uses the simulated correlation. `mc_se` measures Monte Carlo uncertainty of that last estimated coverage due to a finite number of repetitions.

| Row | Observation | Interpretation |
|---|---|---|
| strong | About 87.5% for first order, 95.0% with known ρ | A strong instrument can still undercover when denominator error matters for the target effect. |
| weak | About 95.0% with known ρ, but 82.9% of sets are unbounded | Good coverage can coexist with poor precision. Never collapse two rays into one finite interval. |
| positive / negative error corr | About 99.8% / 87.7% if independence is assumed | Ignoring correlation can lead to conservative or optimistic inference. |
| invalid_direct_path | The true effect is zero. Coverage is about 2.4% even with known ρ. | Accounting for sampling error cannot repair an invalid instrument. |

These rates apply only to the simulated design. Real GWAS use estimated standard errors, instruments may be selected, and sample overlap can be unclear. Where instrument validity is uncertain, describe uncertainty in the association ratio and refrain from attributing an intervention effect to it.

## Turn the estimates into a defensible report

Example wording for this exercise follows. “The prespecified instrument v14 gave a positive association ratio. The regional analysis supported a shared variant under the selected prior. Nearby variants in high LD and horizontal pleiotropy remain plausible explanations. The current evidence cannot identify the intervention effect of X.” Also report cohorts, selection rules, LD, prior range, the complete H0–H4 distribution and the confidence set.

The script checks regression calculations against `lm`, equivalent worlds, posterior sums and simulated coverage. It verifies rejection of reordered variants, invariant genotypes, zero SE and invalid correlations. Restore defaults if `checks passed` is absent. The file `weak-signal-log.txt` retains coloc weak-signal messages, expected for the negative control. Audit the analysis with `parameters.csv`, `session.txt` and scenario-level summary statistics. The experiment reads no personal data.

## Public tutorials and methods

- The [official coloc GitHub repository](https://github.com/chr1swallace/coloc) provides tutorials on [single-signal analysis](https://chr1swallace.github.io/coloc/articles/a03_enumeration.html) and [prior sensitivity](https://chr1swallace.github.io/coloc/articles/a04_sensitivity.html). See [Giambartolomei et al.](https://doi.org/10.1371/journal.pgen.1004383) and [Wallace](https://doi.org/10.1371/journal.pgen.1008720) for methods.
- The [official TwoSampleMR GitHub vignette](https://github.com/MRCIEU/TwoSampleMR/blob/master/vignettes/perform_mr.Rmd) and [rendered tutorial](https://mrcieu.github.io/TwoSampleMR/articles/perform_mr.html) discuss other MR estimators. Our single instrument cannot support between-instrument heterogeneity tests.
- [Zuber et al.](https://pubmed.ncbi.nlm.nih.gov/35452592/) compare the questions addressed by MR and colocalization. [This instrumental variable review](https://pmc.ncbi.nlm.nih.gov/articles/PMC5642006/) covers ratio intervals and weak instruments. The simulation, plots and code here were created independently.
