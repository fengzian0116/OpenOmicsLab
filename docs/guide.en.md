# Five learning paths · From the first plot to a reproducible study

[中文](guide.md) · [Home](../README.en.md) · [Troubleshooting](setup.en.md) · [12 papers](papers.en.md) · [Protocol](protocol.en.md) · [26 pinned GitHub sources](sources.en.md)

For chemistry, [jump to chapter 5](#chemistry). For omics, start below with R.

## First time in R

Think of the extracted `OpenOmicsLab` folder as a lab bench. Tables are materials, scripts record the steps and `results` collects outputs. Double-click the project file, or set your working directory to the folder containing `start.R`. Paste these four lines into the console.

```r
getwd()
stopifnot(file.exists("OpenOmicsLab.Rproj"))
source("start.R", encoding = "UTF-8")
read.csv("results/start/effects.csv")[1:2, ]
```

`<-` stores the value on the right under the name on the left. Text after `#` is a comment. `[1:2, ]` takes the first two rows and keeps every column. `NA` means missing or uncomputed. Replacing it with zero changes the question. The first plot is `results/start/effects.png`. In the 16 simulated samples, Feature_A has a log₂ difference near 1.046. Type `2^1.046` to obtain a ratio near 2.06. If the folder check fails, use `list.files()` to see whether you are still one level above the project.

## Choose by input

| Available input | Understand, then run | Advanced question | Papers and personal data |
|---|---|---|---|
| Integer counts by gene and sample, or continuous protein or metabolite intensities | [Intuition and formulas](../01-bulk/method-guide.en.md) · [Tutorial](../01-bulk/README.en.md) | [What if the model sees the answers early?](../01-bulk/advanced.en.md) | [Three papers](../01-bulk/papers/README.en.md) · [Public paired study](../01-bulk/paired-study.en.md) |
| Gene-by-cell counts, barcodes and donor metadata | [UMIs to pseudobulk](../02-single-cell/method-guide.en.md) · [Tutorial](../02-single-cell/README.en.md) | [When do more cells amplify an error?](../02-single-cell/advanced.en.md) | [Three papers](../02-single-cell/papers/README.en.md) · [Your own 10X libraries](../02-single-cell/CUSTOM.en.md) |
| Spatial counts, coordinates, tissue labels and section IDs | [Statistics through maps](../03-spatial/method-guide.en.md) · [Tutorial](../03-spatial/README.en.md) | [How many independent replicates in 24 sections?](../03-spatial/advanced.en.md) | [Three papers](../03-spatial/papers/README.en.md) · [Classic Visium](../03-spatial/visium.en.md) |
| GWAS, QTL, effect alleles or LD | [From locus to hypothesis](../04-post-gwas/method-guide.en.md) · [Tutorial](../04-post-gwas/README.en.md) | [Does colocalization prove causal direction?](../04-post-gwas/advanced.en.md) | [Three papers](../04-post-gwas/papers/README.en.md) · [External tools](../04-post-gwas/external/README.en.md) |

On the first pass read the analogies. Explain what a row, a column and a point mean. Next, match the formulas to the units, inputs and assumptions. On a third pass change one parameter, writing down your prediction before running. Document groups, repeats and batches before using personal data. Preserve a copy of the originals. Continuous intensities, TPM and raw counts require different treatments.

## Four counterexamples with minimal installation

These run independently of the main tutorials. The first three need base R only. The fourth also needs `coloc`. Change the final number to choose a chapter. The main tutorials use `lab("check", 2)`, `lab("install", 2)` and `lab("run", 2)`. See [setup](setup.en.md).

```r
source("lab.R", encoding = "UTF-8")
lab("advanced", 1)
# lab("advanced", 2)
# lab("advanced", 3)
# if (!requireNamespace("coloc", quietly = TRUE)) install.packages("coloc")
# lab("advanced", 4)
```

| File under `results/advanced/` | Default simulation checkpoint | Statement to challenge |
|---|---|---|
| `01-bulk/null_repeats.csv` | Average each performance column over 30 null runs. Balanced accuracy is about 0.867 with early screening, 0.493 with foldwise screening and 0.499 externally | “High cross-validation scores guarantee performance elsewhere” |
| `02-single-cell/rates.csv` | Under `few_null` the rejection rate is 0.752 treating cells as independent and 0.056 at donor level | “1,200 cells mean 1,200 biological replicates” |
| `03-spatial/tests.csv` | Twelve donors admit 924 balanced allocations. The main comparison gives 42/924 and shuffling positions gives 774/924 | “A red patch is sufficient evidence of a spatial group difference” |
| `04-post-gwas/evidence.csv` | Mediation and horizontal pleiotropy can produce identical posterior H4 near 0.9997 | “A shared genetic signal proves X causes Y” |

The values above are checkpoints under fixed teaching assumptions. They cannot predict the error rates or effects in a different study. Software versions, data and settings all matter.

## First real study

[Eight paired count columns](../01-bulk/paired-study.en.md) come from four donors with two observations each. Follow one line at a time before looking at the group mean. Reanalysis gives CRISPLD2 log₂ fold change 2.614 and a model interval of about 2.215–3.013. Exact sign flips on four pairs give P = 0.125. The assumptions and attainable precision differ. This classic example is separate from the twelve Q4 studies.

![The lines connect matched conditions within each donor. The second panel compares estimates and intervals under different models.](pairing.png)

Next, pick a study from the [paper index](papers.en.md). Start with an effect and follow the script back to its input and matching keys. Record a successful calculation, a failed check or sensitivity result and one question that remains unanswered.

<a name="chemistry"></a>
## Chapter 5 · Check the Python results in R

The idea behind a sensitivity analysis carries across all five chapters. Hold the input fixed, change one setting and ask which conclusion survives. A list of associated genes alone cannot specify a molecular structure or prove binding. Use the chapter's own examples.

[Read a plot without installing](../05-computational-chemistry/docs/first.en.md) · [Set up the environment](setup.en.md#chemistry) · [Three Word editions](../05-computational-chemistry/docs/README.md) · [12 teaching repositories](../05-computational-chemistry/docs/teaching-sources.md)

After setup, use this example to test a claim. If the first row stays the same, will you also keep the same two molecules? Make a prediction before examining the table.

```r
source("lab.R", encoding = "UTF-8")
out <- lab("run", 5)
x <- read.csv(file.path(out, "similarity", "ranking.csv"))
x[1:3, ]
x$id[x$rank <= 2]
x$id[x$alt_rank <= 2]
sum(x$rank != x$alt_rank)
```

With radius 2 the list contains butanol and ethanol. With radius 1 it contains butanol and pentanol, tied at 0.875. Sorting IDs breaks the display tie. It adds no evidence that one structure is superior. Try the same question for the top three. The membership stays the same and two ranks change.

| Lab | Check this output in the chapter's `results/` | Interpretation |
|---|---|---|
| [Molecular dynamics](../05-computational-chemistry/docs/advanced.en.md) | Compare `md/dt1.csv` with `md/dt4.csv` at 51 matched times | Compare step sizes at equal physical times. Adjacent frames do not provide 51 independent repeats |
| [Screening](../05-computational-chemistry/docs/virtual-screening.en.md) | Compare `score` and `alt_score` in `similarity/ranking.csv` | A tie at the cutoff can change who is retained |
| [Quantum chemistry](../05-computational-chemistry/docs/foundations.en.md#qm) | Find the minimum `total_Eh` in `h2/coarse.csv` and `h2/fine.csv` | With the same basis, the sampled minimum moves from 0.75 to 0.71 Å. Grid refinement addresses spacing, leaving model error |

Run `lab("advanced", 5)` to compare multiple starting conditions, representations and basis sets. Then choose [one of three writing workshops](../05-computational-chemistry/docs/manuscript.en.md) or [five reading assignments](../05-computational-chemistry/docs/papers-2026.en.md). Their invented data are for practice. See [the validation record](../05-computational-chemistry/docs/validation.md).

## Learning objectives and continuing work

| Stage | Skill | Checkpoint or next step |
|---|---|---|
| First run | Produce a plot, interpret direction and fix path errors | Rerun `start.R`, predict what setting `shift` to zero will do, then restore the default |
| Four method guides | Explain the analogy, formal definition and a failure condition | Four core examples, four advanced exercises and three paper entries per chapter ran on Windows R 4.4.1. See the [validation notes](validation.en.md) |
| Paper replication | Trace a claim to a data version, denominator, calculation and code | Reconstruct more upstream steps figure by figure, prioritizing summary-only exercises. Retain application routes and document gaps for protected inputs |
| Independent study | Distinguish exploration, recalculation and independent validation | Prespecify the primary endpoint, smallest meaningful effect, negative controls, validation population and stopping conditions in the [protocol](protocol.en.md). Report unsupported hypotheses too |
| Submission readiness | Let someone rerun the key results in a clean environment | Preserve versions, commands, differences, licenses and review records. Rerun the [checks](../tests/smoke.R) after each update. Keep educational reanalysis separate from new discoveries |

Journal quartiles help select readings and assess possible venues. No workflow can promise an acceptance date, publication count or acceptance itself. Choose a worthwhile question and the evidence it would require before picking a method.
