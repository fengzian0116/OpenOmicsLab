# OpenOmicsLab handoff · 13 December 2026

[中文](HANDOFF.md) · [Start here](README.en.md) · [Paper index](docs/papers.en.md) · [Validation](docs/validation.en.md) · [Source review](docs/sources.en.md)

**Chapter 5 is integrated.** The illustrated edition at `12acccc` now has a [five-chapter guide](docs/guide.en.md), [R entry point](docs/setup.en.md#chemistry) and [separate checks](05-computational-chemistry/docs/validation.md). `lab("run", 5)` launches dedicated Python. `all` still covers the four R chapters. `paper(5)` lists the chemistry guides. The three workshops and five further studies predate Q4. Demos use invented data. See the [download page](05-computational-chemistry/docs/README.md) for the B8 correction about WSL variables in Word.

Check the latest remote `main` and local changes before resuming. The earlier handoff for chapters 1–4 follows. The original chapter proposal is archival. See [contributing](CONTRIBUTING.md) for maintenance.

## What is available

- Each of the first four chapters has bilingual introductory material, a method guide, a simulated workflow, an advanced exercise and three papers. See also the [learning guide](docs/guide.en.md), [real paired study](01-bulk/paired-study.en.md), [protocol](docs/protocol.en.md) and 26 pinned GitHub sources.
- All 12 cases have run with specific quantitative checks. **Coverage varies by paper. Full reproduction of all 12 from raw data through every figure remains incomplete.** The online publication cutoff was 13 December 2026. Quartiles were cross-checked using public records for the 2025 JIF in the 2026 JCR release. Subscription JCR was unavailable. See the [index](docs/papers.en.md) before formal use.
- Teaching milestones were [9743790](https://github.com/fengzian0116/OpenOmicsLab/commit/9743790), [9138355](https://github.com/fengzian0116/OpenOmicsLab/commit/9138355), [4f02c55](https://github.com/fengzian0116/OpenOmicsLab/commit/4f02c55) and [9656843](https://github.com/fengzian0116/OpenOmicsLab/commit/9656843). The last adds the atlas completeness lab. Its [GitHub checks](https://github.com/fengzian0116/OpenOmicsLab/actions/runs/49035644255) passed and cover the base tests, index and first three advanced simulations.

## What has been checked

| Lesson | Evidence | Remaining limits |
|---|---|---|
| [01-1 Li](01-bulk/papers/li.en.md) | 97 comparisons and 28 validation panels | Two AUCs differ. Portal extension restricted to eligible academic use |
| [01-2 Barente](01-bulk/papers/barente.en.md) | 4,438 GO tests reconstructed with archived annotations | QC counts differ from the text. Strict mode fails by design |
| [01-3 Lou](01-bulk/papers/lou.en.md) | DESeq2, consensus clustering and a fixed panel refit from real matrices | Five seeded AUCs differ from released scores. Panel selection needs independent validation |
| [02-1 Miihkinen](02-single-cell/papers/miihkinen.en.md) | Selected values in Figs. 1–3, independent simulation, 130,918 subsets and 3,629 assignments | Missing exact integrated object and original simulated population. Replacement metadata have 168 labels versus 137 reported. No reclustering |
| [02-2 Madduri](02-single-cell/papers/README.en.md) | 120 ROC curves in Fig. 2a | Recalculated AUC from coordinates only. Model fitting and other main figures remain open |
| [02-3 Kim](02-single-cell/papers/README.en.md) | 13 datasets, four configurations and two metrics in Fig. 2d–f | Starts with summary scores. Per-cell predictions have yet to be reconstructed |
| [03-1 Lin](03-spatial/papers/lin.en.md) | 15 sheets, five section matrices and 29,290 retained spots | QC and composition checks limited to matching sections |
| [03-2 Haney](03-spatial/papers/haney.en.md) | Four public tables. Fig. 5g gives approximately 0.0119 | Caption reads 0.00119. Preserve discrepancy and observe EndoRISE restrictions |
| [03-3 Zhao](03-spatial/papers/zhao.en.md) | ARI, AMI and NMI from spot labels | Original inference environment unavailable. Cost and time checks use historical tables |
| [04-1 Lyu](04-post-gwas/papers/lyu.en.md) | 147,256 significant records matched from 72,895,448 rows across 22 autosomes | Starts with summary statistics. Individual-level GWAS remains outside the run |
| [04-2 Fragoso-Bargas](04-post-gwas/papers/height.en.md) | Growth, IVW, proteomics and multiple testing across six main figures | One pair of weighted median models reports different instrument counts |
| [04-3 Francis](04-post-gwas/papers/francis.en.md) | Fixed effects, credible sets and 6,970 SMR records | Overlap is 51 by symbol and 57 by Ensembl ID. Mapping version unresolved |

## Verify the earlier chapters 1–4 checkpoint

Run at the repository root with Windows R 4.4.1. The first two commands use base R. The last installs missing packages and fetches about 76.4 MB from public sources. All 20 numerical checks passed from an empty data cache. Both the short and extended lessons ran again in an export of `9656843`. [Validation](docs/validation.en.md) lists the remaining commands and dependencies.

```powershell
$R = "D:\R\R-4.4.1\bin\Rscript.exe"
& $R --vanilla tests/smoke.R
& $R --vanilla tests/paper-index.R
& $R --vanilla papers.R 2 1 --figures --install
```

In `results/02-papers/case1/figures/` inspect `checks.csv` and `figures.pdf` first, followed by `sources.csv` and `session.txt`. On a new machine use the repository and permitted source access. Keep `local/`, `results/`, article PDFs, third-party source code and restricted data out of Git. See [reuse terms](docs/reuse.en.md).

## If work resumes

1. Prioritize 02-2 and 02-3. Use the [index](docs/papers.csv) to locate the article and files. Record source, terms, unit of analysis, tolerance and missing inputs by panel. Check donor splits and per-cell labels before deciding how far upstream each exercise can go.
2. Review each method for a biological analogy, formal definition, input assumptions, parameters, counterexample and interpretation. Clarify the intended PWMR method and deepen FUSION, FOCUS, FINEMAP and SuSiE examples. Distinguish external programs from teaching simulations in R.
3. Keep both languages, [input hashes](docs/figure-inputs.csv) and failure tests in sync. Run real inputs locally, then check GitHub Actions. Retain negative results and mismatches. A passing test only supports its declared scope.
