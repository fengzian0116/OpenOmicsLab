# From opening the project to checking results

[中文](setup.md) · [Home](../README.en.md) · [Package versions](tested-packages.csv)

<a name="chemistry"></a>
## Chapter 5 from R or a terminal

Use the [Python instructions](../05-computational-chemistry/README.en.md#first-run) for a standalone setup, including the WSL offline option. If you already work in R, install [uv](https://docs.astral.sh/uv/getting-started/installation/), restart R and check that `Sys.which("uv")` returns a path. Run these lines from the repository root.

```r
source("lab.R", encoding = "UTF-8")
lab("install", 5)
lab("check", 5)
out <- lab("run", 5)
```

- The first install uses uv to create a Python 3.11.18 environment and sync the [18 pinned distributions](../05-computational-chemistry/requirements.txt). Existing interpreters are checked without changing packages. A failed partial installation may need a fresh folder. `check`, `run` and `advanced` work offline after setup. `all` remains limited to chapters 1–4.
- On Windows the default is `05-computational-chemistry/.venv-311`. When the project path includes non-ASCII characters the R launcher instead uses `%LOCALAPPDATA%/OpenOmicsLab/venvs/ch05-311` if that path is ASCII. With the tested Windows wheel a Chinese environment path could leave the OpenMM CPU plugin unavailable even after a successful dependency check. A path with spaces worked. The project can stay in its original location.
- Linux and WSL use `~/.venvs/openomicslab-05`. If you already created a separate environment, set `Sys.setenv(OPENOMICSLAB_PYTHON = "D:/venvs/ch05/Scripts/python.exe")` to the full path of **your own interpreter** before calling `lab`. Use its `bin/python` on Linux. The override never installs packages and can be removed with `Sys.unsetenv("OPENOMICSLAB_PYTHON")`.
- Look for `READY`. If the CPU plugin is unavailable, check `OPENMM_PLUGIN_DIR` and use an ASCII environment path. If any versions are missing, follow the terminal setup with a fresh environment and point R to it. [Recheck the output in R](guide.en.md#chemistry).

## First launch

Extract the ZIP. Open `OpenOmicsLab.Rproj` and run `getwd()` and `file.exists("start.R")` in the Console. The second command should return TRUE. In plain R select the project directory from the File menu or use `setwd()`. Paste R blocks into the R console. Paste sh and powershell blocks into the terminal, without prompt characters.

The reference environment is 64-bit Windows, R 4.4.1 and Bioconductor 3.20. The [Bioconductor installation guide](https://bioconductor.org/install/) explains how releases match R versions. Try other versions in a separate library first. The package table records direct dependencies on the test machine. It cannot lock system libraries or every transitive dependency.

On Windows open PowerShell in the extracted project root. Edit the first line to match your R installation.

```powershell
$R = "D:\R\R-4.4.1\bin\Rscript.exe"
& $R --vanilla start.R
& $R --vanilla lab.R check 1
& $R --vanilla lab.R install 1
& $R --vanilla lab.R run 1
```

Alternatively, work in the R console. Change the number to select a chapter. Set `optional = TRUE` for GO annotations in chapter 1 or the Visium reader in chapter 3. See [separate instructions](../04-post-gwas/external/README.en.md) for external tools. The installer requests missing direct packages. Dependency resolution may install other packages. Existing packages are not automatically downgraded. A separate user library helps keep other projects independent.

```r
source("lab.R", encoding = "UTF-8")
lab("check", 1, optional = TRUE)
lab("install", 1, optional = TRUE)
lab("run", 1)
```

## Check the entire project

Run these commands in a terminal. The first uses only base R to check syntax, R example blocks, local file links, the first plot and simulated locus. GitHub Actions also runs the advanced base R exercises for Chapters 1 to 3. The third needs internet access and can be skipped once dependencies are installed. The fourth launches four separate R sessions with chapter tests. `gallery.R` then reads their outputs and writes `results/gallery.png`.

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla lab.R check all
Rscript --vanilla lab.R install all
Rscript --vanilla lab.R run all
Rscript --vanilla gallery.R
```

| Simulation | Open under results | Reference observation |
|---|---|---|
| First plot | `start/effects.csv` | Feature_A ratio about 2.06 and Feature_B about 0.54. Lines show pointwise 95% intervals |
| 01 | `01-bulk/rna_de.csv` | 420 genes, 24 higher and 24 lower at both prespecified thresholds |
| 02 | `02-single-cell/qc-by-donor.csv` | 1,041 of 1,200 barcodes retained. The study still has eight donors |
| 03 | `03-spatial/moran.csv` | 245 retained spots. Band1 has I near 0.766 and one-sided permutation P of 0.001 |
| 04 | `04-post-gwas/mr/ivw.csv` | 14 instruments, estimated effect about 0.346. Investigate substantial heterogeneity |
| 04 extension | `04-post-gwas/external/expected.tsv` | Two correlated predictors both have Z close to 8.4. Run the external tools separately |

These checks help identify large discrepancies. Cluster numbering, orientation, P values and retention can change with software versions. Each chapter saves `session.txt`. The four main examples took about 36 seconds combined on the test machine. Installing packages can take considerably longer. Reinstallation into a completely empty library was not tested.

## Exercise answer

![Batch-adjusted differences and pointwise intervals](first-result.png)

`start.R` uses continuous intensities already on the log₂ scale. It deliberately shuffles the sample table, matches by ID and fits batch and group. Changing `shift` from 1.25 to 0 leaves noise and batch fixed. Feature_A moves from about 1.046 to −0.204. Its interval moves left and the ratio, P value and selection change. The other raw estimates remain fixed. Their BH values may change because the correction uses all P values. Restore the default before running automated tests.

## Before using your data

| Input | Start here | Decide first |
|---|---|---|
| CSV counts or intensities | [Chapter 1, lesson 0](../01-bulk/README.en.md) | Sample IDs, scale, missingness, independent replicates and batches |
| 10X libraries | [Single-cell custom workflow](../02-single-cell/CUSTOM.en.md) | Library-to-donor mapping, mitochondrial prefix, independent labels and unit of comparison |
| Classic Visium | [One-section workflow](../03-spatial/visium.en.md) | Coordinate version, mask, grid, tissue structure and thresholds |
| GWAS summaries | [Chapter 4](../04-post-gwas/README.en.md) | Permissions, ancestry, genome build, effect direction and sample overlap |

## Troubleshooting

- For missing files, check that `list.files()` includes `lab.R`. Individual scripts often depend on other project files.
- For `C.UTF-8 failed` or garbled characters on Windows, run `$env:LC_ALL = ""` in the current PowerShell window before Rscript. Inspect `l10n_info()` and open scripts as UTF-8.
- On installation failure find the first ERROR. Check `.libPaths()` and `BiocManager::valid()`. Missing binaries may require [Rtools](https://cran.r-project.org/bin/windows/Rtools/) or system build dependencies. GenomicSEM uses a pinned GitHub revision and requires access to GitHub. Keep credentials out of scripts.
- If an installed package fails to load, restart R and try `library(packageName)` to see the error. The reference environment emitted some R 4.4.3 build notices, a sequential WGCNA notice and GenomicSEM namespace import notices. Investigate any additional convergence, singularity or missing-data warnings.
- Save results you want to keep in a new location before rerunning. When reporting an issue, include a minimal simulation, full error and redacted version info. Exclude private matrices, real barcodes, credentials and logs that contain personal paths.
