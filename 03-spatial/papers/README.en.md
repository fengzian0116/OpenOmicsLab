# Spatial studies · Check the value and identify what was counted

[中文](README.md) · [Chapter 3](../README.en.md) · [Methods](../method-guide.en.md) · [Paper index](../../docs/papers.en.md)

All three studies appeared online in *Nature Communications* in Q4 2026. A numerical match supports a calculation conditional on its inputs. The figure maps distinguish that evidence from sampling, experiments, upstream modelling and independent validation. None of the exercises claims an end-to-end replication of the entire study.

| Question | Guide and scripts | First checkpoint |
|---|---|---|
| How do 29,290 sites map to five sections? | [Lin et al., Oct 2](lin.en.md) · [Workbooks](case1.R) · [Five count matrices](case1-geo.R) | CC2 rises by 10.77 percentage points. Compare equal weights for HD sections |
| Why can one table give several P values? | [Haney et al., Oct 9](haney.en.md) · [Script](case2.R) | Check counts, denominators and repeated images in Figs. 4h and 5g. Read the use restrictions below first |
| How do you compare two partitions? | [Zhao et al., Nov 3](zhao.en.md) · [Script](case3.R) | Rebuild three metrics from individual labels and investigate 28 unlabelled sites and 5,000 shuffled rankings |

## Install once

Open R at the project root. The three `case` scripts use `readxl` and `digest`. The GEO extension also uses `Matrix`, `hdf5r` and `data.table`. Case 3 automatically checks the independent formulas against `aricode` and `mclust` if both are available.

```r
needed <- c("digest", "readxl")
# Uncomment for the GEO exercise. Skip Matrix if already supplied with R.
# needed <- c(needed, "Matrix", "hdf5r", "data.table")
missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
stopifnot(file.exists("03-spatial/papers/common.R"))
```

## Pick one exercise at a time

Copy the `source` call on its page. Each exercise runs independently under `results/03-papers/case1`, `case2` or `case3`. The first run downloads only the inputs for that exercise. Reruns verify SHA-256 before use. On mismatch, preserve the file and review the [source and hash list](common.R) or [GEO manifest](lin-files.csv). Keep verification enabled. A terminal alternative is `Rscript --vanilla 03-spatial/papers/case3.R`.

**Scope of use**　The repository distributes original teaching code and commentary. Lin and Haney mark their articles [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Zhao uses [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Data, third-party figures, platforms and code can have separate terms. Use them only within those terms. Haney also describes [EndoRISE purpose, acknowledgement and redistribution restrictions](https://www.nature.com/articles/s41467-026-78453-5#data-availability). Run that exercise only for eligible endometriosis research. For general statistical practice use the first or third study or the [simulation](../advanced.en.md). Keep downloads, personal information and outputs that lack redistribution permission off GitHub.
