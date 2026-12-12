# Advanced experiment · Comparing two groups across 24 sections

[中文](advanced.md) · [Basics](README.en.md) · [Import Visium](visium.en.md) · [Full script](advanced.R)

Two sections can have the same mean expression while one shows a gradient and the other looks scattered. **How can we compare spatial clustering across two groups of donors?** Compute one global Moran’s I per section, average sections within each donor, then compare groups.

## 1 · Run and verify the three levels

Start R in the repository root and paste the block below. There are no extra dependencies or prerequisites. A terminal alternative is `Rscript --vanilla 03-spatial/advanced.R`. Repeated runs replace matching teaching files.

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
source("03-spatial/advanced.R", encoding = "UTF-8")
path <- "results/advanced/03-spatial"
read_result <- function(name) read.csv(file.path(path, name))
spots <- read_result("spots.csv")
sections <- read_result("sections.csv")
donors <- read_result("donors.csv")
c(nrow(spots), nrow(sections), nrow(donors))
with(sections, table(donor, group))
```

The defaults give 2,400 spots, 24 sections and 12 independent donors. Each group has six people. Each person contributes two 10 × 10 grids sharing a donor-specific gradient strength plus section perturbations and spot noise. `score` is a simulated continuous expression score. Centering the x coordinate allows an increased left-to-right gradient without changing expected section means.

Open `sections.pdf`. The upper maps share a scale and show the first section of the first donor from each group. Red indicates high scores and blue low scores. In the lower-left panel, open points show sections and filled points show donor averages. Notice D08’s difference from other people in the same group. The two example maps alone cannot represent all donors.

## 2 · Build a graph within each section

`primary` connects horizontal and vertical neighbors. `diagonal` adds diagonal neighbors. Every edge has unit weight, with both directions counted. A 10 × 10 grid contains 90 horizontal and 90 vertical pairs, giving 360 directed edges. Eight-neighbor graphs add 324 more. Sections reuse the same coordinate origin. Building one graph on stacked coordinates would create spurious links.

```r
unique(sections[c("n", "edges4", "edges8")])
subset(sections, donor == "D08")
mean(sections$primary[sections$donor == "D08"])
subset(donors, donor == "D08")
```

D08’s mean I is about 0.241. Moran’s I uses products of centered scores at neighboring spots to quantify spatial autocorrelation. Adding a constant or multiplying the whole section by a positive factor preserves I, an identity checked by the script. A uniform increase in scores adds no spatial structure. Reversing a gradient can also preserve I, so this summary cannot locate a high-scoring region or identify gradient direction.

## 3 · Enumerate assignments at donor level

Subtract mean donor I in controls from mean donor I in cases. Under exchangeable donor labels, any six of 12 people can be assigned to the case group. Both sections of each person always travel together. Independently reconstruct the primary test below.

```r
y <- donors$primary
g <- which(donors$group == "case")
contrast <- function(i) mean(y[i]) - mean(y[-i])
observed <- contrast(g)
all_differences <- combn(length(y), length(g), FUN = contrast)
c(effect = observed, allocations = length(all_differences),
  p = mean(abs(all_differences) >= abs(observed) - 1e-12))
read_result("tests.csv")
```

All `choose(12, 6) = 924` assignments include the observed assignment. Absolute differences give a two-sided test. Subtracting `1e-12` protects ties from rounding errors. With the default seed, 42 assignments are at least as extreme, giving a two-sided p-value of `42 / 924 ≈ 0.0455`. This exhaustive count differs from the sampled permutations in the introductory lesson.

| `tests.csv` row | Case minus control | Interpretation |
|---|---:|---|
| `primary` | +0.189 | Prespecified four-neighbor I contrast |
| `diagonal` | +0.186 | Sensitivity of direction and magnitude to graph choice |
| `shuffled` | −0.007 | Negative control with scores shuffled once within each section |
| `average` | −0.063 | Difference in mean scores, on a different scale from I |

Treat only the first row as primary. The others are diagnostics. One shuffle cannot estimate a false-positive rate. If testing multiple genes, neighborhoods or regions, define the multiple-testing family in advance. Avoid choosing the graph with the smallest p-value.

## 4 · Check influence of individual donors

```r
leave <- read_result("leave-one-out.csv")
range(leave$case_minus_control)
leave[which.max(abs(leave$change)), ]
read_result("rejected-inputs.csv")
```

Omit one person and all their sections at a time. Effects range from about +0.159 to +0.236, with the largest change when omitting D08. This sensitivity check gives no reason to delete D08. `rejected-inputs.csv` logs expected failures for cross-section graphs, duplicate coordinates, constant features and duplicate donors entering the test.

**Try it** Change `sections_each` from 2 to 4. You now have 48 sections, still 12 independent donors and 924 assignments. Next set `per_group = 3L`. There are only 20 assignments, and complementary groups always occur in pairs. The smallest attainable two-sided p-value is 0.10. More sections per person cannot improve this resolution.

**Real data limits** Check comparability of resolution, orientation, anatomical areas, holes and boundaries. Batch differences can break exchangeability. Paired data require within-pair handling and complete batch confounding cannot be remedied by permutation. Square-grid code does not apply directly to classic six-neighbor Visium layouts.

## Further reading on GitHub

- [OSTA source repository](https://github.com/lmweber/OSTA) and its [spatial statistics chapter](https://bioconductor.org/books/release/OSTA/pages/ind-spatial-statistics.html) explain spatial weights and autocorrelation.
- [Satija Lab · Spatial data tutorial](https://github.com/satijalab/seurat/blob/2fee3a4edca6406110483bf0cbb8acc193b32584/vignettes/spatial_vignette.Rmd) covers multiple sections and feature maps.
- [Harvard Chan Bioinformatics Core · Spatial transcriptomics course](https://github.com/hbctraining/Intro-to-spatial-transcriptomics) extends platform QC and spatial variability analyses.

The grid simulation, exhaustive test and plots here are independently generated by this repository’s script.
