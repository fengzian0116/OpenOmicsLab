# 01 · Which spatial comparisons can five bone sections support?

[中文](lin.md) · [Setup](README.en.md) · [Lin et al.](https://www.nature.com/articles/s41467-026-77518-9) · [Author code reviewed](https://github.com/WQLin8/Spatial-SCB/tree/6a4881cb8f5fcfd13a713d2f5480a863452864e9)

*Nature Communications*, first published online 2026-10-02, DOI [10.1038/s41467-026-77518-9](https://doi.org/10.1038/s41467-026-77518-9). Start with all 15 [Source Data](https://pmc-oa-opendata.s3.amazonaws.com/PMC13642933.1/41467_2026_77518_MOESM8_ESM.xlsx) sheets for Figs. 2–7. Next, work from five public 10x count matrices, coordinates and released intermediate results to reproduce selected quantities in Figs. 1, 3, 6 and 7. Use the figure map below to distinguish the levels of evidence.

## Three different kinds of counts

Imagine counting shops across a city. Each shop has a type, and one street can contain a pharmacy, a florist and several restaurants. You can classify streets by their mix of shops. Then you can count the fraction of all streets that belong to each class.

- **Cell type** corresponds to a kind of shop. Each spot or bin captures RNA from potentially many cells. Reference-based decomposition estimates nonnegative contributions. Reference quality and capture efficiency affect these weights.
- **Spatial ecotype** corresponds to a kind of street. Here `CC1` to `CC13` classify sites by their composition. In Fig. 5c the 22 components within each ecotype sum to about one. A component's share is different from the prevalence of its ecotype in the tissue.
- **Ecotype share** counts each kind of street relative to all streets. The 13 fractions in each group sum to one in Fig. 6a. An increase in one forces the remaining total down. Fig. 1 describes three patients and five sections. More sites improve spatial detail. Independent patients support population inference.

## Pass 1 · Calculate one result by hand

```r
source("03-spatial/papers/case1.R", encoding = "UTF-8")
out <- "results/03-papers/case1"
x <- read.csv(file.path(out, "composition.csv"))
subset(x, ecotype %in% c("CC1", "CC2", "CC5", "CC10"))
100 * (2747/18665 - 419/10625)
(2747/18665) / (419/10625)
```

The first download is about 14.9 MB. The [entry script](case1.R) runs the [panel calculations](lin-panels.R) and then connects two composition tables. Verify uniqueness of each group and category combination before `xtabs`, which can quietly sum duplicates. Multiplying each proportion by its published group size gives a number within 0.0001 of an integer. The two counts above are **inferred**. In the second pass we independently check all 13 sclerotic counts.

CC2 increases from 3.94% in non-sclerotic tissue to 14.72% in sclerotic tissue. The difference is **10.77 percentage points**. The ratio is **3.73**. Out of 100 streets, the difference represents about 11 more of this type. The ratio compares the new share with the old share. `clr_change` subtracts the mean log ratio of all 13 classes from each log ratio. This compares an ecotype to the geometric mean and requires strictly positive fractions.

### Two interpretations of abundance

Find CC5 in `selected_celltypes.csv`. The first set of columns gives direct shares. Columns prefixed `lift_` divide each share by its equal-weight mean across ecotypes. Adipocytes have the largest absolute share in CC5. VSMC has the highest relative enrichment. Consider AEC and tissue location when interpreting vascular features. The most common shop on a street can differ from the one most concentrated there relative to other streets.

### Four checks for Figs. 2–4

1. `rings.csv` summarizes 644,380 rows for 22 components across 3,633 core, 12,232 halo and 13,425 other sites. Median osteoblast shares are about 0.459, 0.0676 and 0.000121. Osteoblast abundance contributed to the core definition. Higher abundance in the core therefore offers little independent confirmation.
2. `gene_thresholds.csv` uses adjusted P < 0.05 and log₂ fold change direction. Up and down counts are 10 and 113 in Fig. 2d, 386 and 872 in 2e, and 2,946 and 3,794 in 4a. `both` additionally requires an absolute change of at least 1 on the log₂ scale. An exported zero may reflect numerical precision. `pathways.csv` matches directions for 50 pathways. Spearman correlation between core and halo t statistics is about 0.730. GSVA first scores sets per site. Comparing those scores produces a separate statistic.
3. `cooccurrence.csv` compares 22 × 21 / 2 = 231 unordered pairs. Given two marginal counts across a fixed number of sites, the hypergeometric model describes random overlap. The exported `corr` values −1, 0 and 1 are categories. Reading them as Pearson correlations would be misleading. Figs. 3c and 3d contain 89 and 86 pairs with P < 0.05. Applying BH separately to each sheet yields 75 and 55. This explores the testing family. Spatial dependence can still affect inference.
4. `markers.csv` reruns two-sided rank-sum tests for 11 genes in Fig. 4e and the supplementary panel. The sheet contains 978 and 56 positive BGLAP values against 6,016 and 676 sites in the caption. `zero_scenario=FALSE` uses the provided rows. `TRUE` treats absent entries as zero. Each scenario gets its own BH correction. The reasons for missing rows are unknown, so the second scenario is hypothetical.

See `flux_directions.csv` for the 54 directions in Fig. 7a. Figs. 7b–d display balance differences d as `sign(d) * sqrt(abs(d))`, preserving signs and compressing large magnitudes. All 81 transformed values agree within 10⁻¹⁰ in `balance.csv`. This checks a transformation. The metabolic values themselves remain model predictions.

## Pass 2 · Link the results to five count matrices

Install the [extra packages](README.en.md). Running this stage independently downloads about 92.4 MB in [17 additional files](lin-files.csv). [GSE342703](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE342703) supplies four HD sections and [GSE284089](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE284089) supplies classic Visium. The [input helper](lin-input.R) fetches individual files to avoid loading all histology images or very large dense expression tables.

```r
source("03-spatial/papers/case1-geo.R", encoding = "UTF-8")
p <- "results/03-papers/case1/geo"
qc <- read.csv(file.path(p, "qc.csv"))
colSums(qc[c("n_columns", "pass_50", "included", "included_pass_75")])
d <- read.csv(file.path(p, "composition_sensitivity.csv"))
subset(d, ecotype %in% c("CC2", "CC4", "CC7"))
```

1. **Decode the matrix.** The [reader](lin-counts.R) combines nonzero entries, zero-based row indices and column pointers from HDF5. Add one to row indices for R and leave pointers alone. Each matrix has 18,085 features. Each HD section has 14,400 columns and V-01 has 4,992. Validate unique keys. Prefix each barcode with its section because grid addresses can repeat.
2. **Separate quality filters from inclusion.** Flag sites with at least 50 UMIs and at most 20% mitochondrial counts. Cross-match barcodes from [Supplementary Data 2](https://pmc-oa-opendata.s3.amazonaws.com/PMC13642933.1/41467_2026_77518_MOESM4_ESM.csv) and [Supplementary Data 3](https://pmc-oa-opendata.s3.amazonaws.com/PMC13642933.1/41467_2026_77518_MOESM5_ESM.csv). Inclusion comes from the keys in the authors' prediction tables. The original histological selection is inherited. The threshold of 75 measures retention among included sites.
3. **Rebuild maps.** Inspect BGLAP, ACTA2, PECAM1 and three other pages of `marker_maps.pdf`. Each value is `log1p(10000 × gene count / site total)`. Sections on one page share a scale capped at the 99.5th percentile with a minimum cap of 1. Coordinates use each source's own units. Panel sizes do not indicate a common physical scale. In `markers_per_section.csv`, BGLAP detection is 60.75% in HD-01 and 13.44% in V-01. Depth and platform can influence detection.

| Section | Pass numeric QC | Included in study | Included with UMI ≥ 75 |
|---|---:|---:|---:|
| HD-01 | 10,518 | 9,021 | 8,783 |
| HD-02 | 9,906 | 8,863 | 8,524 |
| HD-03 | 1,391 | 781 | 744 |
| HD-04 | 8,231 | 7,575 | 7,292 |
| V-01 | 3,472 | 3,050 | 2,930 |

### How much does one section matter?

Pool sites as in Fig. 6a, exclude V-01, then give each HD section equal weight within its group. `composition_sensitivity.csv` reports sclerotic minus non-sclerotic differences in percentage points.

| Ecotype | All sites | HD sites only | Equal HD sections |
|---|---:|---:|---:|
| CC2 | +10.77 | +11.18 | +13.64 |
| CC4 | −0.17 | +0.72 | +0.64 |
| CC7 | −13.64 | −0.40 | −0.37 |

All 13 ecotype counts from 18,665 labelled sites on HD-01 to HD-03 agree with counts inferred from Fig. 6a. Only HD-04 supplies site labels for the non-sclerotic group. We can infer aggregate counts for V-01 by subtraction but cannot assign labels to individual sites. Removing V-01 changes both platform and sample composition. These data cannot separate platform effects from individuals and pathology. Only one non-sclerotic HD section remains, even with equal weights.

**Two advanced exercises**

- In [Supplementary Data 1](https://pmc-oa-opendata.s3.amazonaws.com/PMC13642933.1/41467_2026_77518_MOESM3_ESM.xlsx) all six candidate ligand–receptor pairs appear in at least one sclerotic section at each of 56, 48 and 40 µm. Requiring all three sections leaves 1, 0 and 1 pairs, respectively. Check `pair_presence.csv`. Absence from a selected list cannot rule out biological interaction.
- Recompute HD-only group mean differences among 70 predicted balance variables. Comparing directions with selected Fig. 7b–d entries gives 19/26 for CC2, 27/27 for CC8 and 21/28 for CC11 in `balance_hd.csv`. This new comparison uses previously selected candidates. It cannot estimate reproducibility across all features.

## Figure map

| Figure | Reached here | Additional inputs for a full rerun |
|---|---|---|
| 1 | Five matrices, site QC and six marker maps | Pathology masks and reference mapping. The [GSE253355](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253355) reference also requires exact state merging for RCTD |
| 2 | Site numbers, directions and pathway results in c–g | Recover original weights and graph, use the top 15% osteoblast scores, discard components of fewer than four sites and expand six layers. Confirm pathway versions |
| 3 | 231 pair categories in c/d and three resolutions for f | Full matrices and graphs for multiview models and unfiltered interaction statistics |
| 4 | Classification in a, positive rows and zero sensitivity in e | Trabecular masks, omitted records and independent staining |
| 5–6 | Composition checks in 5c and 6a, four HD label files | V-01 site-level ecotypes and complete masks for clustering, communication and networks |
| 7 | Flux directions, 81 plotting values and HD-only direction checks | Complete preprocessing, model configuration, uncertainty and all site labels for retraining |

**Writing exercise**　Replace “CC7 disappeared” with “CC7 was 13.64 percentage points less prevalent in the pooled comparison. The difference fell to 0.40 points when limited to HD. Additional independent patients measured on the same platform are needed.” This gives direction, magnitude and a reason for caution.
