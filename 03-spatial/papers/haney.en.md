# 02 · Why can counts and proportions tell different stories in one tissue?

[中文](haney.md) · [Setup](README.en.md) · [Haney et al.](https://www.nature.com/articles/s41467-026-78453-5) · [R exercise](case2.R)

*Nature Communications*, first online 2026-10-09, [DOI](https://doi.org/10.1038/s41467-026-78453-5). How do cells and transcripts distribute across regions of endometriosis lesions? Use four public summary sheets to check distance profiles, regional comparisons and one caption discrepancy.

**Read the [data statement](https://www.nature.com/articles/s41467-026-78453-5#data-availability) first.** We acknowledge the EndoRISE Biorepository's contribution to the original research. The authors specify purpose restrictions for endometriosis research, acknowledgement requirements and limits on public redistribution. Run this exercise only for an eligible purpose with the applicable rights. The script never requests or downloads controlled participant files. For general statistics start with the [multi-section simulation](../advanced.en.md).

## Choose a denominator before a test

A large garden contains 200 red flowers. A small garden contains 100. With 2,000 and 500 flowers in total, the red fractions are 10% and 20%. The larger garden has more red flowers. A random flower is more likely to be red in the smaller garden. Tissue area, measurement depth and capture also affect counts. A question about density per square millimetre would require area as a denominator.

Each tissue contributes observations from the epithelium, close stroma and far stroma. Distinguish beds in one garden from different gardens. Pairing can remove part of the between-tissue variation. With only a few pairs, the possible exact P values are limited.

```r
source("03-spatial/papers/case2.R", encoding = "UTF-8")
out <- "results/03-papers/case2"
read_result <- function(name) read.csv(file.path(out, name))
read_result("peaks.csv")
subset(read_result("regions.csv"), panel == "4h")
read_result("caption_audit.csv")
```

The script skips the title row in each of the four [source sheets](https://pmc-oa-opendata.s3.amazonaws.com/PMC13740319.1/41467_2026_78453_MOESM7_ESM.xlsx). Open `profiles.pdf`. Each line in the regional plots connects the same tissue across regions. Check variables and tests against the source notebooks for [Fig. 4](https://github.com/TheJacksonLaboratory/endometriosis-visium-hd/blob/dedf871ee96177ec78fbf20eac6babff6206e8d5/python/Figure4_code-python_revisions.ipynb) and [Fig. 5](https://github.com/TheJacksonLaboratory/endometriosis-visium-hd/blob/dedf871ee96177ec78fbf20eac6babff6206e8d5/python/Figure5_code-python_revisions.ipynb). No upstream notebook execution is needed.

### Fig. 2j · Check both axes

Start at the epithelial boundary, placing a ruler every 8 µm up to 200 µm. This gives 26 distances. Kernel smoothing averages nearby values with weights. The authors already supply those means. For each marker subtract the mean of the 26 values and divide by the square root of the mean squared deviation. This uses n in the denominator. R's `sd` uses n−1 by default.

```r
v <- c(1, 2, 3, 4)
(v - mean(v)) / sqrt(mean((v - mean(v))^2))
as.numeric(scale(v))
```

CD10 and OGN peak at 0 and 96 µm, respectively. The maximum absolute error in both standardized profiles is below 0.000002. Heights reflect departures from each marker's own mean. Avoid comparing absolute abundance across standardized curves or treating 26 smoothed distances as 26 people.

### Figs. 4h and 5h · Four readings of the same design

The target column in both sheets is `neuron_tx`. The captions and analysis notebooks identify macrophage marker transcripts in 4h and nociceptor-related transcripts in 5h. Divide target counts by `total_tx` to check each proportion. `Other` is retained for validation but excluded from the family of three regional tests in each panel.

- **Rank sum** pools two sets of observations and compares ranks. The paper uses two-sided independent-sample Wilcoxon rank-sum tests. The same tissue contributing repeatedly calls the independence assumption into question.
- **Signed rank** uses within-tissue differences, ranks their absolute values and accounts for signs. Inference on location assumes approximately symmetric differences and independent pairs. With four nonzero distinct differences all in one direction, the smallest exact two-sided P is 2/16 = 0.125.
- **BH adjustment** addresses three regional contrasts within each panel and analysis definition. Keep additional definitions separate. Selecting the smallest P across them would change the analysis.

| Fig. 4h question | Columns | Minimum adjusted P |
|---|---|---:|
| Transcript counts with original rank sum | `counts`, `adjusted` | 0.02857, consistent with 0.029 |
| Same counts, paired within tissue | `counts`, `paired_adjusted` | 0.125 |
| Targets per million transcripts, rank sum | `per million`, `adjusted` | 0.08571 |
| Targets per million, paired | `per million`, `paired_adjusted` | 0.1875 |

None of the three original comparisons for 5h reaches 0.05. Equivalence would require a prespecified margin, adequate precision and a test appropriate to the study design.

### Fig. 5g · Compare the caption, notebook and workbook

Check that counts assigned to CD10, OGN, PanCK, unassigned and tied categories sum to each image's denominator. `image_weighting.csv` compares equal image weights with pooled counts. Large images contribute more to a pooled fraction when they contain more counted objects.

The sheet lists four ovarian images and five peritoneal images. The caption reports four tissues per group. Two peritoneal images have the P14 prefix. The two contrasts involving CD10 in that group yield three relevant values.

| Evidence | BH-adjusted P | Interpretation |
|---|---:|---|
| Caption | 0.00119 | Value printed in the paper |
| Public notebook output and recalculation using five images | 0.0119 | Agreement after rounding, about ten times the caption value |
| Pooling numerators and denominators of both P14 images, then comparing four rows | 0.04286 | A new sensitivity analysis with different weights |

Both `image_tests.csv` and `caption_audit.csv` preserve the comparison. Image prefixes suggest repetition. A sample sheet would be needed to establish tissue and patient relationships. The discrepancy alone does not establish a typographical error, selective reporting or misconduct.

## Figure map

| Figure | Recalculation or entry point | Additional input needed |
|---|---|---|
| 1 | Low-resolution design in the [author repository](https://github.com/TheJacksonLaboratory/endometriosis-visium-hd) | Controlled spatial data, tissue images and annotations |
| 2 | Distance axis and both standardized curves in j | Coordinates, epithelial masks and kernel parameters for upstream smoothing |
| 3 | Cell atlas design can be reviewed | Original matrices, training labels and integrated objects |
| 4 | Four tissues and three contrasts in h | Cell positions, immune imaging and subtype calls for other panels |
| 5 | Image fractions in g and regions in h | Segmentation, tissue mapping and cell labels. The g caption discrepancy remains |
| 6–8 | Read the cell model, ovarian images and conceptual summary | Experiments, images and lab records are beyond the tables. A schematic supplies no independent statistical test |

The raw sequence archive is [dbGaP phs004891.v1.p1](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs004891.v1.p1). Spatial outputs are at [EGA EGAS50000002140](https://ega-archive.org/studies/EGAS50000002140). Further access requires the applicable approvals. This exercise covers the four sheets and preserves one unresolved discrepancy.
