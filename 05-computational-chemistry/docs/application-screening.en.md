# Applied paper A   Following EN10 from a library to a cellular readout

[中文](application-screening.md)　[Chapter 5](../README.en.md)　[Word editions](README.md)

[Plan your paper](manuscript.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)

<a name="ahit"></a>
## A1   Why single out EN10 among 34 candidates?

[Yim et al., Nature Communications, 2026](https://doi.org/10.1038/s41467-026-73252-4). Begin with Figures 1 and 2a–d. Set the terminal variables in [your first session](manuscript.en.md#orientation).

The authors sought a small molecule that could bind the muscle-associated protein KLHL41. A molecule that binds a partner is called a ligand. EN10 is the identifier of one compound. The paper goes on to investigate its applications. We will trace the evidence for calling it a ligand.

![A1   Yim et al., Figs. 1–2. The authors tested 34 candidates. The lower panel lists checks on EN10.](figures/a1.en.png)

*A1   Yim et al., Figs. 1–2. The authors tested 34 candidates. The lower panel lists checks on EN10.*

### For your first screen

Imagine sorting 230,000 micrographs. Color narrows the field, cell outlines narrow it again and a reviewer sets aside 34 images. Are all 34 positive? You would want an independent stain. A docking score similarly helps prioritize compounds. A separate observation is needed to support the biological claim.

| Open | Record | What still needs evidence? |
| --- | --- | --- |
| Figure 1 | Count inputs, selections and tools at each stage. | Rejected compounds lack a common assay. |
| Figure 2a,b | Trace 34 candidates to the identity of EN10. | Selection alone cannot establish binding. |
| Figure 2c,d | Compare thermal signals with vehicle. | Thermal stability, affinity and function are different claims. |

Sketch the screening sequence on the left. Reserve the right side for an independent experiment. Put EN10 there and label the panel that supports this choice.

<a name="aflow"></a>
## A2   Rebuild the decisions in Figure 1

Open [Figure 1](https://www.nature.com/articles/s41467-026-73252-4/figures/1) and transcribe the counts. Read “Ligand Docking Simulation” and “Molecular modeling” in the [paper](https://doi.org/10.1038/s41467-026-73252-4) to check the tools.

| Stage | Retained | Decision |
| --- | ---: | --- |
| Initial library | 230,000 | Assign one stable ID to each molecule. |
| AutoDock-GPU | 10,000 | Score proposed poses to narrow the review set. |
| Glide SP | 1,000 | Rescore at standard precision. Check IDs for repeats. |
| Glide XP | 60 | Select a smaller group for costlier calculations. |
| Docking and ABFE | 34 | Send a shortlist to experiments. Trace EN10 in Figure 2. |

### Scores, binding free energies and measurements

Docking grew from geometric matching. A pose specifies a placement and orientation. One molecule can have many poses. Absolute binding free energy (ABFE) calculations use statistical mechanics to estimate the free energy change on binding. Record the program, units and score direction before comparing outputs. Avoid averaging different scoring scales.

For the last transition divide 34 by 60. For overall retention in Figure 1, use its reported 230,000 as the denominator. Neither fraction gives recall because the status of the other molecules is unknown. See [early work on docking](https://pubmed.ncbi.nlm.nih.gov/7154081/).

<a name="amaterials"></a>
## A3   Record the protein model and library before ranking

Open the [Methods](https://doi.org/10.1038/s41467-026-73252-4). Make two sheets, one for the original materials and one for transformations and selection. Include retrieval dates. A database entry with the same name can change.

| Material | Starting point in the study | Check in your own copy |
| --- | --- | --- |
| Protein | AlphaFold2 model AF-O60662-F1, accessed in September 2021 | Record species, sequence and version. Distinguish predictions from measured structures. |
| Pocket | COACH-D proposed sites. The authors chose the β-propeller domain. | Check residues and model confidence. A predicted site does not establish occupancy. |
| Library | Enamine HLL-230 obtained in July 2020 | Keep supplier IDs, representations and license terms. Count the raw entries. |
| Conversion | Open Babel prepared docking inputs in PDBQT from SMILES. | Preserve parent IDs, stereochemistry, charges and failed conversions. |

### Why are the two counts 240 apart?

The Methods section lists 230,240 library entries. The Results section and Figure 1 use 230,000. Use the figure count to reconstruct its fractions. Without a record for each entry, we cannot distinguish rounding, filtering or another cause. Do not assign 240 molecules to a failure category.

For each stage, record counts for input, success, failure, unique records and selections. List the files and access needed for Glide and the subsequent YANK free energy calculations. If the old library or licenses are unavailable, continue with the published tables.

<a name="aposes"></a>
## A4   Select two distinct molecules from six poses

Suppose one photographer submits three pictures and wins both top places. If you have room for two photographers, how many distinct invitations would that produce? A docking program can likewise return many poses per molecule. Decide what takes up one place before ranking.

![A4   Teaching scores. Circle the best pose for each ID before filling the two places.](figures/a4.en.png)

*A4   Teaching scores. Circle the best pose for each ID before filling the two places.*

### Group by identifier in Python

Set the variables in [your first session](manuscript.en.md#orientation). Start Python with `& $py` in PowerShell or `"$py"` in Bash. These six invented scores share one scale. Lower is better. Keep the lowest score per ID.

```python
poses = [("P1", -8.2), ("P1", -8.0), ("P2", -7.0),
         ("P3", -6.9), ("P2", -7.6), ("P4", -6.2)]
best = {}
for name, score in poses:
    best[name] = min(score, best.get(name, score))

ranked = sorted(best.items(), key=lambda item: item[1])
print(len(poses), len(best), ranked[:2])
exit()
```

On the first P2 row, `get` uses −7.0. On the second, `min` keeps −7.6. Expect six poses, four IDs and a shortlist of P1 and P2. Selecting the two best poses before grouping would give P1 twice.

This rule is a classroom choice. Check for multiple IDs per structure, comparable search effort and ties at the cutoff. Practice deduplication and ranking from chemical structures in the [RDKit lab](virtual-screening.en.md#cards).

<a name="acards"></a>
## A5   Write the first selection step with twelve cards

Run exercise A in [your first session](manuscript.en.md#orientation). Open the [invented screen](../inputs/teaching-screen.csv) in a text editor. Each row is one card. Smaller `rank_1` values come first. C09 did not advance. Its empty second rank means unassessed. Entering zero would send it to the front.

### Try this in Python

From the repository root, enter `& $py` in PowerShell or `"$py"` in Bash. Paste after the `>>>` prompt. Preserve the indentation and blank line.

```python
import csv
from pathlib import Path
file = Path("05-computational-chemistry/inputs/teaching-screen.csv")
with file.open(encoding="utf-8-sig") as f:
    cards = list(csv.DictReader(f))

assert len({c["card"] for c in cards}) == len(cards) == 12
first = sorted(cards, key=lambda c: int(c["rank_1"]))[:8]
second = sorted(first, key=lambda c: int(c["rank_2"]))[:5]
print([c["card"] for c in second])
exit()
```

`DictReader` makes column names available as keys. `int` prevents a text sort from putting 10 ahead of 2. The slice `[:8]` retains the first eight rows. Only `first` enters the second sort because eliminated cards have no later rank.

### Check the output

Expect C04, C06, C03, C01 and C08. Read `results/applications/A/demo/first/cards.csv` for the third round and review. Find the duplicate-rank check in `advance` in the [full code](../scripts/application_models.py).

For molecular notation, try the [fingerprint lab](../README.en.md) and [eleven cards](virtual-screening.en.md#cards). Those scores describe 2D neighborhoods. This exercise tracks sequential decisions with invented ranks.

<a name="aplot"></a>
## A6   Read selection and validation side by side

![Exercise A. The left panel retains a subset at each step. On the right, each condition has three invented readings. Bars show the sample standard deviation.](application-a.png)

*Exercise A. The left panel retains a subset at each step. On the right, each condition has three invented readings. Bars show the sample standard deviation.*

### Why measure a signal after heating?

Think of how egg white changes as proteins aggregate on heating. The cellular thermal shift assay (CETSA) uses the observation that binding can change thermal stability. Measuring the remaining soluble protein signal at several temperatures allows comparison between conditions. Cellular processes other than direct binding can also change that signal.

At 55 °C, the controls are 18, 22 and 20, giving a mean of 20. C04 gives 44, 52 and 48, averaging 48. The gap is 28 percentage points. Both signals are low at 62 °C. Showing the full curves puts the 55 °C contrast in context.

The example only plots C04 and control. C01 has no supplied measurement, so its activity remains unknown. For CETSA, see [Martinez Molina et al., 2013](https://pubmed.ncbi.nlm.nih.gov/23828940/).

<a name="aworkbook"></a>
## A7   Locate the six readings behind Figure 2d

[Figure 2](https://www.nature.com/articles/s41467-026-73252-4/figures/2)   [Source Data](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-73252-4/MediaObjects/41467_2026_73252_MOESM4_ESM.xlsx)   [Supplementary Figure 1 on PDF page 2](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-73252-4/MediaObjects/41467_2026_73252_MOESM1_ESM.pdf#page=2)

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" A --fetch
& "$py" "$c/scripts/applications.py" A --check
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" A --fetch
"$py" "$c/scripts/applications.py" A --check
```

Open the workbook containing `73252` read-only in Excel or WPS. On `Fig. 2d`, find 55 °C in S. Row 6 is vehicle and row 14 is EN10. Read T, U and V in each row. The three entries represent three biological replicates.

| Quantity | Cells | Independent check |
| --- | --- | --- |
| Temperature and raw values | S, B / F / J | Six temperatures per condition. They share the same replicate series. |
| Normalized signal | T / U / V | For the first replicate, use `=100*B6/B3` for vehicle and `=100*B14/B11` for treatment. |
| Reported mean and spread | N and O | Inspect O3 and O11 in the formula bar. The file uses `STDEV.P`. Compare `STDEV.S` in a copy. |

### Optional paper calculation

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" A --run first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" A --run first
```

Inspect `thermal.csv` under `results/applications/A/paper/first/`. Our plot uses sample SD. Use `sd_n` to match the workbook convention. The counts in `flow.csv` come from Figure 1. The workbook supports an assay check but lacks the complete library and its per-compound screening history.

<a name="astats"></a>
## A8   Explain the bars and the P value

Six images of one leaf tell you something different from images of six independently sampled leaves. Each condition has three biological replicates measured over six temperatures. At 55 °C there are still three per group. Pooling the 18 temperature readings as independent observations would overstate the evidence.

### Work through an error bar

For 18, 22 and 20, subtract the mean of 20. Squaring −2, 2 and 0 gives a sum of 8. Divide by 3 − 1 and take the square root to get a sample SD of 2. Dividing by 3 instead gives a population SD of about 1.63. The paper labels its bars SD. Compare both calculations with the file and keep the discrepancies.

![A8   Teaching data. Six readings and two means at left. The interval at right is for C04 minus control.](figures/a8.en.png)

*A8   Teaching data. Six readings and two means at left. The interval at right is for C04 minus control.*

### How does a two-sided test work?

The two-sample Student t statistic divides the mean difference by its standard error. Assume independent groups, approximately normal observations and equal variances. Under equal population means, the two-sided P value measures the probability of a statistic at least this extreme in either direction. It cannot give the probability of binding.

Read `delta_pp` before `df` and `p_two_sided` in `contrast55.csv`. The caption specifies a two-sided unpaired Student test. Show the points and assumptions for these small groups. In your own study, retain pairing if the design used it.

The script also calculates a 95% confidence interval. With three values per group, the degrees of freedom are 3 + 3 − 2 = 4. For the classroom difference of 28 percentage points, `ci95_low_pp` and `ci95_high_pp` are about 20.83 and 35.17. Imagine sampling repeatedly under the same design. If the assumptions hold, about 95% of intervals built this way cover the population mean difference in the long run.

Check the [Figure 2 legend](https://www.nature.com/articles/s41467-026-73252-4/figures/2) and [SciPy test options](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html). Inspect `sample_minus_file` and `population_minus_file` in `thermal.csv`.

<a name="aengage"></a>
## A9   Follow EN10 beyond the thermal shift

Return to [Figure 2](https://www.nature.com/articles/s41467-026-73252-4/figures/2). Cover the caption and use panel a to nominate a compound. Reveal the caption and check why the authors followed up EN10. Now complete these comparisons.

| Panel | Compare | What changes? |
| --- | --- | --- |
| 2c,d and S2 | Treatment, vehicle and the control protein GAPDH | A response that varies with dose without a similar control shift supports further tests of engagement. |
| 2h–j | Labeled EN10-DA versus its parent EN10 | Does the probe enrich KLHL41? The tag could change how the molecule behaves. |
| 2k,l | Probe labeling with and without the parent | Competition by EN10 is consistent with mutually interfering interactions. |
| S5 | The related protein KLHL40 | Limit any selectivity claim to the proteins examined. |

### Draft a paragraph about the published evidence

“Yim and colleagues followed the thermal shift associated with EN10 with probe enrichment and competition by the parent compound. Together these observations support cellular target engagement. These comparisons do not yield a dissociation constant.” Add panel references after each sentence.

In [Figure 3](https://www.nature.com/articles/s41467-026-73252-4/figures/3), the authors assess derivatives. Give each a new row. Avoid attributing the function of a derivative to EN10 itself.

<a name="awrite"></a>
## A10   Draft the first two figures of a discovery paper

### Choose a title that matches the evidence

A computational shortlist supports a title about prioritizing molecules for testing. Independent binding evidence can support identification of a ligand. A claim about cellular function requires a different readout.

| Location | Include | Reviewer check |
| --- | --- | --- |
| Fig. 1 and Table S1 | Counts at each stage and stable IDs | Denominators, duplicates and invalid rows |
| Fig. 2 and Table S2 | Controls, replicate signals and raw values | Within-replicate normalization and complete reporting |
| Discussion | Alternatives addressed and remaining doubts | What does the experiment add to the docking rationale? |

### A worked classroom paragraph

**Methods**   We applied three successive rank filters to 12 invented cards, retaining eight, five and three before reading the review field. Each signal series for C04 and control was normalized to its own value at 43 °C.

**Results**   C01 and C04 reached the shortlist. Only C04 had accompanying measurements. At 55 °C its mean was 48%, compared with 20% for the control, a gap of 28 percentage points. The two shortlisted cards could not be compared.

For an extension, reserve independently measured examples before tuning a ranking. Report all outcomes beside a baseline after unblinding. If all you did was reproduce part of the paper, identify the work as a reanalysis of Yim et al. Then draft the [discovery abstract](submission.en.md#ams).

[Plan your paper](manuscript.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)
