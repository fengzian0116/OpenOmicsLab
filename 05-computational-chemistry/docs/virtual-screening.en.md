# Virtual screening lab · How many marked cards can you find in the top three?

[中文](virtual-screening.md) · [Chapter 5](../README.en.md) · [Fingerprint primer](foundations.en.md#bits) · [Paper index](papers-2026.en.md) · [Analysis code](../scripts/screening.py) · [Six tests](../tests/test_screening.py)

Suppose you have microscope time to review only three images. Will an automatic ranking that works well on average put the most important images first? Virtual screening researchers call this **early recognition**. Try ranking, ties and controls with eleven cards, then turn to two papers published in 2026. You can repeat the entire classroom exercise. For the papers, we checked public input structures and left the analyses unrun.

| Available material | Exercise | What can it answer? |
|---|---|---|
| [Classroom cards](#cards) | Parse structures, deduplicate, score, combine ranks, reveal labels and plot curves | How do method and reading budget affect recovery? |
| [DockM8 Fig. 2](#dockm8) | Reconstruct relative enrichment for three published baselines from counts | How do two percentages and a fold change differ? |
| [G-screen Table 3](#gscreen) | Compare three methods within each of three datasets | Do overall rankings and the top 1% tell the same story? |

## Which tool does what?

Virtual screening uses computational rules to order structures for review. With a reference structure, one option is to retrieve similar 2D neighborhoods. Another approach grew out of [early geometric matching](https://pubmed.ncbi.nlm.nih.gov/7154081/). Docking programs generate and score possible spatial arrangements called poses. One molecule can have many poses. Before counting the top molecules, check whether a row represents a pose, a molecule or a benchmark task.

| Tool | Input and operation | Question before interpretation |
|---|---|---|
| RDKit | In [similarity.py](../scripts/similarity.py), `read_examples` parses SMILES into graphs and checks duplicates by canonical string. `rank` computes Morgan bit fingerprint similarity | Is the query still in the list? Did alternate spellings get counted twice? |
| [AutoDock Vina](https://pubmed.ncbi.nlm.nih.gov/19499576/) | Docking software used as a comparator. Distinguish native scores from later enrichment metrics | Lower native Vina scores usually rank earlier. Higher AUROC and enrichment are better. Did you reverse the direction twice? |
| [DockM8](https://github.com/DrugBud-Suite/DockM8) | Organizes docking, pose selection, rescoring and consensus. We read its published comparisons | Was one workflow fixed in advance, or was the best selected separately for each task using the answers? |
| [G-screen](https://github.com/seoklab/gscreen) | Uses flexible ligand alignment and protein context for prefiltering. GS-SP is a combined variant. Flexi-LS-align is an alignment baseline | Are dataset and cutoff the same? |
| Python, NumPy and Matplotlib | `csv.DictReader` reads named columns, `np.percentile` summarizes distributions, `figure.png` shows results | Can the source row counts, denominators and axis units be reconciled? |

Both paper exercises begin with published tables. The chapter Python environment is sufficient. Docking engines and large pose libraries are unnecessary.

<a name="cards"></a>
## Step 1 · Rank the classroom cards

**For beginners.** Put stars on the backs of three of eleven cards. Two students independently order the cards by how closely the front resembles a sample card. Only turn them over once the rankings are final. The stars are invented answers. For published benchmarks, ask how positives were measured and whether controls are measured negatives or comparison molecules selected as decoys. Absence of confirmed activity alone cannot establish a negative experimental result.

Set up the [environment](../README.en.md) and work from the repository root. Choose one terminal. After the tests, run the classroom exercise. Use a new output folder name each time. If `first` already exists, replace it in the commands and paths below.

**Windows · PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_screening.py" -v
& $py "$c/scripts/papers_2026.py" classroom --run first
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_screening.py" -v
"$py" "$c/scripts/papers_2026.py" classroom --run first
```

Open `05-computational-chemistry/results/papers-2026/classroom/first/` and follow the evidence in this order.

1. **Keep failures.** `input_log.csv` contains 14 inputs. `broken` fails parsing and `ethanol_copy` duplicates ethanol. Keep 12 structures and remove the propanol query, leaving 11. The log explains why the table got shorter.
2. **Rank.** In `ranking.csv`, `score_r1` and `score_r2` use radii 1 and 2 with 2,048 bits each. `butanol` and `pentanol` both score 0.875 in the first column, occupying places 1 and 2. Their shared midrank is 1.5. This avoids rewarding alphabetical order.
3. **Combine judgments.** [Consensus scoring](https://pubmed.ncbi.nlm.nih.gov/16426063/) combines several judgments. Here we average the two midranks, then rank smaller means first. Butanol has (1.5 + 1)/2 = 1.25 and pentanol has (1.5 + 3)/2 = 2.25. `consensus_rank` gives the new rank. Combining methods can reduce the influence of one method, but similar rules can share mistakes.
4. **Reveal the labels.** The preassigned `card=1` entries are ethanol, pentanol and acetone. They have no measured activity meaning. The scoring functions receive no labels. Use the top three as the main example, then compare one and five places.

![Cumulative marked cards recovered and enrichment over a random draw](screening.png)

*Measured with the chapter's invented labels. The horizontal axis counts cards read from the top. Curves overlap at many positions. The left plot counts marked cards, the right shows fold enrichment over random draws. After all eleven cards both rankings recover three stars and return to enrichment 1.*

## Step 2 · Compute four easily confused metrics

There are N cards and n stars. Reading k cards recovers h stars. In the `k=3` consensus row of `metrics.csv` we have N=11, n=3 and h=2.

| Metric | Intuition and formula | Classroom value |
|---|---|---|
| Precision `precision_pct` | What percentage of reviewed cards have stars? 100 × h/k | 66.67% |
| Enrichment `EF_fold` | How many times the random hit rate? (h/k)/(n/N) | 2.44 fold |
| Relative enrichment `REF_pct` | What fraction of the most stars possible with these places? 100 × h/min(k,n) | 66.67% |
| AUROC | Does a randomly chosen star outrank a randomly chosen unmarked card? A tie counts half | Consensus about 0.604 over all 3 × 8 unlike pairs |

**The two percentages coincide by chance here.** Finding two stars in five cards gives 40% precision and still 66.67% REF. [Early recognition metrics](https://pubmed.ncbi.nlm.nih.gov/17288412/) focus on limited places. The ROC curve, from signal detection, moves a score threshold from high to low and records false positive and true positive rates. [Area under that curve](https://doi.org/10.1148/radiology.143.1.7063747) has the pairwise interpretation above. A random ranking has expected AUROC 0.5. It cannot tell you what the first card will be.

**Why half a card?** At radius 1 two entries tie for first place and only pentanol has a star. With one slot, randomly break the tie many times and about half the draws find a star. `hits_expected=0.5` expresses this expectation. `tied_at_cut` counts entries at the boundary score and `slots_at_cut` counts places available to them. Fixed ID order could give zero or one. Report the tie policy.

### Write a small Python check

From the repository root, enter Python with `& $py` in PowerShell or `"$py"` in Bash. Paste the block, keeping a blank line after the `with` block. Type `exit()` when done.

```python
from pathlib import Path
import csv

base = Path("05-computational-chemistry/results/papers-2026/classroom/first")
with (base / "ranking.csv").open(encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

assert len({r["id"] for r in rows}) == len(rows) == 11
k = 3
positive = sum(int(r["card"]) for r in rows)
top = [r for r in rows if float(r["consensus_rank"]) <= k]
assert len(top) == k, "Tie crosses cutoff. Use evaluate() instead."
hits = sum(int(r["card"]) for r in top)
print(hits, round((hits / k) / (positive / len(rows)), 3))
```

Expect `2 2.444`. CSV values enter Python as strings. `int` converts labels to integers and `float` allows midranks such as 1.5. Braces create a set for detecting duplicate IDs. The last assertion catches a tie that leaves too few or too many rows. Change `k` to 4 to encounter a shared rank of 4.5. Inspect `evaluate` in the [full code](../scripts/screening.py) to see how it assigns the remaining slots.

<a name="dockm8"></a>
## Step 3 · Three literature baselines in DockM8 Fig. 2

Lacour et al., [*DockM8: an all-in-one open-source platform for consensus virtual screening in drug design*](https://doi.org/10.1186/s13321-026-01287-2), 2026-09-18. [Fig. 2](https://link.springer.com/article/10.1186/s13321-026-01287-2/figures/2) · [Table 4](https://link.springer.com/article/10.1186/s13321-026-01287-2/tables/4) · [Author data](https://github.com/DrugBud-Suite/DockM8/blob/3b765ea1122d01b6d3484ea25ec789f4456d8f8a/analysis/data/literature/lit_calc_data_rounded/dekois_complete_metrics.csv) · [Metric definitions](https://github.com/DrugBud-Suite/DockM8/blob/3b765ea1122d01b6d3484ea25ec789f4456d8f8a/analysis/lit_metrics.py)

**Question.** The box plots summarize scores over many tasks. As with two image readers, check that they saw the same images. Select three published comparators and inspect their distributions on DEKOIS 2.0. This exercise skips running DockM8 and computing DockM8-best or DockM8-median. The reported best workflow is a different series from each of these comparators.

Keep the terminal variables above. `--fetch` obtains the rounded table from revision `3b765ea`. `--check` checks local inputs offline. Neither runs the paper analysis.

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" dockm8 --fetch
& $py "$c/scripts/papers_2026.py" dockm8 --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" dockm8 --fetch
"$py" "$c/scripts/papers_2026.py" dockm8 --check
```

**Inspect inputs.** Filter `.local/papers-2026/dekois_complete_metrics.csv` to `Percentile=1.0`, meaning the first 1% of the list. Each selected method has 81 groups in the file. Lowercase `Target`, compare against Table 4 and exclude the two extra groups absent from that table. All three methods must have the same 79 keys. Duplicates cause a stop. During analysis the code checks `Ns = ceil(N/100)` per group. The rounded `ns` comes from the authors' processing of literature records. It cannot recover original molecule-level rankings.

<details><summary>Optional analysis · Reconstruct and compare the baselines</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" dockm8 --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" dockm8 --run first
```

1. In `results/papers-2026/dockm8/first/`, `groups.csv` should have 79 × 3 = 237 rows. Map source columns `N, n, Ns, ns` to N, n, k and h in the classroom exercise.
2. **Check the naming.** In this author script, `EF_calc` is 100 × h/k and `NEF_calc` corresponds to our fold enrichment. Fig. 2 compares `REF`. Identify a column by its formula before relying on an abbreviation.
3. `delta_pp` equals reconstructed REF minus file REF in percentage points. Rounding to three decimals alone should introduce at most about 0.0005 percentage points, plus floating-point error. Investigate file revision, percentages, keys and denominators for larger differences. Preserve discrepant rows.
4. Open `summary_by_model.csv`. Each task contributes one value regardless of library size. Sort 79 values and take the 40th as the median. P10 and P90 bracket roughly the central 80%. The thick line spans P25 to P75. In `figure.png`, points and lines show these summaries and the right panel shows per-group discrepancies. We use linear interpolation. The original whiskers may end at nearby observations.
5. Match the labels `Autodock Vina`, `GlideSP/GlideSP` and `GenScore(ft_0.5)` from the authors' comparator table. Keep series marked `@DockM8` separate.

</details>

<a name="gscreen"></a>
## Step 4 · Two ranking questions in G-screen Table 3

Jung et al., [*G-screen: scalable protein-aware virtual screening through flexible ligand alignment*](https://doi.org/10.1186/s13321-026-01297-0), 2026-09-16. [Table 3](https://link.springer.com/article/10.1186/s13321-026-01297-0/tables/3) · [Structured text at Europe PMC](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13821900/fullTextXML)

**Question.** Imagine an image reader who rarely puts an obvious negative before a positive, but happens to hand you three uninformative images first. Overall ranking and the first few places can tell different stories. Compare GS-SP with AutoDock Vina and Flexi-LS-align within each dataset using AUROC and three early cutoffs. Both articles appeared in Journal of Cheminformatics, [Q1 in Chemistry, Multidisciplinary, 2025 JIF, p. 118](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118). See [how categories were checked](papers-2026.en.md).

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" gscreen --fetch
& $py "$c/scripts/papers_2026.py" gscreen --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" gscreen --fetch
"$py" "$c/scripts/papers_2026.py" gscreen --check
```

**Inspect inputs.** For restricted networks, save the structured text linked above byte for byte as `.local/papers-2026/PMC13821900.xml` and use `--check`. The script reads only `Tab3` from the cached `PMC13821900.xml`. The dataset cell spans six rows. Remember the group name, then read the three selected methods. Expect three rows each for DUD-E, LIT-PCBA and MUV. In `EF0.1%`, `EF1%` and `EF5%` the percentage marks the fraction reviewed. The entries are fold changes. Subtracting a REF percentage from the previous exercise would mix units.

<details><summary>Optional analysis · Compare methods within each dataset</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" gscreen --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" gscreen --run first
```

1. Read `results/papers-2026/gscreen/first/contrasts.csv`. Two comparisons for each of three datasets give six rows. Each difference is GS-SP minus the baseline on that row. Positive values indicate a higher metric.
2. Find two rows within one dataset in Table 3 and calculate `delta_AUROC` and `delta_EF1` by hand. Check whether the two panels in `figure.png` point to the same side of zero. Then examine the 0.1% and 5% cutoffs.
3. Preserve the precision supported by the table. A rounded zero difference cannot establish equivalence. These are aggregates. Treating the six contrasts as independent replicates for significance testing would ignore shared data and unreported task-level uncertainty. Decoy design, prevalence and templates may vary between datasets.
4. These contrasts cannot validate original conformers, docking poses, runtime or experimental hits. Even for identically named datasets, check versions and included tasks before comparing papers.

</details>

## One last question

Would going from one card to three change how you compare the radii? Explain with one classroom row, then give one reason per paper why the classroom number cannot be transferred directly. Record input revision, score direction, tie rule, denominator, result file and steps left undone. If you only inspected the files, write “inputs checked, analysis pending.”

[Back to the paper index](papers-2026.en.md) · [Chapter 5](../README.en.md)
