# Optional paper exercises · Questions you can check in five 2026 papers

[中文](papers-2026.md) · [Chapter 5](../README.en.md) · [Foundations](foundations.en.md) · [Input code](../scripts/paper_inputs.py) · [Analysis code](../scripts/papers_2026.py) · [Synthetic tests](../tests/test_papers_2026.py)

For your first paper, narrow the task to one line in one figure. These are **partial reproduction plans**. We checked the articles, upstream files, hashes and input schemas. We used synthetic examples for the calculation tests. No fits, fingerprints or energies were computed from the paper data. Numbers from the authors' files are comparison targets.

## Choose one paper

| Starting point | First online publication and target | Journal and JIF quartile with page links |
|---|---|---|
| [I can read a line plot](#liquid) | 2026-04-09 · Zhou et al., [slopes in Fig. 6](https://doi.org/10.1038/s41467-026-71210-8) | Nature Communications · [Multidisciplinary Sciences, Q1, p. 655](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655) |
| [I finished fingerprints](#bits) | 2026-03-02 · Li et al., [FreeSolv vocabulary associated with Fig. 1E](https://doi.org/10.1186/s13321-026-01170-0) | Journal of Cheminformatics · [Chemistry, Multidisciplinary, Q1, p. 118](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [I want to audit screening](virtual-screening.en.md#dockm8) | 2026-09-18 · Lacour et al., [DockM8 Fig. 2 baselines](https://doi.org/10.1186/s13321-026-01287-2) | Journal of Cheminformatics · [Chemistry, Multidisciplinary, Q1, p. 118](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [I want to study early ranks](virtual-screening.en.md#gscreen) | 2026-09-16 · Jung et al., [G-screen Table 3](https://doi.org/10.1186/s13321-026-01297-0) | Journal of Cheminformatics · [Chemistry, Multidisciplinary, Q1, p. 118](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [I finished the H₂ scan](#lih) | 2026-06-15 · Tancara et al., [LiH reference energies related to Fig. 2](https://doi.org/10.1021/acs.jctc.6c00197) | Journal of Chemical Theory and Computation · [Physics, Atomic, Molecular & Chemical, Q1, p. 757](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=757) and [Chemistry, Physical, Q2, p. 125](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=125) |

**How can I verify the quartiles?** We selected papers by first formal online publication. Journal categories use [Clarivate's 2026 JCR release](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/) for the **2025** metric year. We checked [UEFISCDI's public category table](https://uefiscdi.gov.ro/scientometrie-reviste) on 2026-12-13. If the PDF opens on the first page, search for the full journal name and category. Read `JIF Quartile`. The adjacent `AIS Quartile` measures something else. Q1 here refers to the journal in the named category. JCTC is Q2 in physical chemistry. Check the category when choosing LiH.

**Both virtual screening papers have a [dedicated lab](virtual-screening.en.md).** Start with eleven cards offline. Its final sections explain the `dockm8` and `gscreen` inputs, commands and interpretation. The next three sections cover liquid, fingerprints and LiH.

## Start with an offline self-test

Follow the [installation instructions](../README.en.md) and use one command block from the repository root. The exercises use the existing environment. They require no sign-in, API keys, Excel, GPU or quantum computer.

**Windows · PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_papers_2026.py" -v
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_papers_2026.py" -v
```

Expect five tests and `OK`. They cover a corrupted file, a log fit with a missing row, unequal bit sets with equal sizes, two artificial sets of energy levels and error arithmetic on a mock table. The tests passed on Windows and WSL2. Each exercise has two stages.

1. **Prepare.** `--fetch` obtains only the pinned data for that exercise in the chapter's `.local/papers-2026/` and verifies SHA-256 and structure. `--check` repeats verification offline. Stop here if you only want to inspect the inputs. Analysis commands are in the expandable sections.
2. **Calculate.** Readers can optionally use `--run first` to write `results/papers-2026/TASK/first/` under the chapter. TASK is `liquid`, `bits` or `lih`. Use `--run second` for another attempt. Check `status`, versions and input hashes in `summary.json`. A `complete` run still needs comparison against the published data.

If network access is limited, save the files from the original links below under their original names, keep their bytes intact and use `--check`. Avoid saving a GitHub web page as CSV. For checksum mismatches, keep the original and check for a login page, changed line endings or a different revision. The scripts read data without running third-party code. The repository excludes author data, published figures and third-party scripts. Follow each source's terms for citation and reuse.

<a name="liquid"></a>
## A · Why does diffusion slow down as temperature changes?

Zhou et al., [*Configurational entropy and Adam-Gibbs relation for quantum liquids*](https://doi.org/10.1038/s41467-026-71210-8) · [Fig. 6](https://www.nature.com/articles/s41467-026-71210-8/figures/6) · [Publisher's Source Data ZIP](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-71210-8/MediaObjects/41467_2026_71210_MOESM3_ESM.zip)

**Scope.** The authors used OpenMM to study a liquid with two particle types. Start from their summarized diffusion coefficients, fit the main panel of Fig. 6 using Eq. 35 and compare parameter A with the inset. Our 64-particle box has different composition and state points. This task cannot validate trajectory generation, entropy estimation or the treatment of nuclear quantum effects.

**Origin and purpose.** [Adam and Gibbs in 1965](https://doi.org/10.1063/1.1696442) studied how collective rearrangements in glass-forming liquids relate to temperature. The diffusion coefficient D describes how fast particles spread over long times. Configurational entropy concerns the number of accessible arrangements. The paper tests an exponential relation between these quantities. The input already contains `x = N/(T S_conf)` in the authors' reduced units. Dividing again by temperature or particle number would change the axis.

**For beginners.** Picture a crowded classroom where people need to trade seats. With few empty places, moving often requires a coordinated shuffle. This suggests why options for rearrangement might matter for mobility. The paper has four groups with different quantum parameters. Compare within each group first. Pooling them would mix four different classrooms. Points close to a line can support a useful description, but cannot establish the cause on their own.

**Why a logarithm?** If D falls from 100 to 10 to 1 at equal steps, the decreases are 90 and 9. Both steps divide D by ten. Taking the natural logarithm ln gives equal decreases of about 2.303. Write `ln(D) = b − A x`. The slope is `−A`. [Least squares](https://www.york.ac.uk/depts/maths/histstat/legendre.pdf) selects the line with the smallest sum of squared vertical gaps. We give each valid temperature equal weight in log space. A residual is the observed log value minus the fitted one.

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" liquid --fetch
& $py "$c/scripts/papers_2026.py" liquid --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" liquid --fetch
"$py" "$c/scripts/papers_2026.py" liquid --check
```

**Read the data first.** In `SourceData_Fig6.csv` the first line begins with `#` and the second line contains the headers. In `panel=main`, `D_A` refers to diffusion of type A particles. In `panel=inset`, `A` is a fitted parameter. In group `h_c` at `T=0.498869`, `D_A` is `nan`. Zero has no finite logarithm. The authors' `ln_D_fit` is model output. Filling the blank with it would let the answer influence the test. The script records and excludes this single missing observation and stops for unexpected input changes.

<details><summary>Open later to run and interpret the fit</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" liquid --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" liquid --run first
```

1. Inspect `points.csv` under `liquid/first/`. Expect 10, 14, 12 and 7 valid points in `classical, h_a, h_b, h_c` respectively, 43 in total. Check temperature and group membership. Inset rows must stay out of the fit.
2. Read `A`, `A_inset` and `delta_A` in `fits.csv`. The authors' inset lists 1.942662 for the classical group. Check the sign using `A − A_inset`. Report all four differences and the largest absolute difference. Keep reference and calculated values separate.
3. In `figure.png` the left panel shows lines on a natural log scale. The right panel shows residuals. A curved residual pattern suggests systematic variation that a line missed. If slopes differ by a factor near 2.303, check for base-ten logs. Check rounding, point selection and weights. Label unspecified fit details as unknown. Avoid removing points after seeing the result to improve agreement.
4. For a sensitivity exercise, separately drop the leftmost point in each group. Preserve the primary analysis first. Report how much the conclusion depends on that single point. Different temperatures do not provide independent repeats at a single temperature.

</details>

<a name="bits"></a>
## B · Which bits light up in the vocabulary?

Li et al., [*Collision-free morgan fingerprints: a principled approach to enhance machine learning performance and interpretability in chemistry*](https://doi.org/10.1186/s13321-026-01170-0) · [Author inputs and vocabularies at dea2dbb](https://github.com/Shifa-Zhong/CF-MF-project/tree/dea2dbb6c18fd3f3898fb80897b97245d3dc96d6/vocab) · [Generation logic](https://github.com/Shifa-Zhong/CF-MF-project/blob/dea2dbb6c18fd3f3898fb80897b97245d3dc96d6/vocab/vocab.ipynb)

**Origin and purpose.** [Morgan fingerprints](foundations.en.md#bits) map local neighborhoods to a finite set of indices. The authors vary length with dataset and radius. Take the lengths associated with Fig. 1E as inputs to rebuild the folded vocabulary for one dataset. We check **which indices are occupied**. Searching for a minimum length, reconstructing the entire figure, computing the Fig. 1B collision rate and fitting predictive models are outside this exercise.

**For beginners.** Two field surveys each report three species. One names pine, fir and fern. The other names pine, fir and moss. A comparison of “3 versus 3” misses both a disappearance and an arrival. Compare the individual indices. Also, two labels on one drawer still light up only one indicator. Agreement with the authors' index set alone cannot establish that every structure is collision-free.

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" bits --fetch
& $py "$c/scripts/papers_2026.py" bits --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" bits --fetch
"$py" "$c/scripts/papers_2026.py" bits --check
```

**Read the files first.** `vocab/freesolv.csv` contains 642 molecule records. Use only `smiles`, retain all rows and leave the experimental properties out of the analysis. The other files are `vocab/vocabularies/freesolv_CF-MF_r{1,2,3}_vocab.json`. Their `metadata` supplies these reference values.

| Radius in bonds | Length set by authors | Distinct folded indices in author file |
|---|---:|---:|
| 1 | 1,030 | 472 |
| 2 | 5,380 | 1,582 |
| 3 | 10,840 | 2,758 |

<details><summary>Open later to rebuild and compare the vocabulary</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" bits --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" bits --run first
```

1. The [RDKit Morgan generator](https://www.rdkit.org/docs/cppapi/namespaceRDKit_1_1MorganFingerprint.html) uses chirality off and the corresponding length for each radius. Collect on-bits for every row and take the union. Use the keys in `fragments` as references. Reindexed `bit_position` entries and unfolded integers belong to different numbering systems.
2. Open `bits/first/vocabulary.csv`. `missing` counts author indices absent from your set. `extra` counts the reverse. Both must be zero for set equality. Files such as `indices_r1.txt` preserve actual zero-based indices. `utilization` is the occupied count divided by length.
3. For disagreements, check revision, SMILES edits by spreadsheet software, radius and length pairing, then chirality, hydrogen handling and RDKit version. For parsing failures, locate the reported line in the original. Avoid silently dropping it. Reordering rows cannot change a set union.
4. To study collisions, use the [advanced lab's own structures](advanced.en.md) and compare distinct identifiers before and after folding. This count answers a different question from utilization. Vocabulary agreement alone cannot establish a gain in prediction performance.

</details>

<a name="lih"></a>
## C · Can two “exact” energy curves differ?

Tancara et al., [*Counterdiabatic ADAPT-VQE for Molecular Simulation*](https://doi.org/10.1021/acs.jctc.6c00197) · [Open text and Fig. 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13374034/#fig2) · [LiH workbook at 2ec51e4](https://github.com/jervaal/cd-adapt-vqe/tree/2ec51e49e0c430626b0e037dd4b5ea64346f6709/cd_adapt_vqe/data/LiH) · [Reference solver](https://github.com/jervaal/cd-adapt-vqe/blob/2ec51e49e0c430626b0e037dd4b5ea64346f6709/cd_adapt_vqe/cd_adapt_vqe/solver.py)

**Origin and purpose.** This paper uses counterdiabatic ideas for steering quantum states in a variational algorithm that selects operators incrementally. Exact diagonalization supplies a benchmark. Building on [orbitals and configurations](foundations.en.md#qm), we use PySCF to check the reference energies and error column at ten distances in the published `l=1` workbook associated with Fig. 2. Approximate energies come from the authors. We skip quantum circuits and performance comparisons.

**For beginners.** Allocate rooms to four people in a building with five double rooms. Finding the cheapest arrangement for four people differs from finding the cheapest total cost if occupancy can be anything from zero to ten. Four people represent neutral LiH's four electrons. Five spatial orbitals supply ten spin orbitals. You still need to specify how many electrons may occupy them. Even equal minima would not make the two constraints equivalent.

**Why compute two columns?** The article describes four electrons in five spatial orbitals. In the published solver, `exact_energy()` takes the lowest eigenvalue of the mapped matrix without explicitly selecting four electrons in that function. Compare the neutral sector with the lowest value over electron counts in the same orbitals. Keep the neutral orbitals and nuclear constant fixed throughout. These are unsuitable for interpreting separately optimized ionic curves.

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" lih --fetch
& $py "$c/scripts/papers_2026.py" lih --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" lih --fetch
"$py" "$c/scripts/papers_2026.py" lih --check
```

**Read the table first.** Columns A through E of the first worksheet in `LiH_CD_ADAPT_Curva_Disociacion_l1.xlsx` contain distance in Å, qubit count, reference total energy, approximate total energy and absolute error. The last three use Hartree, Ha or Eₕ. Preserve all ten original distances between 0.8 and 1.8 Å instead of rounding them from an axis. The folder also contains second-order files. Choose the filename above.

<details><summary>Open later to calculate and interpret energies</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" lih --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" lih --run first
```

1. At each separation, use the first five spatial orbitals of neutral `spin=0` STO-3G RHF. Freeze no occupied orbitals. Obtain the one- and two-electron terms and the constant via [CASCI](https://pyscf.org/user/mcscf.html). The constant already includes nuclear repulsion. Adding it again would double count.
2. For each electron number N use α and β counts with the smallest absolute spin projection. With a spin-independent Hamiltonian this covers a component of each spin multiplet. Use [PySCF FCI](https://pyscf.org/pyscf_api_docs/pyscf.fci.html) to find the minimum in each sector. Stop on any convergence failure. “Full” applies within the selected orbital space.
3. Read `lih/first/energy.csv`. Check `error_check_Eh = |D − C| − E` for differences beyond rounding. C, D and E are spreadsheet columns. Find the largest absolute value of each of `delta_neutral_Eh` and `delta_lowest_Eh` and record the distance. `lowest_N` records one electron count attaining the minimum.
4. The curves may overlap on the left of `figure.png`. The right panel shows deviations from the reference. If only the cross-sector minimum agrees closely, document the difference and examine particle-number constraints. If both differ, check Å versus bohr, nuclear repulsion, active orbital order and convergence. Agreement with a reference column cannot establish accuracy of the approximate algorithm.

</details>

## Write a one-page check

Use four lines per exercise. Write “uncomputed” if you stopped at input checking.

- Which article, figure or table, rows and data revision did I check?
- Which method, units and inclusion rule did I use? What would invalidate the comparison?
- What are my values, the authors' references and the differences? Where is the largest discrepancy?
- What remains unchecked? Which command, inputs and versions would someone else need?

[Back to Chapter 5](../README.en.md) · [Validation of the original labs](validation.md)
