# Chapter 5   Write a research paper with three published studies

[中文](manuscript.md)　[Chapter 5](../README.en.md)　[Word editions](README.md)

[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)

<a name="tracks"></a>
## Choose the paper you want to write

Imagine that a draft is due at your next lab meeting. Open a new document and start with a working title and a caption for Figure 1. Pick the study that best matches the evidence you can obtain.

| Track | Working title to explore | The figure that carries the argument |
| --- | --- | --- |
| [A   Find a ligand](application-screening.en.md#ahit) | From virtual screening to cellular evidence for a muscle protein ligand | Trace EN10 in Yim et al. from successive shortlists to a measured signal. |
| [B   Docking and MD](application-docking-md.en.md#bpose) | How does menthol affect the TRPV5 calcium channel? | Compare a structure, a pose, four simulations and channel currents. |
| [C   Quantum chemistry](application-quantum.en.md#cstory) | Why can two conformers be isolated and distinguished by fluorescence? | Connect a barrier to an exchange time and a spectral calibration. |

### What should you hand in first?

For A, write that the authors shortlisted 34 candidates from about 230,000 compounds. Circle 34 and add “sent for validation.” Now locate the experiment in Figure 2 that supports EN10. You have the beginnings of two Results paragraphs, each requiring a different kind of evidence.

For the first draft, submit a sourced figure, a Methods paragraph, a Results paragraph and one alternative explanation. Then use the [proposal sheet](submission.en.md#original) to identify the new evidence your own paper would contribute.

New to the terminal? Start with [your first session](manuscript.en.md#orientation). For background, see [data interpretation](foundations.en.md), [fingerprints](foundations.en.md#bits) or [quantum chemistry](foundations.en.md#qm).

<a name="map5"></a>
## Find the exact evidence in each paper

All three papers appeared in Nature Communications. In the 2026 release of JCR, its 2025 JIF quartile is Q1 in Multidisciplinary Sciences, SCIE. Check the JIF Quartile column on [page 655](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655). A quartile belongs to a journal, category and year.

**A   Yim et al., 26 May 2026.** [Discovery of a KLHL41 Ligand for Muscle Specific Protein Degradation](https://doi.org/10.1038/s41467-026-73252-4)

Read Figures 1 and 2a–d. Locate the two sets of raw readings on `Fig. 2d` in Source Data. Submit a screening flow chart, thermal curves and a group contrast at 55 °C.

**B   Méndez-Reséndiz et al., 18 March 2026.** [Molecular mechanism of menthol-induced TRPV5 channel inhibition](https://doi.org/10.1038/s41467-026-70759-8)

Read Figure 4d and Supplementary Figure S9. Open `Figure S9-panel e`. Submit a structural annotation, four traces and a table comparing alternative analysis windows.

**C   Xu et al., 31 January 2026.** [Fluorescence mapping of atropisomer populations enabled by through-space conjugation](https://doi.org/10.1038/s41467-026-69109-5)

Read Figures 1d, 3a and 4d and Supplementary Figure 38. Calculate directional barriers and one-way half-lives. Explain what a fluorescence calibration adds.

We inspected the papers and workbook structures. Teaching plots use invented data. Reanalysis of the published measurements is optional and remains for the reader.

<a name="orientation"></a>
## Your first session, from a plot to a sentence

[Clone the repository and install the environment](../README.en.md#first-run). Work one level above `05-computational-chemistry`. In a new terminal after setup, choose one block for your system. Keep the quotation marks around paths.

**Windows PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_applications.py"
& $py "$c/scripts/applications.py" A --demo first
```

**WSL2 Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_applications.py"
"$py" "$c/scripts/applications.py" A --demo first
```

`$c` points to this chapter and `$py` selects its Python. Look for 12 passing [tests](../tests/test_applications.py), `OK` and `"status": "complete"`. Open `results/applications/A/demo/first/figure.png` inside the chapter. Locate both means at 55 °C and read `contrast55.csv` in the same folder.

> Write “In the teaching data, mean normalized signal was 28 percentage points higher for C04 than for the control at 55 °C.” The reader can now identify the comparison, units and source.

For a second run, replace `first` with `second` in both command and path. For B or C, keep the first three lines and use the demo command in that lesson. Reuse these variables throughout. Adjust `$py` if you installed elsewhere.

<a name="boundaries"></a>
## Keep your evidence separate from the authors’

| Command | What you actually did | Record it as |
| --- | --- | --- |
| `--demo` | Ran the method on invented data | A classroom illustration |
| `--fetch` | Downloaded a missing workbook, checked its digest and layout | Input verified |
| `--check` | Checked the local copy offline | No result recalculated |
| C with `--prepare` | Exported coordinates and a blank energy sheet | Inputs ready, electronic structure pending |
| `--run` | Analyzed the workbook or your own transcription | Name the panel and report the difference |

### Locate the inputs before interpreting the output

The [workshop script](../scripts/applications.py) stores inputs in `.local/applications/` inside this chapter. If a download fails, follow the source link in the lesson and save the original filename there. Run `--check`. If SHA-256 differs, retain the original and consult the [download manifest](../scripts/application_inputs.py). Resaving a workbook can change its bytes.

Look under `results/applications/CASE/MODE/NAME/`. Modes are `demo`, `prepare` and `paper`. Inspect `summary.json` for provenance, hashes, versions and status. After a failure, diagnose the cause and rerun under a fresh name.

The three articles carry [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/). Check each supplement separately. Cite the papers and verify permissions before reusing a figure or table.

[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)
