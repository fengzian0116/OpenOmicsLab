# Applied paper C   From conformational exchange to fluorescence measurements

[中文](application-quantum.md)　[Chapter 5](../README.en.md)　[Word editions](README.md)

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[Writing and submission](submission.en.md)

<a name="cstory"></a>
## C1   Why can one molecule give two separable forms?

[Xu et al., Nature Communications, 2026](https://doi.org/10.1038/s41467-026-69109-5). Look at Figures 1d and 3a, then Figure 4d and [supplementary page 27](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27).

Imagine a spring door with a chair on each side. How comfortable each chair is influences how often it is occupied. The effort needed to push the door affects how quickly people change sides. For two molecular shapes, separate the population question from the exchange-rate question.

Rotation around a single bond can be sufficiently hindered to give long-lived forms called atropisomers. Xu and colleagues label two relative arrangements syn and anti. Inspect their drawings, then trace each form to the corresponding minimum on an energy diagram.

![C1   Invented energies along a conformational coordinate. The two arrows reach the same transition state from different minima.](figures/c1.en.png)

*C1   Invented energies along a conformational coordinate. The two arrows reach the same transition state from different minima.*

| Panel | What to inspect | What to ask |
| --- | --- | --- |
| 1d–f | Exchange times and NMR for 22-NB and 11-NB | How can rotation affect spectral averaging? |
| 3a–c | Two forms of 11-NB-2DMe and their emission | Can the forms be examined separately? |
| 4a,d,g | Known mixtures and spectra over time | Can a signal ratio recover composition? |

Sketch two wells separated by a ridge. Mark the difference between minima. Then draw an arrow from each minimum to the ridge. You need three distinct differences.

<a name="cdft"></a>
## C2   Why use two electronic structure calculations?

Place the nuclei at a chosen geometry and ask how the electrons distribute themselves. Density functional theory (DFT) describes ground-state energy in terms of electron density. Picture a map of occupancy across a classroom. It describes how populated each region is. Practical calculations still approximate interactions between electrons.

Absorption can change the electronic state. Time-dependent density functional theory (TD-DFT) uses the response of the electronic density to a perturbation to estimate excitation energies. Rotation depends on a free energy barrier. The color of emitted light also depends on excited-state structure and energy.

| Term | Meaning for a new reader | Record |
| --- | --- | --- |
| B3LYP | An approximation for exchange and correlation | Implementation, version and task |
| 6-31G(d,p) | A basis for representing orbitals | Which basis is used throughout |
| D3BJ | A dispersion correction | Correction and damping convention |
| S₀, S₁, TS | Ground state, first excited singlet, transition state | Which coordinates describe which state |

Read [Computational details](https://doi.org/10.1038/s41467-026-69109-5) and the [orbital primer](foundations.en.md#qm). For the origins see [Hohenberg and Kohn](https://doi.org/10.1103/PhysRev.136.B864) and [Runge and Gross](https://doi.org/10.1103/PhysRevLett.52.997).

<a name="ccoords"></a>
## C3   Find the twenty coordinate blocks

[Supplementary Data 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM3_ESM.xlsx)   [Supplementary Figure 38](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27)   [Terminal variables](manuscript.en.md#orientation)

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" C --fetch
& "$py" "$c/scripts/applications.py" C --check
& "$py" "$c/scripts/applications.py" C --prepare first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" C --fetch
"$py" "$c/scripts/applications.py" C --check
"$py" "$c/scripts/applications.py" C --prepare first
```

Open the workbook containing `69109`. Its four sheets cover 22-NB, 11-NB, 11-NB-8DMe and 11-NB-2DMe. In each sheet, read the structure in row 1 and the electronic state in row 2. Atoms start in row 5.

| Columns | Labels | Use |
| --- | --- | --- |
| A–D, F–I | S₀ syn, S₀ anti | Two ground-state minima |
| K–N | S₀ TS | Candidate transition structure |
| P–S, U–X | S₁ syn, S₁ anti | Excited-state geometries for separate analysis |

Go to `results/applications/C/prepare/first/`. Compare `22-NB_S0_syn.xyz` with A–D. The first line is the atom count, the second is a comment and the rest give an element and three coordinates. Each of the first two compounds has 44 atoms and each of the other two has 50.

`--prepare` preserves the coordinate scale. The column headers say X, Y and Z. Verify the length unit, charge and multiplicity before electronic structure work. The output `levels.csv` is a blank form.

<a name="cformula"></a>
## C4   Turn a barrier into a waiting time

Starting from syn, subtract its free energy from that of the transition state. For the reverse trip subtract anti instead. With invented free energies for syn, anti and the transition state of 0, 4 and 64 kJ/mol, the two barriers are 64 and 60 kJ/mol. The climb is shorter from the higher minimum.

### Keep units beside the equation

Transition state theory gives a rate for crossing the barrier. With transmission coefficient one, the Eyring expression is k = (kB × T/h) exp(−ΔG‡/RT). For a one-way first-order model, t½ = ln(2)/k. Convert kJ/mol to J/mol by multiplying by 1,000. Use kelvin. Here kB is the Boltzmann constant, h the Planck constant, R the molar gas constant and T the absolute temperature.

**Python**

```python
from math import exp, log
kB, h = 1.380649e-23, 6.62607015e-34
R, T = kB * 6.02214076e23, 298
barrier = (64 - 0) * 1000
k = (kB * T / h) * exp(-barrier / (R * T))
print(round(log(2) / k, 6))
```

Run this at the Python prompt. Expect 0.018439 seconds. Replace the starting value 0 with 4 to get about 0.003670 seconds. An exponential dependence magnifies a difference of just 4 kJ/mol.

These are one-way model half-lives. Equilibration in a reversible system depends on both rates. Fluorescence lifetime concerns another process. See [IUPAC transition state theory](https://goldbook.iupac.org/terms/view/T06470) and [NIST constants](https://physics.nist.gov/cuu/Constants/).

<a name="cplot"></a>
## C5   Check the plot and units on invented data

If you still see the Python prompt `>>>`, enter `exit()` to return to the terminal. Set `c` and `py` as in [your first session](manuscript.en.md#orientation) before continuing.

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" C --demo first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" C --demo first
```

![Exercise C. The left panel shows directional barriers and the right panel shows one-way half-lives for invented examples M1–M4. Each major vertical interval on the right is a factor of ten.](application-c.png)

*Exercise C. The left panel shows directional barriers and the right panel shows one-way half-lives for invented examples M1–M4. Each major vertical interval on the right is a factor of ten.*

Find M1 in `results/applications/C/demo/first/directions.csv`. Read `start` before checking the two `barrier_kJ_mol` values, 64 and 60. In M3 the higher syn minimum gives a shorter time in that direction. Identify each minimum from its label, never its position.

For the syn rows of M1 and M2, barriers of 64 and 84 kJ/mol give about 0.0184 seconds and 59.1 seconds. Use that contrast to explain the logarithmic axis in your caption.

`minus_0_1_s` and `plus_0_1_s` recompute the time after shifting the barrier by 0.1 kJ/mol in either direction. This is a rounding check, with no statistical confidence level.

<a name="cdata"></a>
## C6   Recalculate both directions in Figure 38

Open [page 27 of the supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27). Table 2 at the top gives potential energy extrema. Use the free energies in Figure 38 below it. Locate syn, anti and TS by label. For 11-NB-8DMe the left minimum is anti.

Duplicate `levels.csv` inside `prepare/first` as `filled.csv`. Keep the headers and four names. Transcribe only the three energy levels. Keep half-lives hidden. Ask a second reader to transcribe independently and compare every cell.

| Header | What goes in the column |
| --- | --- |
| `compound` | Preserve the compound name and case. |
| `syn_kJ_mol` | Minimum labeled syn in this panel. |
| `anti_kJ_mol` | Minimum labeled anti. One minimum must be zero. |
| `ts_kJ_mol` | Relative free energy at the transition state. |

**Windows PowerShell**

```powershell
$f = "$c/results/applications/C/prepare/first/filled.csv"
& $py "$c/scripts/applications.py" C --run first --levels "$f"
```

**WSL2 Bash**

```bash
f="$c/results/applications/C/prepare/first/filled.csv"
"$py" "$c/scripts/applications.py" C --run first --levels "$f"
```

Inspect eight rows in `C/paper/first/directions.csv`. Compare in matching units. For 22-NB the authors show about 186 ns from syn and 101 ns from anti. Check direction first, then rounding and temperature.

<a name="cquant"></a>
## C7   Separate the original protocol from a single point

[Original computational details](https://doi.org/10.1038/s41467-026-69109-5)   [DFT in PySCF](https://pyscf.org/user/dft.html)   [Transition states and frequencies](https://www.faccts.de/docs/orca/6.1/tutorials/react/tsopt.html)

The authors used Gaussian 16 for optimization, D3BJ dispersion-corrected B3LYP/6-31G(d,p) calculations and frequencies. Shermo supplied free energies at 298 K, with a reported zero-point energy scale factor of 0.9806. Excited states used TD-DFT. Check software access and original inputs before attempting a repeat.

### Check one electronic energy at fixed coordinates

Use this separate exercise only after confirming Å coordinates, a neutral molecule and a closed-shell singlet. Save it as `point.py` at the repository root. It omits optimization and free energy corrections.

```python
from pathlib import Path
from pyscf import gto, dft
folder = Path("05-computational-chemistry/results/applications/C/prepare/first")
xyz = (folder / "22-NB_S0_syn.xyz").read_text().splitlines()
assert int(xyz[0]) == len(xyz) - 2
mol = gto.M(atom="\n".join(xyz[2:]), basis="6-31g**", unit="Angstrom",
            charge=0, spin=0)
job = dft.RKS(mol)
job.xc = "b3lyp"
energy = job.kernel()
if not job.converged:
    raise RuntimeError("SCF incomplete")
print("Single point (Eh)", energy)
```

Use `& $py point.py` in PowerShell or `"$py" point.py` in Bash. This example omits D3BJ. Verify the B3LYP convention separately. Keep this single-point energy out of `levels.csv`. This optional calculation has not been run for this course.

<a name="cenergy"></a>
## C8   From an output file to relative free energy

Find termination and convergence messages first. Even an incomplete optimization may end in a precise-looking number. Give each structure a row recording its geometry, method, temperature, thermal corrections and the source of its total free energy.

### Subtract like quantities

Electronic energy gives only part of the picture. Gibbs free energy G also reflects thermal motion and entropy at a specified temperature. If the output already reports corrected total G, do not add the correction twice. These invented totals refer to one molecule under identical conditions in hartree (Eh).

```python
g = {"syn": -200.000, "anti": -199.998, "TS": -199.974}
factor = 4.3597447222060e-18 * 6.02214076e23 / 1000
zero = min(g["syn"], g["anti"])
for key, value in g.items():
    print(key, round((value - zero) * factor, 3))

print("reverse", round((g["TS"] - g["anti"]) * factor, 3))
```

Expect syn 0.0, anti 5.251 and TS 68.263 in kJ/mol. The reverse barrier is 63.012 kJ/mol. Subtract before rounding. The factor combines joules per hartree with the number of molecules per mole and converts to kilojoules.

The authors used Shermo for thermochemistry. Coordinates alone do not contain these free energies. Check versions, frequencies, low-frequency treatment and standard state. See the [Shermo paper](https://www.sciencedirect.com/science/article/pii/S2210271X21001080) and [NIST energy constant](https://physics.nist.gov/cgi-bin/cuu/Value?hr).

<a name="cspectrum"></a>
## C9   Estimate composition from fluorescence

Read [Figure 4](https://www.nature.com/articles/s41467-026-69109-5/figures/4). For 11-NB-2DMe in acetonitrile, the characteristic emission wavelengths are 342 nm for syn and 365 nm for anti. Calibrate with mixtures of known composition before interpreting an unknown. This is the same logic as constructing a standard curve from known protein concentrations. The line in Figure 4d explains about 98% of the variation in signal ratio in the calibration data (R² = 0.9808). Test prediction error separately on new mixtures.

The calibration on [supplementary page 46](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=46) is specific to the authors’ system. Let R be I₃₆₅ divided by I₃₄₂ and x the percentage of syn. From R = 1.49628 − 0.01045 × x, obtain x = (1.49628 − R) / 0.01045. Here x ranges from 0 to 100.

![C9   Line from the published equation. Move right from the invented ratio 0.97378, then down to read the syn fraction.](figures/c9.en.png)

*C9   Line from the published equation. Move right from the invented ratio 0.97378, then down to read the syn fraction.*

**Python**

```python
def syn_percent(ratio):
    value = (1.49628 - ratio) / 0.01045
    if not 0 <= value <= 100:
        raise ValueError("Outside the calibration range")
    return value

print(round(syn_percent(0.97378), 2))
```

The invented ratio 0.97378 should give 50.0. For an optional paper check, choose one row of Table 4a. Enter its ratio and compare with the syn percentage at the same time. Flag out-of-range estimates. Do not clip 103% to 100%.

A ratio addresses composition. Estimating the mass of each form also requires concentration and volume. Recheck calibration when changing the solvent, compound or instrument conditions.

<a name="cpredict"></a>
## C10   Hold back three mixtures to check prediction

A ruler can be straight and still start at the wrong mark. A calibration can fit well and still give biased predictions for a new batch. Check the fitted relationship on mixtures that played no part in fitting it. Use this separate invented line for practice.

### Fix the equation before revealing the labels

Assume the first batch gave R = 1.50 − 0.01 × x, with x the percentage of syn. Enter the new ratios and stop after the first `print`. Save the predictions before revealing the labels and typing the rest.

```python
ratios = [1.28, 1.03, 0.67]
predicted = [round((1.50 - r) / 0.01, 4) for r in ratios]
print(predicted)
known = [20, 50, 80]
errors = [p - x for p, x in zip(predicted, known, strict=True)]
print(errors)
print(round(sum(abs(e) for e in errors) / len(errors), 2))
```

![C10   Three invented samples. A leftward bar means underestimation. Inspect each error before averaging.](figures/c10.en.png)

*C10   Three invented samples. A leftward bar means underestimation. Inspect each error before averaging.*

Predictions are 22%, 47% and 83%. Prediction minus known composition gives +2, −3 and +3 percentage points. The signed mean is about +0.67 because opposite errors cancel. The mean absolute error is 2.67 percentage points and describes the magnitude of a typical error.

Three mixtures illustrate arithmetic only. Report the calibration range, independent batches, repeated readings and failures. Three readings of a single mixture still represent one batch.

<a name="cwrite"></a>
## C11   Connect the calculations to the experiment

### Start with an overclaim

“The higher barrier makes the sample brighter” skips two steps. A high exchange barrier may help the forms stay separate during observation. Brightness also depends on how much light is absorbed and how often excitation produces emission.

| Figure plan | Evidence | What to investigate |
| --- | --- | --- |
| 1   Separation | Two minima, a transition state and both barriers | Imaginary frequencies at a minimum or the wrong transition mode |
| 2   Assignment | Isolated forms, absorption and emission spectra | Overlapping bands, concentration effects or impurities |
| 3   Composition | Calibration and independently reserved mixtures | A systematic shift between batches |

For a fresh calculation, inspect minima for significant imaginary frequencies. For a proposed transition state, check for one imaginary mode with the intended motion and verify the path toward both minima. Coordinates alone cannot establish these checks.

### Classroom Results example

In the one-way model at 298 K, the two M1 half-lives were approximately 18.4 and 3.67 ms. The difference arose from the starting free energies. Relating exchange to changes in emission requires spectra and an independent calibration under matched conditions.

Label reported, recalculated and independently measured values separately. Try the [Discussion exercise](submission.en.md#cms), then [plan your own study](submission.en.md#original).

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[Writing and submission](submission.en.md)
