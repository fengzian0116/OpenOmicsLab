# Advanced labs · Does a conclusion survive one change?

[中文](advanced.md) · [Setup and first labs](../README.en.md) · [Capstone](capstone.en.md) · [Teaching sources](teaching-sources.md)

Make three predictions on paper. Can a different starting state reverse the time-step effect? Does shortening a fingerprint always change the order? If two basis sets give the same coarse minimum, can we dismiss basis dependence?

## Run and redraw

Use the dedicated environment from the introductory guide. Start at the repository root and choose one shell. Adjust `venv` if you changed the environment name. These CPU labs need no additional data downloads.

**PowerShell**

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
```

**PowerShell**

```powershell
& $py "$c/scripts/study.py" all
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" all
```

To run just one study, use the command in its section below. Both paths write into `md`, `similarity` and `h2` under `05-computational-chemistry/results/study/`. Repeating a command overwrites the corresponding outputs. Add `--out 05-computational-chemistry/results/repeat` for a separate parent. Each `summary.json` records status, settings, versions and SHA-256 digests for inputs, scripts and data. Check for `status` equal to `complete` before reading `plot.csv` and `figure.png`.

The next command verifies those files and redraws from the plot tables without rerunning the calculations. Replace `all` with the lab name if you only ran one. On `checksum mismatch` check for changed scripts, edited CSVs or the wrong output directory. Keep the originals and rerun in a fresh directory. Leave the checksums intact.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" all --redraw
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" all --redraw
```

## 1 · Do 51 frames count as 51 independent replicates?

Read the [plan recorded before these runs](study-plan.md). The [calculation](../scripts/replicates.py) starts trajectories at 1, 2 and 4 fs from each of five new states. Within a state all three share positions and velocities. At 1 ps duration this gives 1,000, 500 and 250 integration steps. All three sample every 20 fs from time zero.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" md
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" md
```

For `md/101/dt4.csv`, take the largest absolute change in `total_kJ_mol` from the first row and divide by that row's `kinetic_kJ_mol`. Call it R₄. Repeat for `dt1.csv` to get R₁. In `md/plot.csv`, D = R₄ − R₁. Multiply by one million to read the scale in ppm. On Windows, seed 101 gives roughly 50.48 − 3.21 = 47.27 ppm.

![Energy deviations for five starting states and two sampling intervals](study-md.png)

*Figure 4 · Each line on the left represents one starting state. Each pair of bars on the right samples the same trajectories every 20 or 40 fs.*

The suffix on `lag1`, `lag2` and `lag4` denotes the integration step. Each column gives the Pearson correlation of the first 50 temperatures with the last 50, a lag of 20 fs. Values near 0.92–0.97 indicate that neighbors are similar. A trend can also raise this correlation. It cannot by itself give an effective sample size. Each of five starting states contributes one primary difference.

**Transfer question.** Can coarser sampling only decrease R and D?

<details><summary>Answer and counterexample</summary>

Keeping alternate frames from time zero restricts the maximum to a subset, so R can only fall or stay the same. D subtracts two such fractions. They can fall by different amounts. If R₄ falls from 50 to 49 and R₁ from 5 to 2 ppm, D rises from 45 to 47 ppm. Coarser sampling can miss peaks. Check `D_thin` and the measured comparisons in the [capstone](capstone.en.md).

</details>

## 2 · How do ties, rank changes and collisions differ?

The [script](../scripts/representations.py) keeps the propanol query and duplicate policy fixed. Cross radii 1 and 2 with 128 and 2048 bits. Each setting is compared with radius 2 at 2048 bits. To isolate bit length, compare rows at the same radius.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" similarity
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" similarity
```

- **Folding.** Pool distinct sparse Morgan identifiers across the 12 structures. Take each identifier modulo the fingerprint length to find its bit index. The script checks that this reproduces RDKit's on-bits for each molecule. `lost` is distinct identifiers minus occupied bits. Three identifiers sharing one bit cost two distinctions. Repeated occurrences of one identifier do not count. This cannot detect collisions that predate folding.
- **Ranking.** Excluding the query leaves 11 structures and 11 × 10 / 2 = 55 unordered pairs. `tied_pairs` counts equal scores. `strict_flips` counts pairs strictly ordered both times with opposite directions. `moved` counts molecules whose positions change after alphabetical tie-breaking. The denominators are 55, 55 and 11 respectively.

![Lost distinctions, ties, rank changes and strict reversals for four settings](study-similarity.png)

*Figure 5 · Left bars describe each representation. Right bars use one common reference. Counts have different units and cannot be added.*

Find `acetone` in `similarity/ranks.csv`. At radius 2, shortening the fingerprint raises its score from about 0.167 to 0.273 and moves it from tenth to seventh. It passes three molecules. Four positions change while the top three stay fixed. A different order cannot establish a change in experimental properties.

**Transfer question.** Which two rows refute the claim that shortening a fingerprint must change the ranking?

<details><summary>Answer</summary>

Compare the two radius 1 rows. The order of all eleven molecules is identical across bit lengths. Each shows two changes on the right because the reference uses radius 2. Equal summary counts alone cannot establish identical orders. Compare IDs and ranks in `ranks.csv`.

</details>

## 3 · Can a shared coarse minimum rule out basis dependence?

The [script](../scripts/grids.py) holds charge, spin and RHF fixed. Solve independently at every integer distance from 45 through 165 pm. This gives 121 points per basis and 242 in all. From `h2/points.csv` select points at 10, 2 and 1 pm spacing to make subsets with 13, 61 and 121 points. Shared grid points preclude treating the grids as independent measurements.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" h2
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" h2
```

![Sampled minima in two bases and their energy differences from the respective fine references](study-h2.png)

*Figure 6 · Spacing runs from coarse to fine on the left. Markers are offset horizontally to avoid overlap. Each bar on the right refers to the 1 pm minimum in its own basis.*

Both bases select 75 pm on the 10 pm grid. At 2 pm spacing, STO-3G gives 71 pm and 6-31G gives 73 pm. The 1 pm grid reproduces these two values. The coarse grid hid a 2 pm difference. The coarse energy exceeds its reference by 3.543 kJ/mol for STO-3G and 0.742 kJ/mol for 6-31G. Agreement at the last two spacings cannot establish sub-picometre accuracy, the basis-set limit or an experimental bond length.

**Introduce a failure.** The normal cap is 50 SCF iterations. The following command permits only one. Expect a nonzero exit. Choose a fresh destination and change the last directory name on repeat runs. Run separately from any stop-on-error batch.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" h2 --max-cycle 1 --out 05-computational-chemistry/results/scf-trial
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" h2 --max-cycle 1 --out 05-computational-chemistry/results/scf-trial
```

On this machine the first basis had unconverged points. Look for `False` in `results/scf-trial/study/h2/points.csv` and `failed` in `summary.json`. No figure is generated. Check convergence even if energies resemble those in a successful run. Return to the normal command to recompute.

**Transfer question.** What would you lose by setting each coarse minimum to zero separately?

<details><summary>Answer</summary>

Both nonzero bars would disappear, hiding how much energy the coarse grid missed. Use one reference per basis to quantify grid error. To compare total energies between bases at the same geometry, match `pm` in `points.csv` and read `total_Eh`.

</details>

## Check your work

The [advanced tests](../tests/test_study.py) recompute in a temporary directory. They cover five paired starts, ranks, grids, invalid inputs, failed convergence and refusal to redraw altered data. Expect six passes. See [both platforms](validation.md).

**PowerShell**

```powershell
& $py "$c/tests/test_study.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/tests/test_study.py"
```
