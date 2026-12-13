# 05 · Writing a computational chemistry paper

[中文](README.md) · **Illustrated DOCX**　[English, 100 pages](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.en.docx)　[中文](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.zh-CN.docx)　[Bilingual, 199 pages](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.bilingual.docx)　[All editions](docs/README.md)

[Book home](../README.en.md) · [Start from R](../docs/setup.en.md#chemistry) · [Recheck a result in R](../docs/guide.en.md#chemistry) · [Word edition notes](docs/README.md)

![Class examples. Twelve cards become two, four trajectories are compared and a barrier is read in both directions.](docs/figures/cover.png)

**Your assignment is a research manuscript.** Choose one of [three applied studies](docs/manuscript.en.md). Trace a figure to the data, prepare your own plot and write the first Results paragraph. Use the [writing and submission exercises](docs/submission.en.md) to specify the new evidence your own study would add.

[A　Finding the KLHL41 ligand EN10 by virtual screening](docs/application-screening.en.md) · [B　Docking and molecular dynamics of menthol and TRPV5](docs/application-docking-md.en.md) · [C　Quantum chemistry, conformational exchange and fluorescence](docs/application-quantum.en.md)

**First session?** Follow the [setup below](#first-run) and run the [classroom example](docs/manuscript.en.md#orientation). For a first encounter with statistics or quantum chemistry, try [what one point represents](docs/foundations.en.md) and [reading a plot](docs/first.en.md). Optional assignments include [advanced labs](docs/advanced.en.md) and a [short report](docs/capstone.en.md).

**Start with the figures**　[Page 7, screening and validation](docs/application-screening.en.md#ahit) · [Page 17, docking and MD starts](docs/application-docking-md.en.md#bpose) · [Page 27, directional barriers](docs/application-quantum.en.md#cstory). These numbers refer to the English edition. [Preview the illustrations and find the facing pages](docs/README.md#illustrations).

## Three optional foundation labs

Match each figure to its source table, plotting script and software versions. Trace one point to a row of data and change one condition to see whether the conclusion holds. Each of the following three labs runs on a CPU. Start with any one.

| Question | Change one thing | Evidence you can check |
|---|---|---|
| How steady is the energy of a [box of particles](scripts/md.py)? | Integration step | Energy change and temperature at the same times |
| Who comes second in a [2D search](scripts/similarity.py)? | Fingerprint radius | Scores, ranks and ties after removing duplicates |
| Where does [hydrogen](scripts/h2.py) reach its lowest energy? | Distance between grid points | Two curves with a shared energy zero |

The foundation labs use model particles, simple molecules and H₂. Paper workshops use invented data for demos. Readers may optionally analyze published data. [Validation](docs/validation.md) · [Sources and licenses](REFERENCES.md)

## First run

If you already downloaded and extracted the [ZIP](https://github.com/fengzian0116/OpenOmicsLab/archive/refs/heads/main.zip), skip cloning and open the **repository root** containing `05-computational-chemistry`. Alternatively, use Git with the next two lines. Both routes need [uv](https://docs.astral.sh/uv/getting-started/installation/) for the setup below.

```text
git clone https://github.com/fengzian0116/OpenOmicsLab.git
cd OpenOmicsLab
```

**A · Windows 11 / PowerShell 7**. Most Windows readers only need this route. Create a dedicated Python environment. The variable `$py` holds its interpreter path and the leading `&` runs it. Run one line at a time and stop on any error.

On Windows use an ASCII-only path for the environment. If the project path includes Chinese characters, replace the `$venv` line with `$venv = "$env:LOCALAPPDATA/OpenOmicsLab/venvs/ch05-311"` if this path is ASCII, or choose a fresh ASCII directory. Reuse that path whenever a later lesson sets `$py`. [Why this matters](../docs/setup.en.md#chemistry).

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
uv venv --python 3.11.18 "$venv"
uv pip sync --python "$py" --only-binary :all: "$c/requirements.txt"
uv pip check --python "$py"
& $py --version
& $py "$c/scripts/check_env.py"
```

**B · WSL2 / Ubuntu 26.04 x86-64**. Skip to the next heading if using Windows alone. PyPI timed out inside our WSL instance, so we tested the following offline installation. Open the same repository directory in both shells. In Windows PowerShell, use an existing Python with pip to download the Linux packages. This leaves the Windows Python installation unchanged.

```powershell
$c = "05-computational-chemistry"
python -m pip download --dest "$c/.local/linux" --only-binary=:all: --no-deps --python-version 3.11 --implementation cp --abi cp311 --platform manylinux_2_34_x86_64 --platform manylinux_2_28_x86_64 --platform manylinux2014_x86_64 -r "$c/requirements.txt"
```

Now use Bash in WSL. Make sure uv and Python 3.11.18 are available first. The downloads do not include the interpreter. The virtual environment lives in your Linux home directory.

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
uv venv --python 3.11.18 "$venv"
uv pip sync --python "$py" --no-index --find-links "$c/.local/linux" --only-binary :all: "$c/requirements.txt"
uv pip check --python "$py"
"$py" --version
"$py" "$c/scripts/check_env.py"
```

The tested interpreter is `Python 3.11.18`. The checker accepts 3.11.x and checks the 18 pinned versions, both input files and native libraries. Wait for `READY` before continuing. The [direct dependencies](requirements.in) are listed separately from the [complete version lock](requirements.txt) used for installation. For a clean rebuild, set `venv` to a fresh directory name and run from that assignment onward. Keep `uv pip sync` away from existing work environments. When reopening a terminal, repeat just the first three variable assignments of the environment block.

### Run all three labs with the first line, then verify with the second

**PowerShell**

```powershell
& $py "$c/scripts/run_all.py"
& $py "$c/tests/test_quick.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/run_all.py"
"$py" "$c/tests/test_quick.py"
```

The [runner](scripts/run_all.py) defaults to quick mode. Open `05-computational-chemistry/results/`. Each of its three subfolders should contain a `summary.json` file and a PNG. The second line [recomputes and checks the results](tests/test_quick.py) in a temporary directory. Look for `Ran 6 tests` and `OK`. The first run may need time to cache fonts. If a script cannot be found, check your directory with `pwd` and confirm that you set `c` and `py` in this terminal.

Reusing a name overwrites that output. The exercises use `--out` to keep the default results intact. File descriptions below are relative to this chapter. Run all commands from the repository root.

## 1 · How can molecular dynamics reveal instability?

Two photo albums show the same bead and have the same number of pictures. Why might they capture different motion? Read [from liquid argon to velocity Verlet](docs/foundations.en.md#md) to separate updates from saved frames. Use [pairing and correlation](docs/foundations.en.md#stats) to count independent repeats.

**Input and environment.** Use NumPy and the OpenMM CPU platform from the environment above. The script places 4 × 4 × 4 neutral particles, each 39.95 Da, in a cube of side 1.80 nm. Each lattice coordinate gets up to 0.02 nm of random displacement. Opposite faces connect, so two particles across a boundary can be closer than they look. The script checks the nearest periodic image for every pair and stops if any separation is at most 0.9σ.

The Lennard–Jones potential is `4ε[(σ/r)¹² − (σ/r)⁶]`. Here r is the separation, σ = 0.34 nm is where the potential crosses zero, and ε = 1.0 kJ/mol is the well depth. The interaction tapers smoothly to zero starting at 80% of the cutoff. A cutoff below half the side length keeps multiple images of the same particle out of range of a given neighbor.

**PowerShell**

```powershell
& $py "$c/scripts/md.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/md.py"
```

| Parameter | Default | Allowed values and effect |
|---|---|---|
| `--box-nm` | 1.80 | 1.70–2.00 nm. At fixed particle count a larger box lowers density |
| `--cutoff-nm` | 0.84 | At least 0.72 nm and strictly below half the box length |
| `--dt-fs` | 4 | Compare 2, 4, 5 or 10 fs with the fixed 1 fs baseline |

Minimization first relieves close contacts. The position and thermostat seeds are 731. The velocity seed is 732. Equilibrate for 1,000 steps of 1 fs with Langevin middle integration at 110 K and a friction coefficient of 5 ps⁻¹. Remove overall translation and save positions and velocities in `results/md/start.npz`. Both production runs use that same state. Switch off the thermostat and use velocity Verlet at constant particle count, volume and nominal total energy (NVE). This exposes integration error.

**Check the files.** One ps equals 1,000 fs. Recording every 20 fs means every 20 steps at 1 fs and every 5 steps at 4 fs. Including time zero, `results/md/dt1.csv` and `dt4.csv` should have 51 data rows each. Local trajectories `dt1_nm.npy` and `dt4_nm.npy` have shape 51 frames × 64 particles × 3 coordinates. The CSV files include time, platform, step size, stride, potential, kinetic and total energy, and temperature. Temperature is `2K/[(3N−3)R]` with kinetic energy K and molar gas constant R.

![Temperature curves overlap while total energy varies more at 4 fs](docs/md.png)

*Figure 1 · `results/md/md.png`. Each point on the left shows the difference from the initial total energy. The right panel gives kinetic temperature at the same times. Check the vertical scale on the left.*

**Read the plot.** Both means are about 114.31 K. On Windows, the largest absolute energy changes divided by initial kinetic energy were about 3.21 × 10⁻⁶ and 5.29 × 10⁻⁵. Separate oscillations from sustained drift in one direction. Adjacent frames are correlated, so 51 frames do not give 51 independent experiments. A 1 ps run cannot establish equilibrium or long-term convergence. Coordinates wrap back into the box when a particle crosses a face. A jump in the file can be a boundary crossing.

**Troubleshooting and replacement.** For NaN, infinity or a temperature spike, check nm versus Å, closest separation and step size first. At the default box size a cutoff of 0.90 nm will be rejected. Try another box length within range to explore density. Change only one quantity per comparison.

**Exercise.** How does energy error change at 2 fs?

**PowerShell**

```powershell
& $py "$c/scripts/md.py" --dt-fs 2 --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/md.py" --dt-fs 2 --out 05-computational-chemistry/results/extra
```

<details><summary>Show answer</summary>

Look up `dt2.max_dE_over_K0` in `results/extra/md/summary.json`. We measured about 1.3 × 10⁻⁵, between the 1 fs and 4 fs values. Compare peak changes over equal physical times. The last frame alone could land close to zero.

</details>

## 2 · Virtual screening fundamentals. Which molecule resembles the query?

Two species lists share two species among four in their union, giving a similarity of one half. [From species lists to molecular fingerprints](docs/foundations.en.md#bits) shows how to apply this idea to structures and why different features can share a slot.

**Interested in virtual screening?** Continue to the [virtual screening lab](docs/virtual-screening.en.md) after this lesson. Write code, handle ties and combine rankings with eleven cards, then read DockM8 and G-screen.

**Input and environment.** This exercise covers target-free 2D similarity search. Use RDKit in the same environment to open the [hand-written CSV](inputs/molecules.csv). The first field is a unique `id` and the second is a `smiles` string describing connectivity. The query row `propanol,CCCO` represents 1-propanol. Predict whether 1-butanol or ethanol will score higher.

**PowerShell**

```powershell
& $py "$c/scripts/similarity.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/similarity.py"
```

| Parameter | Default | Allowed values and effect |
|---|---|---|
| `--input` | `inputs/molecules.csv` | The default is located by the script. Custom paths start at the current directory. Use UTF-8, header `id,smiles` and up to 50 data rows |
| `--query` | `propanol` | Any retained ID with at least one other distinct structure |
| `--radius` | 2 | 1, 2 or 3 bonds. Compare against 1, or against 2 if the main radius is 1 |
| `--bits` | 2048 | 128, 512 or 2048 bits. Shorter fingerprints increase the chance that features share bits |

**From 14 rows to 11 scores.** Check these files in `results/similarity/`.

1. `all.csv` preserves all 14 rows. The unclosed ring in `C1CC` sends `broken` to `rejected.csv`. Writing each valid structure as a canonical SMILES turns both `CCO` and `OCC` into `CCO`. For each canonical string, keep the first occurrence, here `ethanol`. Mark the later one `duplicate`. This policy neither merges tautomers nor removes salts.
2. Twelve structures remain. Average molecular mass (Da) and non-hydrogen atom count help check parsing. Propanol should show about 60.096 Da and four heavy atoms. Neither descriptor contributes to the score.
3. A Morgan fingerprint encodes local environments up to the chosen bond radius as bits. If A and B are the sets of on-bits, the dimensionless Tanimoto similarity is `|A∩B| / |A∪B|`. The query should match itself at 1. Keep that positive check, then exclude the query by identity to prevent leakage into first place. Different structures may share a score, so keep other perfect matches.
4. `ranking.csv` has 11 rows. Sort by decreasing unrounded score, breaking ties alphabetically by ID. The top entry is `butanol` with 7 shared bits out of 12 in the union, or 0.58333. The columns `alt_score` and `alt_rank` record the other radius.

![The histogram excludes the query. Ethanol and pentanol exchange ranks on the right.](docs/similarity.png)

*Figure 2 · `results/similarity/similarity.png`. The bar heights on the left sum to 11. Crossing lines connect the same structures at two different radii.*

**Read the plot.** Going from radius 2 to 1, ethanol moves from second to third and pentanol from third to second. Butanol and pentanol now tie at 0.875. Alphabetical order puts butanol first. This 2D calculation has no receptor or 3D pose. It cannot establish docking outcomes, binding free energy or experimental potency.

**Troubleshooting and replacement.** A query of `ethanol_copy` fails. Use its `first_id` instead. Save a copy and substitute your own simple everyday molecules. Start each ID with a lowercase letter, then use only lowercase letters, digits and underscores, up to 32 characters total. Limit each SMILES to 80 characters with no whitespace and no leading `=`, `+`, `-` or `@`. Parse failures stay in the log. Keep drug libraries and real screening projects out of this exercise.

**Exercise.** Keep both radii and shorten the fingerprint to 128 bits. How many molecules change rank between the two radii?

**PowerShell**

```powershell
& $py "$c/scripts/similarity.py" --bits 128 --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/similarity.py" --bits 128 --out 05-computational-chemistry/results/extra
```

<details><summary>Show answer</summary>

In `results/extra/similarity/summary.json`, `changed` goes from 2 to 6. Butanol still comes first. Looking only at the winner would hide these changes. Short fingerprints make bit collisions more likely.

</details>

## 3 · At what bond length does H₂ have its lowest energy?

Trying more focus settings and changing the objective solve different problems. [From a microscope to electronic structure](docs/foundations.en.md#qm) introduces orbitals, basis sets and self-consistency, then shows how to compare two negative energies.

**Input and environment.** Use PySCF on the CPU in the same environment. Place two hydrogen nuclei at `(0,0,0)` and `(0,0,r)` in Å, where 1 Å = 100 pm. Set charge to 0 and `spin = Nα − Nβ = 0`. Two electrons of opposite spin occupy the same spatial orbital in this restricted Hartree–Fock (RHF) model. A basis set supplies the functions used to represent orbitals. Start with the small STO-3G basis. Calculate one energy at fixed nuclear positions, then repeat at a series of distances r.

**PowerShell**

```powershell
& $py "$c/scripts/h2.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/h2.py"
```

| Parameter | Default | Allowed values and effect |
|---|---|---|
| `--single` | 0.74 | 0.45–1.65 Å. Changes the single point only |
| `--unit` | `Angstrom` | Only this spelling is accepted. Convert distances in nm before use |
| `--step-pm` | 10 | 5, 10 or 15 pm. Fine spacing is one fifth as large. Both grids span 45–165 pm |
| `--basis` | `sto-3g` | `sto-3g` or `6-31g`. Use one basis throughout a run |

**Check the files.** Open `results/h2/single.csv` and check for `converged=True` first. Self-consistent field (SCF) iterations update electron density until convergence criteria are met. We use an energy threshold of 10⁻¹⁰ Hartree (Eₕ) and at most 50 cycles. At 0.74 Å the electronic energy is about −1.831864 Eₕ and nuclear repulsion is about +0.715104 Eₕ. They sum to −1.1167593 Eₕ. Adding nuclear repulsion again would count it twice.

Expect 13 points in `coarse.csv` and 61 in `fine.csv`, all converged. To compare both grids on one vertical axis, use the lowest fine-grid total energy (about −1.11750078 Eₕ) as their shared zero. Each relative energy in kJ/mol is `(E − E_min) × 2625.49964`. The [conversion](REFERENCES.md) uses joules per Hartree and the Avogadro constant.

![The full hydrogen energy scan and an enlarged view near the two sampled minima](docs/h2.png)

*Figure 3 · `results/h2/h2.png`. The complete scan is on the left, with the bottom enlarged on the right. Squares indicate coarse samples and circles fine samples. Lines guide the eye.*

**Read the plot.** Nuclear repulsion rises sharply at short distances. The coarse minimum at 0.75 Å lies about 3.54 kJ/mol above the common zero. The finer grid samples 0.71 Å. The script checks that each minimum is interior. Refinement reduces discretization error but leaves basis error. At large separation one restricted determinant poorly represents two separated hydrogen atoms. These are sampled model results and cannot serve as experimental bond lengths.

**Troubleshooting and replacement.** If SCF fails, find `False` in the point table and check the distance and units. A minimum at an endpoint does not establish a well. Try a different in-range H₂ distance with `--single` while leaving the scan unchanged.

**Exercise.** Hold the grids fixed and change only the basis to 6-31G. Does the fine-grid minimum move?

**PowerShell**

```powershell
& $py "$c/scripts/h2.py" --basis 6-31g --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/h2.py" --basis 6-31g --out 05-computational-chemistry/results/extra
```

<details><summary>Show answer</summary>

In `results/extra/h2/summary.json` the fine-grid minimum moves to 0.73 Å. At 0.74 Å the single-point energy is about −1.1267553 Eₕ. Each basis has its own relative zero. Equal heights at zero cannot establish equal total energies.

</details>

## Write down three observations

Record the parameter you changed, the size of the change with the file and column that support it, and a question the calculation leaves open. For example, “Increasing the step from 1 fs to 4 fs increased the largest change in `total_kJ_mol` from the first frame by about a factor of 16. This 1 ps comparison cannot establish long-term stability.” See the [run record](docs/validation.md) for precision, resource use and test coverage.

## Optional reading · Five more studies from 2026 in JCR Q1 journals

The [paper guide](docs/papers-2026.en.md) provides DOIs, category pages, inputs, commands, pitfalls and interpretation. Journal selection uses the 2025 JIF in the specified categories from the June 2026 release. These partial reproduction plans have input checks and synthetic code tests. We did not run the paper analyses.

| Paper and tool | What a reader can check |
|---|---|
| [Zhou et al. · Nature Communications](docs/papers-2026.en.md#liquid) · OpenMM data | Fit four groups in Fig. 6, compare slope parameters to the inset and identify a missing value |
| [Li et al. · Journal of Cheminformatics](docs/papers-2026.en.md#bits) · RDKit | Rebuild the FreeSolv vocabularies at three lengths associated with Fig. 1E and compare indices |
| [Lacour et al. · Journal of Cheminformatics](docs/virtual-screening.en.md#dockm8) · DockM8 | Match 79 groups from Table 4 and check fold and relative enrichment for three literature comparators in Fig. 2 |
| [Jung et al. · Journal of Cheminformatics](docs/virtual-screening.en.md#gscreen) · G-screen | Compare overall ranking with early performance at 0.1%, 1% and 5% in Table 3 |
| [Tancara et al. · Journal of Chemical Theory and Computation](docs/papers-2026.en.md#lih) · PySCF | Check ten LiH references linked to Fig. 2. The journal is Q1 in atomic, molecular and chemical physics and Q2 in physical chemistry |
