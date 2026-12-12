# Your first plot starts with two scores

[中文](first.md) · [Setup and three labs](../README.en.md)

No installation needed. Cover the right half of the plot and look at four numbers. Suppose you keep just the two rows most similar to propanol. Does changing how you describe each molecule change the list?

| Molecule | Within two bonds | Within one bond |
|---|---:|---:|
| Ethanol | 0.5556 | 0.625 |
| Pentanol | 0.5385 | 0.875 |

Butanol scores 0.5833 and 0.875 respectively. Larger means more similar. Rank the top three in each column on paper. Break ties alphabetically by English ID.

![Score distribution and ranks at two radii](similarity.png)

<details><summary>Check my order</summary>

At two bonds the order is butanol, ethanol, pentanol. At one bond butanol and pentanol tie for first and ethanol falls to third. The orange lines cross on the right. The graph still shows separate first and second places because IDs determine the display order. The scores reveal the tie.

</details>

## Generate this plot

Follow one route in the [setup guide](../README.en.md). Open a terminal at the repository root where you see `05-computational-chemistry`. Run the matching block line by line. The first three lines name paths. Wait for `READY` on line four before running line five.

**PowerShell**

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
& $py "$c/scripts/check_env.py"
& $py "$c/scripts/similarity.py"
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
"$py" "$c/scripts/check_env.py"
"$py" "$c/scripts/similarity.py"
```

The check covers the working directory, interpreter, 18 pinned packages, CPU platform, H₂ electron count and ethanol notation. The last line computes the graph from [14 hand-written records](../inputs/molecules.csv). Open `05-computational-chemistry/results/similarity/`. Read the first three data rows in `ranking.csv` with a text editor and compare with `similarity.png`. If missing, look for `"unique": 12` and `"changed": 2` in the terminal.

| Symptom | Next step |
|---|---|
| Script missing or `ROOT` | Check `pwd`. If inside the chapter folder, run `cd ..` to return to the repository root |
| `PYTHON` or interpreter missing | Check which OS owns the environment and reset the first three variables. Update `venv` if you changed the name |
| `PACKAGES` or native library load error | Repeat the sync and check lines for the dedicated environment. Verify Python 3.11, x86-64 and wheel platform |
| `OCC -> CCO` | Two spellings represent the same ethanol molecule. Counting both would add an extra row to the ranking |

## Two paper exercises

**Particle box.** Predict the direction of the first 4 fs segment in [Figure 1](md.png). The first two total energies are −70.368253 and −70.367484 kJ/mol. Two particles on one axis are at 0.01 and 1.79 nm in a 1.80 nm periodic box. How far apart are they?

<details><summary>Check the sign and boundary</summary>

The second reading minus the first is +0.000769 kJ/mol, so the line goes up. Across the boundary the shortest separation is 1.80 − 1.78 = 0.02 nm. Using 1.78 nm misses a severe overlap. Move the second particle to 1.69 nm and the answer becomes 0.12 nm. Run lab 1 and verify the first two rows in `dt4.csv`.

</details>

**Hydrogen.** The lowest vertical value in [Figure 3](h2.png) is zero. At 0.74 Å the electronic energy is about −1.831864 Eₕ and nuclear repulsion about +0.715104 Eₕ. Should the total also be zero? What happens if you add nuclear repulsion to the total again?

<details><summary>Check the reference</summary>

The total is about −1.116760 Eₕ. Counting repulsion twice would give −0.401656 Eₕ. The plot uses the fine minimum as a relative zero. Using unrounded values, 0.74 Å lies about 1.95 kJ/mol above it. Verify with `single.csv` and `fine.csv` from lab 3. Shifting all totals by 1 Eₕ leaves the relative curve unchanged.

</details>

## Timing conditions

Two new environments on the [validation machine](validation.md), 2026-12-13. Python 3.11.18, uv and cached packages were present. Windows had already downloaded Linux wheels for WSL. Time from environment creation to `READY` was 8.57 / 1.71 seconds for Windows / WSL2, and 10.46 / 2.71 seconds cumulatively to the similarity plot. This excludes downloading, reading, typing and learning time.
