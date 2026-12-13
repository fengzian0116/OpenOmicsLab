# Applied paper B   Connecting docking and dynamics to menthol and TRPV5

[中文](application-docking-md.md)　[Chapter 5](../README.en.md)　[Word editions](README.md)

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)

<a name="bpose"></a>
## B1   Put four kinds of evidence side by side

[Méndez-Reséndiz et al., Nature Communications, 2026](https://doi.org/10.1038/s41467-026-70759-8). Read Figures 1, 3 and 4d and [Supplementary Figure S9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=9).

Think of TRPV5 as a tiny doorway for calcium ions. Measuring current is like counting traffic through the door. A snapshot shows what is near the entrance. Docking tries possible positions for a suitcase. A simulation follows movement under a model. The doorframe can look steady even as traffic changes.

![B1   Orange dots indicate positions only. Compare a predicted pose with the reported MD start. Shapes and counts are schematic.](figures/b1.en.png)

*B1   Orange dots indicate positions only. Compare a predicted pose with the reported MD start. Shapes and counts are schematic.*

| Panel | Evidence | Claim it can support |
| --- | --- | --- |
| Figure 1 | Rabbit TRPV5 current recordings | Current changes under the tested conditions. |
| Figure 3 | Cryo-EM density and the fitted model | Locate the pore entrance. Check the ligand record separately. |
| Figure 4d | A proposed docking pose | Form an interaction hypothesis. |
| Figure S9 | Summaries of four trajectories | Describe simulated motion and variation across runs. |

### Write down two starting conditions

Figure 4d presents a docking pose. The MD runs began from an open channel with molecules initially distributed in the aqueous phase. A claim that MD started from the best pose would conflate the two procedures. Compare [9O6G](https://www.rcsb.org/structure/9O6G) with [the starting model 8FFO](https://www.rcsb.org/structure/8FFO).

Submit a four-row evidence table. Label each row measurement, structural model, prediction or trajectory summary.

<a name="bidentity"></a>
## B2   Verify the ligand before interpreting a pose

The paper reports (−)-menthol under materials and uses IT9 in model building. Treat the label like a gene alias. Check the name, formula and stereochemistry. A short identifier alone cannot establish chemical identity. These are observations about the deposited records.

| Record | Formula or count | Observation |
| --- | --- | --- |
| [PubChem 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666) | C₁₀H₂₀O | (−)-Menthol with specified stereochemistry. |
| [PDB component IT9](https://www.rcsb.org/ligand/IT9) | C₁₀H₁₄O | The entry names (−)-isopiperitenone. |
| [Archive](https://zenodo.org/records/18472580) `it9.itp` | 10 C, 14 H, 1 O | `topol.top` includes this filename. |
| `men.itp` and `singleMenthol_IT9.itp` | Both 10 C, 20 H, 1 O | Atom counts do not establish connectivity, chirality or which file was used. |

### Check four small files locally

From the repository root, set `c` and `py` as in [your first session](manuscript.en.md#orientation). Use the commands for your terminal.

**Windows PowerShell**

```powershell
& $py "$c/scripts/check_labels.py" --fetch
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/check_labels.py" --fetch
```

The [checker](../scripts/check_labels.py) verifies file hashes and checks atom names against masses. Use `--check` for an offline repeat. The script never loads a trajectory.

Report a discrepancy between records. Seek the production inputs, topology and atom map for each run before attributing a ligand identity. The public protein traces can still be checked.

<a name="bdock"></a>
## B3   Inspect the structure and document a docking job

### Locate the site and inspect it in PyMOL

Open [9O6G](https://www.rcsb.org/structure/9O6G). Find the component and chains in the small-molecule table. In an installed copy of PyMOL, enter these commands one at a time in its command line. Use IT9 only as a locator.

```text
fetch 9o6g, async=0
select deposited, resn IT9
count_atoms deposited
select rim, byres (polymer.protein within 5 of deposited)
show sticks, deposited or rim
zoom deposited, 9
```

`resn` selects atoms by residue name. `byres` expands nearby atoms to whole residues. The 5 Å view is a teaching choice. If the count is zero, check the structure and current residue name. Record the object, chain and numbering in the caption.

### Document the reported docking

Compare the [Molecular docking section](https://doi.org/10.1038/s41467-026-70759-8) with the [SwissDock manual](https://www.swissdock.ch/documentation.php). The authors report AutoDock Vina, an 18 × 18 × 8 Å region including W583 and exhaustiveness 64. The program searches alternative placements and ranks them with an approximate scoring function.

Record ligand identity, receptor and chains, box center and dimensions, version and search settings, then poses and scores. The Methods text does not specify a unique center triplet. Mark it unreported. Any center you choose becomes a separate sensitivity analysis.

Dashed lines in Figure 4d depict proposed contacts. Proximity only establishes geometry. See [PyMOL selection syntax](https://pymolwiki.org/index.php/Selection_Algebra).

<a name="btrace"></a>
## B4   Read four trajectories without pooling frames

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --demo first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --demo first
```

![Exercise B. Four invented traces appear on the left. The dashed line marks 20 ns. Each point on the right uses a different starting time and the same 500 ns endpoint.](application-b.png)

*Exercise B. Four invented traces appear on the left. The dashed line marks 20 ns. Each point on the right uses a different starting time and the same 500 ns endpoint.*

Imagine two pictures of a fish skeleton. Rotate and translate the whole skeleton for the best overlap. Square the remaining distances, average them and take the square root. This is the idea behind RMSD. For these protein Cα traces, record the reference, alignment atoms and measurement atoms.

Open `results/applications/B/demo/first/windows.csv`. For `run=1` and `start_ns=20`, the invented 1 ns grid retains 481 frames with median RMSD about 1.975 Å. Three points of one color reuse the same trajectory.

A plateau can describe relatively steady Cα deviations within a specified window. To discuss ligand motion, check ligand coordinates and contacts separately.

<a name="bfile"></a>
## B5   Replot Supplementary Figure S9e from the table

[Source Data workbook](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM4_ESM.xlsx)   [Supplement, page 9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=9)   [Archived files](https://zenodo.org/records/18472580)

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --fetch
& "$py" "$c/scripts/applications.py" B --check
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --fetch
"$py" "$c/scripts/applications.py" B --check
```

Open the workbook containing `70759` and select `Figure S9-panel e`. Row 1 gives units. A is time in ns. Columns B–E are Cα RMSD in Å for four runs. A2 is 0, A5002 is 500 and the spacing is 0.1 ns.

![B5   Start at row 2 and advance by 0.1 ns per row. Including both endpoints gives 5002 − 202 + 1 frames.](figures/b5.en.png)

*B5   Start at row 2 and advance by 0.1 ns per row. Including both endpoints gives 5002 − 202 + 1 frames.*

### Optional paper calculation

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --run first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --run first
```

In `results/applications/B/paper/first/` compare the start and end times in `backbone.csv` with the workbook. Compare the left panel of `figure.png` with S9e. In a copy, type `=MEDIAN(B202:B5002)` for Run 1 from 20 ns. Check `median_A` in `windows.csv`.

For this lesson, windows start at 10, 20 or 50 ns, leaving 4,901, 4,801 or 4,501 frames. The paper motivates 20 ns. The other two starts are our sensitivity checks. Four runs yield twelve rows.

S9b contains signed positions. Its plot places Men 10 in Run 4, while cell Q1 says Run 1. Preserve both labels. Defer grouping column Q until the trajectory mapping is resolved.

<a name="bprotocol"></a>
## B6   Document an independent pose comparison

This independent exercise uses public structures. It asks how predicted placements change under a clearly documented starting choice. Record the ligand source and version first. Attach the [identity check](application-docking-md.en.md#bidentity).

### Five entries to check in SwissDock

**1   Software**   Follow the [SwissDock documentation](https://www.swissdock.ch/documentation.php) and select AutoDock Vina.

**2   Ligand**   Use the stereospecific SMILES for [CID 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666). Compare the stereocenters in the preview. Use Prepare ligand and record the prepared structure.

**3   Receptor**   Verify the PDB entry, assembly and chains. Record retained lipids and waters. Check that the original ligand has been removed from the site. Verify numbering after preparation.

**4   Search space**   Preview the box over the [reported region](application-docking-md.en.md#bdock). Record the center, dimensions, search effort and date together.

**5   Poses**   If running the comparison, retain the inputs and all returned poses. Align on the receptor and inspect each pose from the same viewpoint. Where possible, show a contrasting orientation beside the top rank at the same scale. Discuss the uncertainty in orientation.

Stop if stereochemistry, required chains or search settings are lost. Describe only the configuration you actually ran. Keep unpublished material off public servers.

<a name="bprotocolmd"></a>
## B7   Reconstruct the simulation conditions

Read the simulation section of the [Methods](https://doi.org/10.1038/s41467-026-70759-8) and the system composition in the [supplement](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf). For each parameter, write what it controls and where you could check it.

| Item | Reported in the study | Where to check |
| --- | --- | --- |
| Environment | Open 8FFO structure, lipid membrane, explicit water and salt | Use coordinates to inspect geometry and topology to check counts. |
| Starting ligands | The authors describe 20 menthol molecules in water. | Check atoms, bonds, stereochemistry and actual run input. Keep the identity caveat. |
| Model of forces | GROMACS 2024.3 and CHARMM36m | A force field describes atomic interactions. Record versions and coverage. |
| Controls | 303 K and 1 bar | Inspect recorded values. Instantaneous readings fluctuate around targets. |
| Production | 0 mV, four runs of 500 ns | Keep reference, time axis and outputs separately for each run. |

### Why keep the four traces separate?

Imagine filming four different fish. Joining the last frame of one video to the first frame of the next creates an artificial jump. You can add the sampling times, but you cannot infer continuous motion across runs. Adjacent frames within a run also tend to be similar.

The study describes preparation and equilibration. This lesson checks existing data. A rebuild also requires production settings, velocities or seeds, matching topologies and a record of boundary handling.

<a name="bgmx"></a>
## B8   Check the Cα trace from archived trajectories

[Zenodo files](https://zenodo.org/records/18472580)   [Supplement, page 18](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=18)   [GROMACS 2024.3 rms](https://manual.gromacs.org/2024.3/onlinehelp/gmx-rms.html)

This is optional and requires a separate GROMACS installation. After switching to WSL2 Bash, reset the variables at the same repository root. Adjust `py` if using a custom environment. Complete [the B5 workbook check](#bfile) first. The commands create the directory only after checking the environment, cached workbook and GROMACS. Resolve any errors before continuing.

**WSL2 Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
d="$c/.local/applications/md"
"$py" "$c/scripts/check_env.py" &&
  "$py" "$c/scripts/applications.py" B --check &&
  gmx --version &&
  mkdir -p "$d"
```

Download `step6.6_equilibration.gro`, `index.ndx` and `step7_run1.xtc` through `step7_run4.xtc` into `$d`. The four XTC files total about 28.2 GB. Compare each MD5 with the archive. Keep this Bash session open for B10.

```bash
md5sum "$d"/*.xtc "$d"/index.ndx "$d"/*.gro
gmx check -f "$d/step7_run1.xtc"
```

Check atom order, frame count, time step, periodic boundaries and protein integrity. The supplement refers to TPR and TRR. The archive supplies GRO and XTC. The alternative below uses a GRO reference and equal-weight Cα atoms for fitting and measurement. Proceed only for intact protein coordinates.

**WSL2 Bash**

```bash
for i in 1 2 3 4
do
  gmx rms -s "$d/step6.6_equilibration.gro" -f "$d/step7_run$i.xtc" \
    -n "$d/index.ndx" -o "$d/RMSD_run$i.xvg" -tu ns \
    -fit rot+trans -nomw -nopbc || break
done
```

Select C-alpha at both prompts for each run. If molecules cross periodic boundaries, verify whole-molecule reconstruction with matching topology first. Do not use `-nopbc` on split proteins. This alternative has not been run here. Exact pointwise agreement is unverified.

<a name="bcompare"></a>
## B9   Check the structural explanation against currents

You have a docking picture and a nearly flat trace. A reviewer asks how either relates to ions passing through the channel. Find the measurement of function. A contact distance and a protein deviation trace cannot substitute for current.

### Separate three kinds of numbers

| Source | From the caption | What to check |
| --- | --- | --- |
| [Figure 1e](https://www.nature.com/articles/s41467-026-70759-8/figures/1) | Wild type, seven patches. Reported IC₅₀ of 142.6 µM. | Outside-out recordings. Record configuration and units. |
| [Figure 4c](https://www.nature.com/articles/s41467-026-70759-8/figures/4) | W583Q, seven whole-cell recordings. Reported IC₅₀ of 3.70 mM. | The dashed curve provides a reference. Check conditions before making a numerical comparison. |
| 4d and S9 | Pose, motion and protein deviation | Distance does not convert to an inhibitory concentration. |

IC₅₀ describes the concentration producing half inhibition in a given assay. Convert 3.70 mM to 3,700 µM. Even in common units, recording configuration and channel gating may matter. A ratio of these values cannot isolate the affinity contribution of one hydrogen bond.

> Submit three sentences. Describe the functional change in the current recordings. Present a spatial hypothesis. Name an alternative involving gating or other contacts and a comparison that could distinguish it.

<a name="bwrite"></a>
## B10   Connect structure to time in your manuscript

If you produced all four XVG files, confirm the first column is ns and the second nm. For two-column data, use the same Bash session as in the [trajectory check](application-docking-md.en.md#bgmx).

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --run compare --xvg-dir "$d"
```

In `paper/compare/aligned.csv` check `delta_A`. The script multiplies nm by 10 to get Å before subtracting the reference at the same time. Time mismatches stop the calculation. For a constant factor check units. For jumps check periodic boundaries, fit group and reference.

### A worked example using exercise B

**Methods**   We summarized four invented Cα RMSD traces separately from 10, 20 and 50 ns to 500 ns. Each statistic was a within-run median. The three windows shared observations.

![B10   The classroom series has one frame per ns. Overlapping windows reuse the same frames.](figures/b10.en.png)

*B10   The classroom series has one frame per ns. Overlapping windows reuse the same frames.*

**Results**   In run 1 the medians were 1.976, 1.975 and 1.987 Å. The median for this run changed little across the selected windows. This measurement alone cannot determine whether the pore was blocked.

### Build an independent study

Choose a system with independent functional data and specify a finding that would challenge your structural explanation. Plan Figure 1 for the experiment and structure, Figure 2 for alternative poses and Figure 3 for independent traces and exceptions. Without functional evidence, limit the title to simulated conformations. Try the [three Results headings](submission.en.md#bms).

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[C   Quantum chemistry](application-quantum.en.md)　[Writing and submission](submission.en.md)
