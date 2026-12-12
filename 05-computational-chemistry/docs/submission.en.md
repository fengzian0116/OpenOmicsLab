# From a paper exercise to an original research manuscript

[中文](submission.md)　[Chapter 5](../README.en.md)　[Word editions](README.md)

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)

<a name="original"></a>
## Separate the published claim from your contribution

On the first page of a new document make three columns for published work, your verification and your new evidence. An empty third column leaves a replication report. Before developing an original paper, specify the evidence you will add and what it might overturn.

| Direction | Design to borrow | Possible extension to investigate |
| --- | --- | --- |
| A   Discovery | Separate prioritization from validation. | How many priorities have support in held-out measurements? Retain the negative results. |
| B   Docking and MD | Compare structure, dynamics and function. | Can an independent observation distinguish two plausible orientations? |
| C   Conformers | Separate exchange from composition. | Measure blind error on known mixtures excluded from calibration. Identify failure regions. |

### A proposal paragraph for your supervisor

“We will test whether a spectral calibration predicts composition across batches. We will freeze coefficients from the first batch before revealing the second batch’s known compositions. The main outcome is predicted minus measured composition in percentage points per sample. A systematic deviation at one end of the second batch will narrow the range we report.”

This is a proposal pending a literature search. Put completed, authorized work in Results. A study based on public data may instead contribute an independent secondary analysis.

<a name="search5"></a>
## Find the closest prior work

Start with [PubMed](https://pubmed.ncbi.nlm.nih.gov/) and publisher searches. Use the relevant query below. Review recent work and its citing papers, then remove date limits to trace the underlying methods. For chemistry and materials, extend the search to multidisciplinary indexes using titles or DOIs.

**A   Screening and ligand evidence**

```text
("virtual screening" OR "structure-based screening") AND (CETSA OR "target engagement") AND ligand
```

**B   Docking and dynamics**

```text
(TRPV5 OR "calcium channel") AND menthol AND (docking OR "molecular dynamics")
```

**C   Quantum chemistry and fluorescence**

```text
(atropisomer OR atropisomerism) AND (fluorescence OR emission) AND ("free energy" OR DFT)
```

### Record the date, database and exact query

Compare the three closest papers side by side. For each, record DOI, material, main control, validation data and limits. Write down one finding that would change your title. If another team tested transfer across batches, check whether it covered your material and range. Reconsider a design that overlaps completely.

Check references, citing articles, corrections, retractions and final versions of preprints. A zero-result search calls for broader terms and synonyms. It cannot justify a priority claim.

Keep the search log with your study and update it before submission. See the [PubMed user guide](https://pubmed.ncbi.nlm.nih.gov/help/).

<a name="prewrite"></a>
## Draft the analysis plan before opening outcomes

Make a copy under your project name. Complete the table before opening outcomes. Keep the first version. Label additional comparisons made later as exploratory.

| Item | Example from discovery | Your entry |
| --- | --- | --- |
| Title | State the object and type of evidence. | Object and scope |
| Main claim | How many shortlisted entries have independent support? | What would refute it? |
| Data and rights | Source version, access and reuse terms | Sources and limits |
| Comparison | Prespecified baseline at equal review budget | Rationale |
| Unit | Unique compound, independent batch or simulation as appropriate | Groups and sample size rationale |
| Measure | Numerator, denominator, unit and uncertainty | Formula and interval |
| Missingness | Separate duplicates, invalids and unmeasured entries. | Rules and failures |
| Validation | Hold out data before selecting the approach. | Split and leakage checks |
| Responsibility | Date, owner and amendments | Current revision |

### What if you have only computational data?

Look for public data with independent measurements, raw tables and clear permissions. Limit claims to the measured population. Report shortlisted, assayed, evaluable and supported counts separately. An unmeasured entry has an unknown outcome.

Use the optional [screening audit](submission.en.md#audit5) to check denominators. Justify sample size, dependencies and statistical methods before collecting data for formal inference.

<a name="audit5"></a>
## Add a retrospective check to the screening paper

When you present a shortlist, a reviewer may ask what a simpler ranking would recover with the same three slots. Use the [eleven cards](virtual-screening.en.md#cards) as a rehearsal. This can supplement Figure 1. Ligand identity still needs independent evidence.

### Freeze the comparison

Match records by unique ID, remove the query and resolve duplicates. Fix the budget k, score direction and tie policy. Keep labels outside the ranking table until positions are locked. Compare only the same set of entries.

| Source | What to compare | How to report |
| --- | --- | --- |
| [Cards](virtual-screening.en.md) | Radius 1, radius 2 and consensus at fixed k | Expected hits for ties, number marked and random baseline |
| [DockM8](virtual-screening.en.md#dockm8) | Align the three literature comparators by task in Figure 2. | Check REF denominators and count shared tasks once. |
| [G-screen](virtual-screening.en.md#gscreen) | Compare overall and top 1% metrics within each dataset in Table 3. | Separate percentages, fold enrichment and AUROC. |

For the cards, the consensus ranking recovers two marked cards in the first three of eleven. With only shortlisted compounds assayed, whole-library recall remains unknown. A benchmark cannot replace validation of a discovery.

Prespecify the primary contrast and report ties, missing data and all controls. Discuss any change in interpretation when the budget changes.

<a name="draft5"></a>
## Write Results first, then Methods and context

Place your main figure in the draft. Name the comparison, state the magnitude and define its scope. The example uses teaching data. Every number in your paper needs a traceable, authorized source.

### Results and caption

“We assessed sensitivity to the analysis window in run 1. Moving the start from 10 to 50 ns changed the median from 1.976 to 1.987 Å. Both estimates used the same teaching trace.” The caption should identify the axes, units, color key and dependencies among points.

### Methods

“For each run we retained Cα RMSD values from the selected start through 500 ns. We calculated medians separately for starts of 10, 20 and 50 ns.” Add file identifiers, versions, commands, exclusions and the code revision.

### Introduction and discussion

Open with the phenomenon your readers care about. Cite the closest work, name two remaining explanations and introduce your new observation. Begin the Discussion with the main finding, compare it with prior work and describe the strongest counterexample and what could resolve it.

If the two mechanisms remain plausible, say so. Failure to observe a difference cannot establish equivalence.

<a name="ams"></a>
## Draft A   Write the abstract of a discovery paper

Read the classroom abstract aloud. At every number, ask a partner to point to the relevant table and column. Once every number is traceable, save a copy of this page for your own draft.

### Worked abstract using invented C04 data

“We traced 12 simulated records through successive selection steps to distinguish prioritization from independent measurements. Two records reached the shortlist. Thermal readings and controls were available for C04, with three values per group. At 55 °C, mean normalized signals were 48% and 20%, a difference of 28 percentage points (95% confidence interval 20.83 to 35.17 under an independent equal-variance model). The observation motivates follow-up of the thermal response. Direct binding and the response of the other shortlisted record remain unresolved.”

| Your draft | Replace in your copy | Verify |
| --- | --- | --- |
| Working title | Which protein and which ligand or prioritized candidate? | Does independent evidence support discovery? |
| First result | How many structures entered and how many advanced? | Version and IDs by round |
| Second result | How many were tested, supported or unsuccessful? | Raw data, controls and unresolved cases |
| Conclusion | What nonspecific effect remains plausible? | Could another measurement exclude it? |

Keep source notes next to the abstract during review. See [screening results](application-screening.en.md#awrite) and [independent validation](application-screening.en.md#aengage). The invented values are for practice only.

<a name="bms"></a>
## Draft B   Link three Results headings

Give the Results section three headings before filling in paragraphs. Replace a tool name like “Molecular docking” with a sentence about an observation. Retain only claims supported by your material.

| Provisional heading | Show with the figure | Ask |
| --- | --- | --- |
| A candidate pose lies near the pore entrance | Receptor version, ligand identity and matched views of alternatives | Is there independent structural support? |
| How deviations vary by time window and run | Time axes, reference groups, units and a table of windows | Did one run supply several apparent replicates? |
| Current changes across conditions | Functional records, controls, independent units and uncertainty | Can these observations separate pore block from altered gating? |

### Practice caption for the teaching plot

“Figure 2. Sensitivity to the analysis start time in four illustrative traces. Colors in the left panel identify the invented series. The gray dashed line marks 20 ns. The right panel reports medians from 10, 20 or 50 ns through 500 ns. Points of one color share frames.” Reserve statements about binding for panels that examine the ligand itself.

> Practice reviewer question. “Which file established the ligand identity?” State which [records](application-docking-md.en.md#bidentity) you checked and provide the file or describe the gap. If it persists, limit the claim to [protein traces](application-docking-md.en.md#bfile) and revise both title and abstract.

<a name="cms"></a>
## Draft C   Connect barriers and fluorescence in Discussion

Try the title “Restricted rotation and fluorescence measurement of conformer populations in a defined system.” Circle rotation and populations. Assign a figure to each. Narrow the title if all you have is an electronic energy curve.

### Bridge from the introduction to the results

“Reading out two populations depends on the time scale of exchange relative to observation and on whether their spectra can be distinguished. We therefore examined the exchange times implied by the barriers and tested whether an intensity ratio could recover known compositions.” Add your observation time and the source of independent mixtures.

| Figure | Record | Check |
| --- | --- | --- |
| Free energies | Barrier from each minimum, temperature and units | Wrong minimum or a thermal correction added twice |
| Spectra | Identity, solvent, concentration and acquisition settings | Could solvent or concentration alter emission? |
| Prediction errors | Plot predicted minus known against known composition | Do errors change systematically at either end? |

### End with a limit on interpretation

“Mean absolute error was 2.67 percentage points in the held-out classroom mixtures. Three samples cannot establish transfer across batches.” Revisit the [calibration exercise](application-quantum.en.md#cpredict) and specify a result that would change your interpretation. Keep exchange half-lives and fluorescence lifetimes in separate columns.

<a name="submit5"></a>
## Ask a new reader to audit the manuscript

### Draft the abstract in four sentences

Name the system and missing evidence. Then give the design, comparator and independent units. Report the direction, size and uncertainty of the main finding. Close with the narrowest supported conclusion. Ask a colleague to identify the main figure from the abstract alone.

### Files for the reviewer

| Material | Include | Ask a colleague to |
| --- | --- | --- |
| Manuscript | Title, abstract, methods, results, discussion and legends | Trace a claim to a figure. |
| Evidence | Origin, version, permissions, exclusions and columns | Trace one point to its source row. |
| Reanalysis | Dependencies, commands, checksums, code and seeds | Redraw in a fresh directory. Report differences. |
| Declarations | Contributions, funding, interests and access statements | Check URLs, versions and actual permissions. |

- [ ] Checked the target journal’s current format, ethics and disclosure rules.

- [ ] Reported negative results, missingness, exclusions and identity issues. Confirmed author contributions and approval.

- [ ] The cover letter identifies new evidence beyond the closest study. Published and teaching data are attributed.

Choose a journal by subject, evidence and readership. Consult the [Nature Communications reporting standards](https://www.nature.com/ncomms/editorial-policies/reporting-standards) and [submission guide](https://www.nature.com/ncomms/submit/how-to-submit), then adapt the files to the journal you choose.

[Plan your paper](manuscript.en.md)　[A   Ligand discovery](application-screening.en.md)　[B   Docking and MD](application-docking-md.en.md)　[C   Quantum chemistry](application-quantum.en.md)
