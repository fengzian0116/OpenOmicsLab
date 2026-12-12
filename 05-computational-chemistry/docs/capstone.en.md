# Capstone · Does the result survive a new starting state?

[中文](capstone.md) · [Advanced labs](advanced.en.md) · [Chapter home](../README.en.md)

**Assignment.** Deliver a short report to a classmate who was absent. They should be able to choose a raw observation, recompute your metric and challenge your interpretation. Use only the inert model from this chapter.

## Write the decision before looking at results

1. Read the [comparison plan](study-plan.md). Write down a result that would contradict your expectation. The plan was saved at `aea415d` before committing the new experiments. Seed 731 generated the question and is excluded from this check.
2. Predict the effect of increasing the step from 1 to 4 fs on the peak energy excursion at each start. Choose the primary metric in advance and explain how the other quantity, energy or temperature, will be used. If you amend the plan, record the date, reason and new criterion first. Separate exploration from the planned comparison.
3. Set the path variables on the [advanced page](advanced.en.md) and run the following from the repository root. The first command computes and the second verifies the record and redraws.

**PowerShell**

```powershell
& $py "$c/scripts/study.py" md
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" md
```
**PowerShell**

```powershell
& $py "$c/scripts/study.py" md --redraw
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" md --redraw
```

## Four things to give a reviewer

- **Question and methods.** Preserve the plan, repository revision, software versions, integrator, units, pairing, seeds and output interval. State what would make the study incomplete.
- **Trace to the plot.** Under `results/study/md/` open `211/dt1.csv` and `211/dt4.csv`. Compute `max(abs(E − E₀)) / K₀` for each and subtract within the pair. Locate seed 211 and `D` in `plot.csv`, then find it on the right in `figure.png`. Keep `summary.json` and the full outputs locally for review.
- **Sensitivity and exceptions.** Keep the same trajectories but use alternate frames. Check `D_thin` and examine the 2 fs results. Record failures, omissions and exclusion reasons, including an explicit entry when there are none. Include results against expectation.
- **Conclusion.** Report every paired value, the summary, the domain of the result and what would be needed to evaluate long-term stability. Separate observation, explanation and untested inference.

<details><summary>Open the measured Windows results after making your own table</summary>

| Seed | R₁ (ppm) | R₂ (ppm) | R₄ (ppm) | D (ppm) | D, 40 fs (ppm) |
|---:|---:|---:|---:|---:|---:|
| 101 | 3.21 | 12.55 | 50.48 | 47.27 | 47.27 |
| 211 | 4.78 | 19.63 | 78.76 | 73.99 | 66.66 |
| 307 | 5.14 | 19.87 | 79.61 | 74.47 | 74.26 |
| 401 | 2.95 | 12.13 | 48.44 | 45.49 | 45.49 |
| 503 | 1.95 | 8.12 | 32.57 | 30.61 | 30.61 |

Values were calculated before rounding to two decimal places. Multiply dimensionless ratios by 10⁶ for ppm. For seed 211 the 40 fs subset misses some peaks, reducing the paired difference from 73.99 to 66.66 ppm.

![Energy excursions across starting states and a coarser sampling comparison](study-md.png)

*Each line on the left comes from one independent start. Adjacent bars on the right use the same trajectories. A second sampling interval adds no independent replicates.*

</details>

## Example short report

**Methods.** We simulated 64 neutral Lennard–Jones particles in a periodic 1.80 nm cube on the OpenMM 8.6.1 CPU platform. After minimization and equilibration as in the [first lab](../README.en.md), we propagated each new state for 1 ps with NVE velocity Verlet at 1, 2 and 4 fs, recording every 20 fs. For each start we divided the maximum absolute change in total energy from frame zero by initial kinetic energy to obtain R. The primary comparison was D = R₄ − R₁. We checked the direction again at 40 fs sampling.

**Results.** All five initial states gave positive D, with median 47.27 ppm and range 30.61–74.47 ppm. Every start gave R₁ < R₂ < R₄. No sign changed with 40 fs sampling. All 15 production runs finished, with no replaced seeds or excluded trajectories. The independent unit was the starting state. Recomputing the same seeds on WSL2 gave a median of 47.16 ppm. This platform check does not double the sample size to ten.

**Limitations.** The comparison supports a statement about peak excursions under this model, duration and sampling schedule. A short run cannot separate long-term drift from local oscillation. A follow-up could specify longer windows in advance and test drift and sampling interval separately. The direction cannot be generalized to other force fields, thermostats or real molecules.

## Peer review and scoring

Score each item from 0 to 2. Give 0 for absent or incorrect work, 1 for correct reasoning without supporting evidence, and 2 for reasoning with reproducible evidence. Maximum 10. Correct the unit of replication, any ignored failures and any unreproducible primary metric before grading.

- [ ] Prediction, falsifying case, primary metric and plan revision are specified.
- [ ] All five starts are traceable, with matched first frames, durations and sample times within a start.
- [ ] A reviewer can recompute D independently from any pair of CSVs and locate it on the graph.
- [ ] The 2 fs and 40 fs comparisons and all exceptions or negative findings are explained.
- [ ] Limitations, software and references are included, with a follow-up that could test an alternative explanation.

This is a simulated teaching assignment. A submission requires an original question, appropriate data rights, domain evidence and independent validation. Different seeds, parameters or figures alone cannot establish separate studies.
