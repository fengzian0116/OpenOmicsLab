# A first lesson for biologists · What does one point represent?

[中文](foundations.md) · [Chapter 5](../README.en.md) · [Read a plot on paper](first.en.md) · [Paper exercises](papers-2026.en.md)

Picture three scatter plots. On the first, each point comes from a photograph of the same culture dish at a different time. On the second, each point represents a different sugar. On the third, each point measures image sharpness at a different focus setting. Only the first records a sequence of events. You can order structures by similarity and focus settings by position, but neither order is time.

Replace the dish with a box of particles, the sugars with small molecules and the focus setting with the distance between two hydrogen nuclei. Now you have the three labs. Put a finger on a point and finish this sentence.

> The horizontal axis measures ______, the vertical axis measures ______, and this point came from ______. To obtain an independent repeat I would have to repeat ______.

Small numbers below are **illustrations for hand calculation**. References to chapter measurements include the files you can inspect.

<a name="stats"></a>
## Comparing two sets of numbers

**Why summarize measurements?** Repeated readings of one leaf with a ruler may vary. Measurement work led to two separate questions. What is typical? How spread out are the readings?

Suppose five leaves measure 2, 3, 3, 4 and 18 mm. Try these calculations with pencil and paper.

| Quantity | Arithmetic | Interpretation |
|---|---|---|
| Mean | 30 ÷ 5 = 6 mm | The total length shared equally. The largest leaf has substantial influence |
| Median | Order the leaves and pick the middle one, 3 mm | Less sensitive to a single extreme value. For an even count, average the middle two |
| Minimum to maximum | 2–18 mm, a range of 16 mm | The observed span. Future measurements can fall outside it |
| Sample standard deviation | Subtract 6, square the differences, sum to 182, divide by 4 and take the square root, about 6.75 mm | Spread around the mean in mm. Estimating variance here from five independent observations leaves 5 − 1 degrees of freedom |

Why square the differences? A leaf 2 mm above average and one 2 mm below average would cancel if we added the differences. Squaring gives each a contribution of 4. Once we know the mean and four deviations, the last deviation is determined. Check the units, original image and record for the 18 mm leaf. Its effect on the mean alone is no reason to discard it. If these were five readings of **one leaf**, they could describe reading variability but could tell us little about variation across leaves.

**How does pairing help?** Measure three leaves once with each of two rulers. Ruler A gives 10, 20 and 30 mm. B gives 11, 22 and 31 mm. Subtract within leaf ID to obtain 1, 2 and 1 mm. The median difference is 1 mm. Shuffle the labels and 31 − 10 gives 21 mm, mixing ruler differences with leaf differences. We pair trajectories by starting state so each step size gets the same coordinates and velocities.

**How do we read correlation?** Nineteenth-century studies of how traits vary together helped develop regression and correlation. [Pearson correlation](https://www.stat.berkeley.edu/~rabbee/correlation.pdf) centers the two series at their means, scales for their spread and measures whether paired deviations move together. Values range from −1 to 1. Split temperatures 20, 21, 22, 23 into an earlier series 20, 21, 22 and a later series 21, 22, 23. The second is always one higher. Their correlation is 1 although no pair agrees. A constant series gives a zero denominator, so correlation is undefined.

The [advanced lab](advanced.en.md) uses adjacent frames to ask how much linear association persists into the next frame. A shared trend can also create a high correlation. A curved relationship can have near-zero correlation. Taking 51 consecutive photographs still records one trajectory. See [NIST on time lags](https://itl.nist.gov/div898/handbook/eda/section3/autocopl.htm).

<a name="md"></a>
## 1 · Molecular dynamics. How do we get to the next frame?

**Origins, definition and purpose.** Start from Newton's mechanics. Give each particle a mass, position and velocity. Calculate acceleration from force, advance by a short interval and evaluate the force again. Repeating this procedure produces positions with time stamps, a trajectory. [Rahman's 1964 study of liquid argon](https://doi.org/10.1103/PhysRev.136.A405) is a classic example. We can study motion and check the numerical stability of the method itself.

**For your first simulation.** Imagine tracking a suspended bead through a microscope. In two pictures one second apart it appears to jump across the field. It could have changed direction three times in between. Separate the interval between saved photographs from the interval between position updates. Updating every 1 fs and saving every 20 fs gives 20 updates per pair of frames. Updating every 4 fs gives only five. Both albums have the same number of pictures, yet they may miss different changes in force during a close encounter. A femtosecond is 10⁻¹⁵ s. A picosecond is 1,000 fs.

**Where do forces come from?** Early efforts to explain gas properties with simple functions of distance led to the [Lennard–Jones potential](https://doi.org/10.1002/andp.202400115). Its familiar 12–6 form is `U(r) = 4ε[(σ/r)¹² − (σ/r)⁶]`. Picture the cross section of a valley at separation r. Force points downhill, growing with steepness. There is strong repulsion at short distances and attraction farther out. The untruncated curve crosses zero at σ. Its bottom lies near 1.122σ and has depth ε. The slope at zero energy need not vanish. Our box smoothly switches off interactions near the cutoff. Periodic boundaries make particles leaving the right edge reappear on the left. Unwrap positions before interpreting travel distances.

**How does one step work?** [Velocity Verlet](https://doi.org/10.1063/1.442716) advances velocity half a step using the old force, updates position with that velocity and finishes the velocity step with the new force. Imagine sliding down a steep slope. Using the initial slope throughout might keep accelerating you after you cross the valley floor. Smaller steps can reduce this error at the cost of more force evaluations over the same duration.

**Why turn temperature control off?** [Langevin dynamics](https://docs.openmm.org/latest/userguide/theory/04_integrators.html) brings drag and random kicks from the study of Brownian motion into the equations of motion. Energy exchange with the environment helps prepare a system near the target temperature. To examine integration error, we then hold particle number N and volume V fixed with ideally conserved total energy E, the NVE ensemble. Going downhill converts potential energy to kinetic energy. Temperature can fluctuate with kinetic energy. Check the sum of both energies to assess conservation.

**By hand.** Total energy goes from −100 to −99.96 to −100.01 kJ/mol. Deviations from the start are 0, +0.04 and −0.01. The largest absolute deviation is 0.04. For starting kinetic energy 20 kJ/mol the ratio is 0.002, or 0.2%, or 2,000 ppm. The last frame alone hides the peak. Use `total_kJ_mol` in `results/md/dt1.csv` to repeat this calculation. A peak alone cannot establish sustained drift.

<a name="bits"></a>
## 2 · Fingerprints. Why can a plausible ranking change?

**Origins, definition and purpose.** [Weininger's SMILES](https://doi.org/10.1021/ci00057a005) writes a molecular graph as a line of text. [Morgan's 1965 paper](https://doi.org/10.1021/c160017a018) addressed machine descriptions of chemical structures. Later, [extended-connectivity fingerprints](https://pubmed.ncbi.nlm.nih.gov/20426451/) used expanding neighborhoods around atoms to describe local structure. RDKit's Morgan bit fingerprint encodes such neighborhoods as switches to support structural searches in two dimensions.

**For readers familiar with species lists.** Plot A contains moss, fern and pine. Plot B contains fern, pine and fir. Two species occur in both, four in either, giving 2/4 = 0.5. Thousands of species absent from both plots contribute nothing. [Binary Tanimoto similarity](https://doi.org/10.1351/goldbook.11523) uses this intersection-over-union idea. Replace species with switches that are on. The chapter's propanol and butanol have seven shared bits among twelve in their union, about 0.583. The denominator counts switches. This score says nothing about a percentage of identical atoms.

**How big is a neighborhood?** Starting from oxygen in ethanol, `CCO`, move one bond to a carbon and another to reach the second carbon. Radius counts bonds. The algorithm gathers neighborhoods from many centers at several depths. Writing `OCC` starts from the other end of the same molecule. Duplicate structures would crowd out other entries, so the basic lab identifies duplicates before removing the query itself.

**Why care about bit length?** Put specimens numbered 2, 10 and 18 into lockers according to the remainder after division by 8. All enter locker 2. Its light tells you the locker is occupied but cannot distinguish the specimens. With 16 lockers, 2 and 18 still share one. Seeing specimen 2 three times repeats an identifier. A folding collision occurs when distinct identifiers occupy one bit. Identifiers from separate molecules can share a bit even when no single molecule has an internal collision.

**Reading a ranking.** In `results/similarity/ranking.csv`, `alt_score` uses a different radius. Alphabetical order among tied rows conveys no chemical advantage. Read unrounded scores and ties before ranks. If ranks change with radius, report which representation produced the ordering. A set of 2D bits alone cannot establish a 3D pose or an experimental property.

<a name="qm"></a>
## 3 · Quantum chemistry. Why start by placing two nuclei?

**Origins, definition and purpose.** [Born and Oppenheimer in 1927](https://doi.org/10.1002/andp.19273892002) explored how the mass difference between electrons and nuclei helps simplify molecular problems. Here we hold the heavy nuclei fixed, solve for the electrons at that geometry and add repulsion between nuclei. One geometry gives a single-point calculation. A series of separations gives a potential energy curve, from which we can estimate the model's preferred bond length.

**For anyone who has focused a microscope.** Take a picture every half-turn of the focus knob and choose the sharpest. Quarter-turns may reveal a sharper image. Changing the objective can also change the result. Focus spacing corresponds to the grid of internuclear distances. Resolution of the objective resembles the flexibility of a basis set. In quantum chemistry we seek the lowest total energy. Refining the grid tests more geometries. Enlarging the basis gives electrons more freedom at each geometry. Test those changes separately.

**Orbitals, basis, charge and spin.** An orbital is a function representing a one-electron state. Its squared magnitude relates to the probability density for position. Think of basis functions as brushes. A basis set is the whole box, and adjusting the weight of each stroke shapes the orbital. STO-3G uses a combination of three Gaussians to approximate a Slater-type function. The 3 does not count electrons. The two nuclei in neutral H₂ have two units of positive charge in total. This calls for two electrons, here one α and one β. PySCF takes `spin = Nα − Nβ = 0`. Charge fixes the total electron count and this input fixes the difference. In general, zero difference alone does not establish zero total spin.

**Why all the iterations?** [Hartree and Fock](https://www.sciencedirect.com/science/article/pii/S1355219816301113) developed a mean-field approach to interacting electrons. [Roothaan](https://doi.org/10.1103/RevModPhys.23.69) expressed orbital expansion in matrix form. Imagine assigning seats in a class where everyone's preferences depend on where others sit. Make a provisional plan, update it in light of that plan, then check how much the new plan still needs to change. This is the idea of self-consistent field (SCF) iteration. Restricted Hartree–Fock (RHF) places the two opposite-spin electrons in the same spatial orbital here. Convergence gives a self-consistent solution to a chosen tolerance. The suitability of the model and basis remains a separate question. Keep failed points visible in your notes and avoid connecting a curve across them.

**Why configuration interaction?** As H₂ stretches, configurations with one electron on each side become important. A single occupation pattern struggles to capture the change. Configuration interaction (CI) expands a one-pattern description into a quantum superposition. Picture listing seating plans. First decide which seats may participate, then enumerate allowed arrangements. The calculation combines signed or complex amplitudes, so averaging photographs would miss the physics. [CASCI](https://pyscf.org/user/mcscf.html) keeps orbitals fixed and includes all allowed configurations in a chosen active space. Even “full” in [FCI](https://pyscf.org/user/ci.html) needs a specified orbital space and electron count. The LiH exercise checks both.

**By hand.** Of two total energies −1.100 and −1.102 Eₕ on one curve, the second is lower. Subtract −1.102 from both to get 0.002 and 0 Eₕ. The first is about 5.25 kJ/mol above the second. Two curves shifted to their own minima both reach zero. That tells us little about their absolute energies. Ask whether the points in lab three share an energy reference.

## Close the book and try

1. Does saving frames twice as often double the number of independent repeats?
2. Two fingerprints light up three bits each, {1,2,3} and {3,4,5}. What is the similarity?
3. Can a change from a 10 pm to a 1 pm grid rule out basis error in H₂?

<details><summary>Compare reasoning</summary>

1. It is still one trajectory. More frames may reveal missed peaks.
2. Only bit 3 is shared. Five bits occur in the union, giving 1/5 = 0.2.
3. Refinement only changes the sampled distances. Compare bases using the same set of distances.

</details>

[Return to the labs](../README.en.md) · [Try paired experiments](advanced.en.md) · [Read the paper exercises](papers-2026.en.md)
