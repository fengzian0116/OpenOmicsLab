# Study worksheet · From one question to an evidence table

[中文](protocol.md) · [Home](../README.en.md)

Copy this file into your local `private/` directory. Fill the brackets in order. **Keep validation outcomes, labels and results out of view** until the plan is locked. Retain a dated version. The teaching scripts use simulated data and these questions are design exercises. Verify novelty, real-data feasibility and journal rankings independently. No tutorial can guarantee publication.

## 1 · Define one primary question

> In [population, tissue, time window], compared with [reference group or baseline model], what is [quantity to estimate and units] linking [exposure, intervention or predictor] to [one primary outcome]? If I observe [finding that challenges my expectation], I will revise the claim to [more limited statement].

- Pick a primary purpose [description / association / prediction / causal estimation under stated assumptions].
- Independent unit [person / family / independent cohort]. How repeated measurements, sections and cells map to that unit [rule].
- Acceptable uncertainty [interval width or prediction performance precision]. Minimum practically important difference [number, unit, justification]. Who might change which decision [ ]?

## 2 · Look for earlier answers

Start in [PubMed](https://pubmed.ncbi.nlm.nih.gov/help/) with population, specimen and outcome. Add methods, synonyms, accessions and cohort abbreviations. Follow references and forward citations of closely related papers. Check preprints and dataset publications separately. Adapt this starter query.

`("single-cell"[tiab] OR scRNA-seq[tiab]) AND ("donor-level"[tiab] OR pseudobulk[tiab]) AND (replication[tiab] OR validation[tiab])`

Record database [ ], search date [ ], full query and filters [ ], records found and included [ ], last update [ ]. Repeat without method terms to find work using other approaches or terminology. Describe the limits of a rapid search honestly in the manuscript.

| Closest work, DOI / link | Data release, donor source and overlap | Question answered, effect and interval | Specific gap | New verifiable evidence |
|---|---|---|---|---|
| [Direct precedent] | [ ] | [ ] | [ ] | [ ] |
| [Contradictory or negative study] | [ ] | [ ] | [ ] | [ ] |
| [Replication or method comparison] | [ ] | [ ] | [ ] | [ ] |

**Contribution statement**. Prior work [citation] in [population] found [result]. [Specific gap] remains uncertain. We test this through [independent data, a key control or a different estimand]. If the question already has a strong answer, frame the contribution as [replication / transportability / robustness] or reconsider the question. A different algorithm, threshold or gene name alone rarely justifies a priority claim.

## 3 · Four designs to adapt

| Question and exercise | Discovery and primary measure | Independent validation and strength | Limitation and finding that would change the claim |
|---|---|---|---|
| [01 Omics prediction](../01-bulk/advanced.en.md) · Does baseline blood expression improve 12-month event prediction? | At center A compare a clinical baseline with an expression-augmented model. Use nested participant-level cross-validation with imputation, screening and tuning inside training folds. Primary outcome is the difference in Brier scores, augmented minus baseline. | Apply frozen models at center B. Use paired participant bootstrap intervals and a calibration plot. Measures incremental information directly. | Assumes complete follow-up. Censoring requires appropriate methods. Report deteriorating calibration even if discrimination improves. |
| [02 Single cell](../02-single-cell/advanced.en.md) · Within one cell type, how different are group means of a prespecified RNA module score per donor? | Define annotations and module in discovery, aggregate by donor, estimate the age- and batch-adjusted group difference. | Freeze module, normalization and minimum cell count. Re-estimate the difference and interval in new donors. Each person contributes once. | Sparse cells can introduce selection bias. Show exclusions per group. Complete batch–group confounding requires additional comparable samples. |
| [03 Spatial](../03-spatial/advanced.en.md) · Does within-tissue clustering differ between donor groups? | Specify score and graph. Calculate Moran’s I per section, average sections equally within donor and compare group means across donors. | Use the same region definition and scale in new donors, then check another neighbor rule. Separates signal magnitude from spatial arrangement. | Tissue boundaries and spot density affect I. Report sensitivity and narrow the claim if another plausible mask reverses the direction. |
| [04 Genetic evidence](../04-post-gwas/advanced.en.md) · Can we distinguish a shared X–Y signal from linkage? | Prespecify window, instrument, ancestry and prior range. Record the ratio, confidence set and H0–H4. | Reassess prior sensitivity in nonoverlapping cohorts with matched LD. Regional evidence can challenge a one-instrument estimate. | High LD, horizontal pleiotropy and multiple signals complicate interpretation. High H4 alone cannot identify mediation. |

## 4 · Lock the protocol before inspecting validation results

- [ ] **Provenance and permissions**. Discovery [accession, version, site, dates], validation [same fields]. Record ethics review or exemption, consent scope, data license and smallest shareable outputs [ ].
- [ ] **Independence**. Cross-check project aliases, cohort papers, recruitment dates, sites, meta-analysis components and coded IDs where authorized. Record overlap count [ ], treatment of relatives and repeat samples [ ], remaining uncertainty [ ]. Separate filenames or accessions cannot establish independence. If overlap remains possible, label independence unconfirmed and test sensitivity to excluding suspect cohorts.
- [ ] **Eligibility and precision**. Expected independent units and event counts [ ], sample size or precision rationale [ ], handling of missingness, poor quality, duplicates, confounding and rare subgroups [ ]. Track losses and group differences at each step.
- [ ] **Analysis commitments**. Primary contrast and direction [ ], measure, interval method and resampling unit [ ], covariates with rationale [ ], full testing family and multiplicity correction [ ], negative controls, alternative analyses and stopping rules [ ].
- [ ] **Freeze validation**. Fix transformations, features, model, thresholds and success criteria [ ]. Record commit, input versions or checksums, environment, seed, lock time and owner [ ]. Describe internal resampling alone as internal validation.
- [ ] **Amendments**. First validation inspection [date]. Log changes with date, reason, information seen and impact [ ]. If validation feedback guides tuning, keep original results visible, label revisions exploratory and seek fresh confirmation on untouched data.

## 5 · Trace each main claim to evidence

| Proposed abstract claim | Independent units and source | Estimate, interval, correction and failures | Control or counterexample | Script, settings, output, figure | Defensible wording |
|---|---|---|---|---|---|
| [Primary finding] | [ ] | [ ] | [ ] | [ ] | [ ] |
| [Independent validation] | [ ] | [ ] | [ ] | [ ] | [ ] |
| [Null or opposite result] | [ ] | [ ] | [ ] | [ ] | [ ] |

Report direction, interval and data quality for negative results too. If the interval still covers important effects, state that evidence is inconclusive. Discuss equivalence only with prespecified margins and an appropriate method. When discovery and validation disagree, check coding direction, selection, overlap and platform differences. Preserve both results and name the explanations that remain plausible.

## 6 · Review the submission as a skeptical reader

- [ ] What is the strongest alternative explanation [ ]? Which figure or negative control helps distinguish it [ ]? How would you explain failed validation [ ]?
- [ ] Can someone rebuild the main tables and figures from a clean environment? Do captions give independent sample sizes, units, intervals, pairing and adjustment scope? Are failed models, exclusions and all planned outcomes reported?
- [ ] Choose reporting guidance appropriate to the design. Consider [STROBE for observational studies](https://www.strobe-statement.org/checklists/), [STROBE-MR](https://www.strobe-mr.org/) or [TRIPOD+AI](https://www.tripod-statement.org/) for development or evaluation of individual diagnostic or prognostic prediction models using regression or machine learning. Give manuscript page numbers or reasons for inapplicability. Assess bias separately.
- [ ] List published and submitted work on the same cohort [ ]. Disclose and cross-reference overlap. Combine complementary algorithms, subgroups and omics layers addressing one question to avoid slicing a study into minimally distinct papers. Review [ICMJE guidance on overlapping publications](https://www.icmje.org/recommendations/browse/publishing-and-editorial-issues/overlapping-publications.html), authorship, conflicts, funding, data and code access, and permissions for images and materials.
- [ ] **Journal record**. Full title [ ], ISSN / eISSN [ ], scope and article-type fit [ ], JCR data year [ ], subject category [ ], JIF rank and total in category [ ], JIF quartile [ ], lookup date and source [ ]. Enter one row per category. Where reliable records are missing, mark unverified.

[Clarivate’s JIF quartile definition](https://supportcenter.clarivate.com/s/article/Journal-Citation-Reports-Quartile-rankings-and-other-metrics?language=en_US) uses rank within category. Q1 corresponds to a rank divided by category size of at most 25%. Verify the displayed quartile in [JCR](https://clarivate.com/academia-government/scientific-and-academic-research/research-funding-analytics/journal-citation-reports/) for the selected data year and separately record the release date. **Calendar Q4 means October–December** for submission scheduling. A journal ranking cannot predict an individual paper’s quality or acceptance.
