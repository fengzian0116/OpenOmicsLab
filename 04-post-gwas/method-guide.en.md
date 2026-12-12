# Learn statistical genetics one variant at a time

[中文](method-guide.md) · [Hands-on R](README.en.md) · [External tools](external/README.en.md) · [Counterexamples with answers](advanced.en.md)

Think of an association map as a way to find a neighborhood worth investigating. Finding the building, the resident and what caused a change takes different kinds of evidence. Each analogy introduces an idea. Use the statistical model and its assumptions when interpreting results.

## Choose a question before a tool

| Question | Start with | Unit of interpretation |
|---|---|---|
| How large is an association? Can nearby variants stand in for each other? | GWAS, LD, alignment | One variant |
| How much does the outcome change per exposure unit? | MR, PWMR, Fieller | An exposure–outcome pair |
| Can one variant explain two regional signals? | SMR, HEIDI, coloc | A probe or region |
| Do traits share genetic structure? | LDSC, Genomic SEM | Genome-wide trait relationships |
| Does genetically predicted expression associate with a trait? Which models have support? | TWAS, FUSION, FOCUS | Gene and tissue prediction models |
| Which variants deserve priority in a region? | FINEMAP, SuSiE | Variants, configurations or credible sets |

## 1 · Read one GWAS row

**Intuition**. Picture DNA as a book. A single-nucleotide polymorphism (SNP) is a difference at one letter position. A person typically has two copies of each autosome, so a specified letter can occur zero, one or two times. A genome-wide association study (GWAS) asks at many positions how average trait values change with one extra copy.

**Definition**. Each participant has a trait value, such as standardized height, and a genotype dosage G that may be 0, 1, 2 or an imputed expectation. Continuous traits often use `Y = intercept + βG + covariate terms + error`. Summary statistics report the estimate b and its standard error SE, with z = b / SE. SE describes uncertainty in the estimate. SD describes variation across individuals. Binary traits often use log odds ratios. Keep estimates and errors on the same scale. Account for ancestry structure, relatedness and relevant covariates.

**Try it**. With b = 0.12 and SE = 0.03, z = 4. The estimate is four standard errors from zero. A P value measures how often results at least this extreme would arise under the null and model assumptions. It cannot tell you a variant's probability of being causal. Testing many variants also requires multiplicity control.

### LD and direction

**Intuition**. Children on the same bus often arrive together. Seeing one predicts the other, even if neither determines the other's arrival.

**Definition**. Linkage disequilibrium (LD) describes nonrandom association of alleles across loci. Here r is the correlation between two genotype dosage columns. When r = −0.8, r² = .64 retains only strength. Squared correlations can guide pruning to approximately independent instruments. Fine-mapping and predicted expression usually require a signed correlation matrix R. Match the reference population, assembly, variant set and order.

**Pitfall**. Change the effect allele from A to the other allele G. Reverse b and z, leave SE unchanged and change frequency from .2 to .8. When reversing the LD dosage orientation, change both the corresponding row and column signs so the diagonal stays at one. Relabeling alone can hide errors. Ambiguous A/T or C/G strands are conservatively excluded in our core tutorial.

## 2 · MR uses genetic instruments

**Intuition**. Suppose a school randomly sends tutoring invitations. Invitations increase attendance but some recipients stay home. Divide the invitation's effect on scores by its effect on hours attended. That approach breaks down if the invitation also contains the answers.

**Assumptions**. Mendelian randomization (MR) uses a variant G as an instrument, X as exposure and Y as outcome. G must predict X (relevance), be independent of X–Y confounders (independence) and influence Y only through X (exclusion). Genetic allocation alone cannot remove population structure, family effects or selection bias. Genetic differences often accompany lifelong exposures, so their effects may differ from a short intervention.

**Wald ratio and IVW**. Let bx and by denote associations with X and Y for the same counted allele. If bx = .20 and by = .06, the ratio by / bx = .30. With standardized traits, read this as .30 outcome SD per exposure SD. Multiple independent instruments resemble rulers of different precision. Simple inverse variance weighting (IVW) gives more weight to precise outcome associations. With w = 1/SEy² the slope through the origin is `Σ(w bx by) / Σ(w bx²)`. This assumes independent, aligned instruments and an interpretable common effect. Nearby SNPs in strong LD cannot count as independent votes.

### Four checks and what they diagnose

| Analogy and method | Meaning | Common mistake |
|---|---|---|
| Are ruler markings clear? Instrument strength | Approximate single-SNP F = (bx / SEx)². With bx=.02 and SEx=.02, F=1. | A weak denominator destabilizes ratios. Even large F cannot establish exclusion. |
| Is a choir out of tune? Q and leave-one-out | Q aggregates squared weighted regression discrepancies. Remove one instrument at a time to spot influential variants. | Omitting IV1 in the main lesson drops Q from about 69 to 22.5. Investigate why and report the full result too. |
| Find the midpoint by weight. Weighted median | Sort ratios and locate half the cumulative weight. Generally requires more than half the weight from valid instruments. | A numerical majority may represent little weight. |
| Let the line shift vertically. MR-Egger | Orient to exposure-increasing alleles, then estimate intercept and slope. Requires independence of instrument strength and direct effects among other conditions. Exposure measurement error can attenuate the slope. | The intercept test can have low power. A large P can coexist with horizontal pleiotropy. |

**Fieller confidence sets**. Speed equals distance divided by time. A noisy time close to zero can leave speed without a reliable upper bound. For each candidate effect t test whether by − t bx is compatible with zero. Retain all qualifying t. Approximate joint normality gives variance `SEy² + t² SEx² − 2t Cov(bx, by)`. Independent samples often justify zero covariance. Overlap requires separate assessment. Around 83% of sets in the [advanced weak-instrument experiment](advanced.en.md) are unbounded. Never collapse two rays into one finite interval. Valid uncertainty calculations cannot fix invalid instruments.

### For PWMR ask which side varies

Imagine exposures in rows and outcomes in columns. **Proteome-wide MR** holds one column fixed and uses instruments specific to each protein. **Phenome-wide MR** holds one row fixed and repeats alignment and estimation across outcomes. Both depend on MR assumptions. For proteins consider assay binding effects and local or distant instruments. For outcomes verify definitions, units and sample overlap.

One of eight proteins in the main lesson has no eligible instrument. Keep its NA row and adjust for all eight planned tests. BH controls the false discovery rate under suitable conditions. Bonferroni controls the chance of at least one false rejection in a family. Adjusting only significant tests distorts inference. Scanning rows separately does not adjust for other exposures.

## 3 · What explains two signals in one region?

**SMR**. A dimmer switch relates to both brightness and room temperature. Their response ratio alone cannot distinguish heat from the light from a heater wired to the same switch. An expression quantitative trait locus (eQTL) is a genetic variant associated with expression. Classic summary-data MR uses a strong local eQTL and a ratio near bGWAS / beQTL. The external example gives .3619 / .6341 ≈ .571. Check the probe, tissue, alleles and instrument strength. A small P suggests association compatible with both mediation and horizontal pleiotropy.

**HEIDI**. Viewed from adjacent locations, one light source may vary in apparent brightness while two responses remain proportional. The test uses LD among related SNPs to assess whether their association ratios depart from a shared-variant model. A small P suggests heterogeneity, potentially from linked distinct signals, multiple contributing variants or mismatched LD. The example has P ≈ .425 from 14 variants. It detected no strong heterogeneity. NA means no usable test result.

**coloc**. Two maps have hotspots. Do they point to the same address? Assuming at most one signal per trait in a region, `coloc.abf` compares neither trait associated (H0), X only (H1), Y only (H2), distinct variants (H3) and a shared variant (H4). Use dense coverage of the same region and variance SE². Both data and priors determine posteriors. In the advanced lab distinct variants with r ≈ .974 still give H4 ≈ .999. Strong LD can prevent resolution. Low power can also reduce H4. For multiple signals consider conditioning or `coloc.susie` with study-specific LD.

## 4 · Genome-wide similarity

**LDSC**. An observer overlooking more city blocks is more likely to see activity somewhere. An LD score approximates the sum of squared correlations of one SNP with surrounding variants. Under a polygenic model, regressing GWAS χ² on LD score yields a slope informative about SNP heritability. Cross-trait models use products of z scores to estimate genetic covariance. Divide that covariance by the square root of the product of both genetic variances to get genetic correlation. Use ancestry-matched LD scores, adequate genome-wide signal and a suitable model. Confounding and overlap can influence intercepts. An intercept alone cannot give participant overlap counts. Include genome-wide statistics beyond significant SNPs.

**Genomic SEM**. Instruments in an orchestra can share a melody and each have a solo. A latent genetic factor explains trait covariance while retaining trait-specific residuals. S contains genetic covariance. V contains sampling covariance of those estimates. Four traits give ten unique locations in S, hence a 10×10 V. In a one-factor model, .81 squared is about .66, the modeled proportion of genetic variance explained for that trait. Check identification, negative residual variances and multiple fit indicators. A common factor cannot establish causal direction between traits.

## 5 · From expression models to candidate variants

| Method and intuition | Model and readout | Main limitation |
|---|---|---|
| TWAS / FUSION, mixing a predicted expression recipe | Combine reference-tissue expression weights w with GWAS scores z. Standardized Z = `wᵀz / √(wᵀRw)`. Two example models yield Z near 8.41 and 8.40. | Their correlation near .9988 may reflect the same signal. Check tissue, prediction quality and LD. Predicted components differ from observed expression. |
| FOCUS, similar recipes explain the same flavor | Uses TWAS statistics and correlation among expression predictors to estimate posterior inclusion probabilities (PIPs) and credible sets for gene models. | Conditional on model coverage and priors. A 90% set does not give every member 90%. Check null-model support. |
| FINEMAP, finding combinations that explain clues together | Searches variant configurations using summary effects and LD. Sum configuration probabilities containing a SNP to get its PIP. Two mutually exclusive configurations with probabilities .3 and .4 contribute .7 together. | An upper limit of two allows fewer signals. Multiple SNP PIPs can sum to more than one. |
| SuSiE, separating individual melodies in an ensemble | Approximates sparse regression as a sum of single effects. Each distributes support over positions and can yield a credible set. L is an upper bound. | Check LD direction, convergence and set purity. In the main lesson v56 outranks the implanted v57. Keep the set alongside the top hit. |

**Self-test**. For a PIP, identify its unit, a variant or a gene model. For H4, ask whether multiple signals may coexist. For a ratio, draw possible paths from the instrument to Y bypassing X. These measures address different targets. Ranking them on one scale is meaningless.

## Sources and checks

[MR assumptions](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384151/) · [Fieller intervals](https://pmc.ncbi.nlm.nih.gov/articles/PMC5642006/) · [SMR](https://yanglab.westlake.edu.cn/software/smr/index.html) · [coloc](https://chr1swallace.github.io/coloc/articles/a04_sensitivity.html) · [LDSC](https://github.com/bulik/ldsc/wiki/Heritability-and-Genetic-Correlation) · [Genomic SEM](https://github.com/GenomicSEM/GenomicSEM/wiki) · [FUSION](https://gusevlab.org/projects/fusion/) · [FOCUS](https://github.com/mancusolab/ma-focus) · [FINEMAP](https://pmc.ncbi.nlm.nih.gov/articles/PMC4866522/) · [SuSiE](https://stephenslab.github.io/susieR/articles/finemapping_summary_statistics.html). The [external lesson](external/README.en.md) specifies software requirements and which steps were run. Teaching values are simulated or hand-calculated.
