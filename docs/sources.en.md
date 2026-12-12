# How 26 GitHub resources shaped four labs

[中文](sources.md) · [Study paths](guide.en.md) · [Reuse](reuse.en.md)

Review date 2026-12-13. We searched GitHub repositories and public teaching pages for workshops on RNA-seq, proteomics, metabolomics, pseudobulk, Visium, spatial objects, MR, colocalization, fine-mapping and resampling. We checked the selected lesson or method document at the linked commit and reviewed its repository context. We favored questions a reader can test, clear units of analysis and accessible methods. This is a curated reading map. We did not run every upstream project.

The license column reports clues from DESCRIPTION, README or GitHub metadata. It does not confer rights to redistribute documentation, datasets or models. A question mark means terms need confirmation. These are direct links to original authors. All exercises here use independently written code.

## 01-bulk

[Core lessons](../01-bulk/README.en.md) · [Advanced lab](../01-bulk/advanced.en.md) · [Paired study](../01-bulk/paired-study.en.md)

| Source at reviewed commit | License clue | Practice here | Limit to check |
|---|---|---|---|
| [thelovelab/rnaseqGene](https://github.com/thelovelab/rnaseqGene/blob/0d7e27dde3ca9875cf94770ed9de35e346dd3676/vignettes/rnaseqGene.Rmd) | Artistic-2.0 | Link metadata to a public count matrix and count donors first. | A reanalysis shares the original samples. |
| [hbctraining/DGE_workshop_salmon](https://github.com/hbctraining/DGE_workshop_salmon/blob/dbfc01a27eb2e89ccc96de3205c3f47524b788b1/lessons/03_DGE_QC_analysis.md) | CC BY 4.0 | Inspect PCA alongside sample distances before testing. | An unusual position alone is insufficient for exclusion. |
| [tidymodels/rsample](https://github.com/tidymodels/rsample/blob/3f431877faf9e205f041aa45b7ce7a9e54578626/vignettes/Applications/Recipes_and_rsample.Rmd) | MIT + file LICENSE | Fit selection and transforms inside each training split. | Using assessment labels to select features inflates accuracy. |
| [yafeng/DEqMS](https://github.com/yafeng/DEqMS/blob/73693e66e7e8476366a0e34de9c66118ead39279/vignettes/DEqMS-package-vignette.Rmd) | LGPL | Ask how many peptides support each protein before interpreting precision. | The basic limma lab does not model peptide-count-dependent variance. |
| [xia-lab/Metabolomics_2022](https://github.com/xia-lab/Metabolomics_2022/blob/d3888904f5fa5d8e324863850427540602d359c4/README.md) | ? | Keep peak processing, annotations and covariates separate. | A peak label cannot establish compound identity. |
| [YuLab-SMU/clusterProfiler](https://github.com/YuLab-SMU/clusterProfiler/blob/39032a8b5acc9e762750917df4d982059347bb4f/vignettes/clusterProfiler.qmd) | Artistic-2.0 | Track both hits and the annotated background denominator. | Database releases and access terms vary. |
| [thelovelab/DESeq2](https://github.com/thelovelab/DESeq2/blob/b91462fc3ef3c6d93b375532cf51c994aae3887b/vignettes/DESeq2.Rmd) | LGPL (>= 3) | Name the contrast before interpreting effects and adjusted P. | Counts and transformed intensities require different models. |

## 02-single-cell

[Core lessons](../02-single-cell/README.en.md) · [Advanced lab](../02-single-cell/advanced.en.md)

| Source at reviewed commit | License clue | Practice here | Limit to check |
|---|---|---|---|
| [hbctraining/scRNA-seq](https://github.com/hbctraining/scRNA-seq/blob/26e6cbdb8c4892fc0f4325a032f4921b0d0c6ed3/lessons/04_SC_quality_control.md) | CC BY 4.0 | Compare QC distributions and losses by capture. | Simulation cutoffs do not transfer automatically. |
| [hbctraining/Pseudobulk-for-scRNAseq](https://github.com/hbctraining/Pseudobulk-for-scRNAseq/blob/18c06cfef4a91c870e1cf39aedf8e3d082e4f937/lessons/03_pseudobulk_DESeq2.md) | CC0-1.0 | Aggregate by donor and cell type before group comparisons. | Repeated measures and multiplexing require extra design. |
| [Bioconductor/ISMB.OSCA](https://github.com/Bioconductor/ISMB.OSCA/blob/d9f31db34069c271ec441564c982559a3a5d7518/vignettes/multi_sample.Rmd) | Artistic-2.0 | Align sample, cell and feature metadata before multi-sample work. | Merging objects creates no independent subjects. |
| [satijalab/seurat](https://github.com/satijalab/seurat/blob/2fee3a4edca6406110483bf0cbb8acc193b32584/vignettes/pbmc3k_tutorial.Rmd) | MIT + file LICENSE | Trace normalization, PCA and neighbor graphs into clusters. | UMAP gaps do not test a hypothesis. |
| [HelenaLC/muscat](https://github.com/HelenaLC/muscat/blob/e8a1bfae44fb9a3397452217c040eda0b7c25c8e/vignettes/analysis.Rmd) | GPL-3 | Separate differential state from differential abundance. | A state contrast cannot establish a change in composition. |
| [NBISweden/workshop-scRNAseq](https://github.com/NBISweden/workshop-scRNAseq/blob/a7fb080d49d054a7149998f297f952f79d69ddb4/compiled/labs/bioc/bioc_05_dge.qmd) | CC-BY-4.0 | Distinguish cluster markers from donor-level comparisons. | Avoid defining a class with the gene being tested. |

## 03-spatial

[Core lessons](../03-spatial/README.en.md) · [Advanced lab](../03-spatial/advanced.en.md)

| Source at reviewed commit | License clue | Practice here | Limit to check |
|---|---|---|---|
| [drighelli/SpatialExperiment_Bioc2021](https://github.com/drighelli/SpatialExperiment_Bioc2021/blob/9c0400f776929cb4758a5d98b28c5728d409a535/vignettes/Vig02_SpatialExperiment.Rmd) | MIT + file LICENSE | Trace in-tissue spots to the object and coordinates. | Legacy headerless files need separate parsing. |
| [lmweber/STexampleData](https://github.com/lmweber/STexampleData/blob/6669806d41abb0cdffac9a29b8c735b054016620/vignettes/STexampleData_overview.Rmd) | MIT + file LICENSE | Document platform, spatial unit and scale for each example. | Different platforms can require different graphs. |
| [LieberInstitute/spatialLIBD](https://github.com/LieberInstitute/spatialLIBD/blob/8b4dd36eba591dd9a6ce4083fd52d42b2f0cbc49/vignettes/spatialLIBD.Rmd) | Artistic-2.0 | Distinguish within-section structure from replication across samples. | Expression domains need anatomical validation. |
| [drighelli/SpatialExperiment](https://github.com/drighelli/SpatialExperiment/blob/0b2953777e17bd031b693315102787afa0f252c8/vignettes/SpatialExperiment.Rmd) | GPL-3 | Match expression columns, spot metadata and image coordinates. | Array indices differ from pixel locations. |
| [CRI-Biocore/Spatial-Transcriptomics-Workshop-2025](https://github.com/CRI-Biocore/Spatial-Transcriptomics-Workshop-2025/blob/e36f0d2446c63c4e0b2ebf51a01531c0b8a369c6/Visium/scripts/Visium_Seuratv5.Rmd) | CC BY 4.0 (Markdown) | Map tissue coverage before and after filtering. | A changed mask can alter spatial statistics. |
| [sib-swiss/spatial-transcriptomics](https://github.com/sib-swiss/spatial-transcriptomics/blob/e1d19199a39f56b395f0ac81fc6f7cc28118079e/docs/exercises.md) | ? | Check the reference profiles separately from the section. | Missing reference types can distort mixture estimates. |

## 04-post-gwas

[Core lessons](../04-post-gwas/README.en.md) · [Advanced lab](../04-post-gwas/advanced.en.md)

| Source at reviewed commit | License clue | Practice here | Limit to check |
|---|---|---|---|
| [MRCIEU/TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR/blob/c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6/vignettes/harmonise.Rmd) | MIT + file LICENSE | Log flips, palindromic alleles and exclusions. | Stop on unresolved orientation. |
| [stephenslab/susieR](https://github.com/stephenslab/susieR/blob/30aac059e81eeb3f79e04e5db44620b27fdc232d/vignettes/susierss_diagnostic.Rmd) | BSD_3_clause + file LICENSE | Check Z and LD consistency before credible sets. | Reference mismatch can create artifacts. |
| [chr1swallace/coloc](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/vignettes/a04_sensitivity.Rmd) | GPL | Report all hypotheses across shared priors. | High H4 alone cannot identify mediation. |
| [GenomicSEM/GenomicSEM](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/README.md) | GPL-3.0 | Separate genetic covariance from its sampling covariance. | Stage-two examples cannot replace LDSC. |
| [alviitayyaba/MR_Tutorial_ISMB_2025](https://github.com/alviitayyaba/MR_Tutorial_ISMB_2025/blob/399f5f5b1a701e5c387b4c995cd32e960bb2b9da/sim.Rmd) | ? | Specify a data-generating mechanism before testing identification. | Coverage is conditional on simulation assumptions. |
| [gusevlab/fusion_twas](https://github.com/gusevlab/fusion_twas/blob/9346c1222bffbb34499fa7a8e23c1b701b55cb05/README.md) | GPL-3.0 | Rebuild TWAS Z from signed statistics, weights and LD. | Highly correlated predictors do not constitute independent hits. |
| [AndrewsLabUCSF/MR-tutorial](https://github.com/AndrewsLabUCSF/MR-tutorial/blob/08aceff045426fb9d99f48bb555c6f492b0a680f/scripts/MR.Rmd) | MIT | Audit inputs, proxy handling and retention at each step. | Sensitivity analyses cannot establish the exclusion restriction. |
