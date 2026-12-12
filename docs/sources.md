# 从 26 个 GitHub 项目学什么，哪些条件不能照搬

[English](sources.en.md) · [学习路线](guide.md) · [复用许可](reuse.md)

核对日期为 2026-12-13。通过 GitHub 仓库检索和公开课程页面，查找 RNA-seq、蛋白组、代谢组、伪批量、Visium、空间对象、MR、共定位、精细定位和重采样的教程及上游示例。逐项查看所链接版本的课程或方法文档和仓库信息，优先选择能在本教材里验证的问题、能明确统计单位的练习和可获取的方法。这是一份精选导读，未逐个运行上游项目。

许可列摘取 DESCRIPTION、README 或 GitHub 的许可线索。它不构成对文档、数据、模型再分发的授权。问号表示需另行核实。链接定位到原作者的具体提交，本项目练习独立编写。

## 01-bulk

[基础课](../01-bulk/README.md) · [进阶实验](../01-bulk/advanced.md) · [配对研究](../01-bulk/paired-study.md)

| 上游原文与固定版本 | 许可线索 | 本章做法或延伸练习 | 适用边界 |
|---|---|---|---|
| [thelovelab/rnaseqGene](https://github.com/thelovelab/rnaseqGene/blob/0d7e27dde3ca9875cf94770ed9de35e346dd3676/vignettes/rnaseqGene.Rmd) | Artistic-2.0 | 用同一组公开计数连接样本表和模型。先数供者。 | 原文与重算共享样本，不能当外部验证。 |
| [hbctraining/DGE_workshop_salmon](https://github.com/hbctraining/DGE_workshop_salmon/blob/dbfc01a27eb2e89ccc96de3205c3f47524b788b1/lessons/03_DGE_QC_analysis.md) | CC BY 4.0 | 在看差异表前联合检查 PCA 和样本距离。 | 离群点需核对原始记录，单凭图形不能删样本。 |
| [tidymodels/rsample](https://github.com/tidymodels/rsample/blob/3f431877faf9e205f041aa45b7ce7a9e54578626/vignettes/Applications/Recipes_and_rsample.Rmd) | MIT + file LICENSE | 每个训练折重新计算筛选与变换参数。 | 验证折标签参与选特征会抬高成绩。 |
| [yafeng/DEqMS](https://github.com/yafeng/DEqMS/blob/73693e66e7e8476366a0e34de9c66118ead39279/vignettes/DEqMS-package-vignette.Rmd) | LGPL | 先问蛋白定量有多少肽段支持，再看方差。 | 普通 limma 示例未实现肽段数依赖的方差模型。 |
| [xia-lab/Metabolomics_2022](https://github.com/xia-lab/Metabolomics_2022/blob/d3888904f5fa5d8e324863850427540602d359c4/README.md) | ? | 把代谢峰处理、注释与样本协变量分开记录。 | 峰名本身不能确定化合物身份。 |
| [YuLab-SMU/clusterProfiler](https://github.com/YuLab-SMU/clusterProfiler/blob/39032a8b5acc9e762750917df4d982059347bb4f/vignettes/clusterProfiler.qmd) | Artistic-2.0 | 同时列出命中列表和可注释背景，比较有效分母。 | 数据库发布版和许可可能不同，避免复用静态缓存。 |
| [thelovelab/DESeq2](https://github.com/thelovelab/DESeq2/blob/b91462fc3ef3c6d93b375532cf51c994aae3887b/vignettes/DESeq2.Rmd) | LGPL (>= 3) | 明确模型系数方向，再核查倍数和校正值。 | 原始计数、连续强度及已转换值适用不同模型。 |

## 02-single-cell

[基础课](../02-single-cell/README.md) · [进阶实验](../02-single-cell/advanced.md)

| 上游原文与固定版本 | 许可线索 | 本章做法或延伸练习 | 适用边界 |
|---|---|---|---|
| [hbctraining/scRNA-seq](https://github.com/hbctraining/scRNA-seq/blob/26e6cbdb8c4892fc0f4325a032f4921b0d0c6ed3/lessons/04_SC_quality_control.md) | CC BY 4.0 | 按捕获通道检查 QC 分布与损失比例。 | 模拟阈值不可直接作为真实文库标准。 |
| [hbctraining/Pseudobulk-for-scRNAseq](https://github.com/hbctraining/Pseudobulk-for-scRNAseq/blob/18c06cfef4a91c870e1cf39aedf8e3d082e4f937/lessons/03_pseudobulk_DESeq2.md) | CC0-1.0 | 把同类细胞按供者汇总，再估计组间差异。 | 复测和混样需额外设计。 |
| [Bioconductor/ISMB.OSCA](https://github.com/Bioconductor/ISMB.OSCA/blob/d9f31db34069c271ec441564c982559a3a5d7518/vignettes/multi_sample.Rmd) | Artistic-2.0 | 先对齐样本、细胞和特征对象，再做多样本比较。 | 合并对象不会增加独立人数。 |
| [satijalab/seurat](https://github.com/satijalab/seurat/blob/2fee3a4edca6406110483bf0cbb8acc193b32584/vignettes/pbmc3k_tutorial.Rmd) | MIT + file LICENSE | 逐步观察标准化、PCA 和邻接图如何改变分群。 | UMAP 岛之间的距离不能替代统计检验。 |
| [HelenaLC/muscat](https://github.com/HelenaLC/muscat/blob/e8a1bfae44fb9a3397452217c040eda0b7c25c8e/vignettes/analysis.Rmd) | GPL-3 | 分别定义细胞内状态变化和细胞丰度问题。 | 状态差异不能单独证明组成改变。 |
| [NBISweden/workshop-scRNAseq](https://github.com/NBISweden/workshop-scRNAseq/blob/a7fb080d49d054a7149998f297f952f79d69ddb4/compiled/labs/bioc/bioc_05_dge.qmd) | CC-BY-4.0 | 区分找簇标记与按供者检验的比较单位。 | 用同一基因定义和检验细胞类型会循环论证。 |

## 03-spatial

[基础课](../03-spatial/README.md) · [进阶实验](../03-spatial/advanced.md)

| 上游原文与固定版本 | 许可线索 | 本章做法或延伸练习 | 适用边界 |
|---|---|---|---|
| [drighelli/SpatialExperiment_Bioc2021](https://github.com/drighelli/SpatialExperiment_Bioc2021/blob/9c0400f776929cb4758a5d98b28c5728d409a535/vignettes/Vig02_SpatialExperiment.Rmd) | MIT + file LICENSE | 从组织内点位计数追到空间对象及坐标。 | 旧版无表头文件需先核对格式。 |
| [lmweber/STexampleData](https://github.com/lmweber/STexampleData/blob/6669806d41abb0cdffac9a29b8c735b054016620/vignettes/STexampleData_overview.Rmd) | MIT + file LICENSE | 记录示例的技术平台、点位及测量尺度。 | 换平台不能沿用同一邻接规则。 |
| [LieberInstitute/spatialLIBD](https://github.com/LieberInstitute/spatialLIBD/blob/8b4dd36eba591dd9a6ce4083fd52d42b2f0cbc49/vignettes/spatialLIBD.Rmd) | Artistic-2.0 | 区分切片内空间层次与跨样本复核。 | 解剖层和无监督表达域不可直接等同。 |
| [drighelli/SpatialExperiment](https://github.com/drighelli/SpatialExperiment/blob/0b2953777e17bd031b693315102787afa0f252c8/vignettes/SpatialExperiment.Rmd) | GPL-3 | 对齐表达列、点位元数据和图像坐标。 | 数组行列与图像像素不是同一坐标。 |
| [CRI-Biocore/Spatial-Transcriptomics-Workshop-2025](https://github.com/CRI-Biocore/Spatial-Transcriptomics-Workshop-2025/blob/e36f0d2446c63c4e0b2ebf51a01531c0b8a369c6/Visium/scripts/Visium_Seuratv5.Rmd) | CC BY 4.0 (Markdown) | 画出过滤前后的组织分布，检查边缘效应。 | 切片掩膜变化可能改变空间统计量。 |
| [sib-swiss/spatial-transcriptomics](https://github.com/sib-swiss/spatial-transcriptomics/blob/e1d19199a39f56b395f0ac81fc6f7cc28118079e/docs/exercises.md) | ? | 把预处理好的参考谱与目标切片分别检查。 | 参考表达库缺失某类细胞会影响混合估计。 |

## 04-post-gwas

[基础课](../04-post-gwas/README.md) · [进阶实验](../04-post-gwas/advanced.md)

| 上游原文与固定版本 | 许可线索 | 本章做法或延伸练习 | 适用边界 |
|---|---|---|---|
| [MRCIEU/TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR/blob/c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6/vignettes/harmonise.Rmd) | MIT + file LICENSE | 把翻转、回文与剔除原因留在对齐日志中。 | 方向不明时先停下，避免强行匹配。 |
| [stephenslab/susieR](https://github.com/stephenslab/susieR/blob/30aac059e81eeb3f79e04e5db44620b27fdc232d/vignettes/susierss_diagnostic.Rmd) | BSD_3_clause + file LICENSE | 检查 Z 值和 LD 相容性，再看可信集合。 | 参考面板的误差能制造假信号。 |
| [chr1swallace/coloc](https://github.com/chr1swallace/coloc/blob/27776b1bb14e19d1542798ac7477fa378fc2fc0d/vignettes/a04_sensitivity.Rmd) | GPL | 给出多个共享先验下的完整后验分布。 | 高 H4 也不能识别介导机制。 |
| [GenomicSEM/GenomicSEM](https://github.com/GenomicSEM/GenomicSEM/blob/da95d431a4709693d07eae55e172ade55526948b/README.md) | GPL-3.0 | 分开解释遗传协方差与其抽样协方差。 | 第二阶段模拟不能替代真实 LDSC。 |
| [alviitayyaba/MR_Tutorial_ISMB_2025](https://github.com/alviitayyaba/MR_Tutorial_ISMB_2025/blob/399f5f5b1a701e5c387b4c995cd32e960bb2b9da/sim.Rmd) | ? | 先写出生成机制，再比较推断能否识别它。 | 模拟覆盖率只对给定假设成立。 |
| [gusevlab/fusion_twas](https://github.com/gusevlab/fusion_twas/blob/9346c1222bffbb34499fa7a8e23c1b701b55cb05/README.md) | GPL-3.0 | 从带符号的统计量、权重和 LD 复算 TWAS Z。 | 高度相关的表达模型不算独立发现。 |
| [AndrewsLabUCSF/MR-tutorial](https://github.com/AndrewsLabUCSF/MR-tutorial/blob/08aceff045426fb9d99f48bb555c6f492b0a680f/scripts/MR.Rmd) | MIT | 记录输入列、代理变异处理和每一步保留数量。 | 多项敏感性检验仍无法证明排除限制。 |
