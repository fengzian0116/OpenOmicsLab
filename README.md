# OpenOmicsLab · 从零开始做组学分析与计算化学

**简体中文** · [English](README.en.md) · [下载完整 ZIP](https://github.com/fengzian0116/OpenOmicsLab/archive/refs/heads/main.zip) · [安装与排错](docs/setup.md) · [许可与引用](docs/reuse.md)

第一次做分析，可以从一张表或一幅图开始。前四章在 R 里读表、建模和复核论文。第五章用独立的 Python 环境做 CPU 实验，也能从 R 启动。每课先跑示例，读懂输出，再改一个参数。

**前四章学习路线**　[按手头数据选练习](docs/guide.md) · [8 个真实样本的配对分析](01-bulk/paired-study.md) · [研究方案与投稿核查表](docs/protocol.md) · [26 个 GitHub 来源](docs/sources.md)

**读论文，自己算一次**　[2026 年第四季度 12 篇论文](docs/papers.md) · [一条命令运行指定案例](papers.R) · [验证范围与未解决的差异](docs/validation.md) · [交接记录](HANDOFF.md)

**第五章计算化学**　[免安装读图](05-computational-chemistry/docs/first.md) · [安装与基础实验](05-computational-chemistry/README.md) · [图解 Word 中文、英文和中英对照版](05-computational-chemistry/docs/README.md) · [3 篇应用](05-computational-chemistry/docs/manuscript.md) · [5 篇选读](05-computational-chemistry/docs/papers-2026.md)

## 先出一张图

1. 安装 [R](https://cran.r-project.org/) 并解压项目。用 RStudio 双击打开 `OpenOmicsLab.Rproj`。只有 R 的话，把工作目录切换到含 `start.R` 的文件夹。
2. 把这一行复制到 **R 控制台**。不需要安装额外的包。

```r
source("start.R", encoding = "UTF-8")
```

打开 [示例图](docs/first-result.png) 与自己生成的 `results/start/effects.png` 对照。模拟的 16 个独立样本分属两个批次。Feature_A 的调整后差值约为 1.046 个 log₂ 单位，换算成比例约为 2.06 倍。把 [start.R](start.R) 顶部的 `shift` 从 1.25 改成 0 再跑一次。哪个点移动了？哪些列也跟着变？[查看答案](docs/setup.md#练习答案)

## 选你的第一章

| 你手上有什么 | 打开教程 | 先学会判断什么 |
|---|---|---|
| 计数表、蛋白或代谢物强度表 | [01 · 入门转录组与多组学](01-bulk/README.md) | 读表清洗、批次、DESeq2 与 limma、GO / KEGG / GSEA / GSVA、LASSO、SVM 和 WGCNA 的结果各能说明什么 |
| 单细胞 UMI 矩阵或 10X 输出 | [02 · 单细胞转录组](02-single-cell/README.md) | 质控、双细胞识别、Seurat 聚类、UMAP、标记基因、注释及按供者汇总的差异分析 |
| 带空间坐标的矩阵或经典 Visium 输出 | [03 · 空间转录组](03-spatial/README.md) | 条形码对齐、组织掩膜、空间域、邻接图、Moran’s I 及参考谱混合比例 |
| GWAS、QTL 汇总数据或 LD 矩阵 | [04 · Post-GWAS](04-post-gwas/README.md) | 等位基因对齐、MR、两种 PWMR、Genomic SEM、SuSiE 和共定位 |
| 进一步分析关联区域 | [04 扩展 · 外部工具](04-post-gwas/external/README.md) | SMR / HEIDI、FUSION、FOCUS 与 FINEMAP 各自回答什么问题 |
| 分子结构、时间序列或能量表 | [05 · 计算化学](05-computational-chemistry/README.md) | 虚拟筛选排名、分子动力学的时间步长、量子化学能量曲线各能支持什么结论 |

## 前四章 · 按章安装与运行

在项目根目录的 R 控制台执行。第二行列出当前包版本，第三行只为缺少的依赖发起安装。已经配好环境可跳过安装。把数字 `1` 换成 `2`、`3` 或 `4` 就能切换章节。

```r
source("lab.R", encoding = "UTF-8")
lab("check", 1)
lab("install", 1)
lab("run", 1)
```

想跑全部主示例，使用 `lab("install")` 和 `lab("run")`，再执行 `source("gallery.R")` 生成下图。输出保存在 `results/`，重跑会覆盖同名示例结果。个人原始数据请另存到受保护位置。

![四个模拟示例的实际结果。左上为组间差异，右上为单细胞分群，左下为空间表达域，右下为变异纳入概率。](docs/gallery.png)

*每幅图来自独立的模拟练习。颜色仅在各自面板内有意义。* [重画总览](gallery.R) · [核对版本和结果](docs/setup.md) · [贡献指南](CONTRIBUTING.md)

## 第五章 · 从 R 启动 Python，或直接用终端

先准备 [uv 和专用环境](docs/setup.md#chemistry)。已有环境可跳过安装行。不使用 R 的读者可直接跟着[终端版](05-computational-chemistry/README.md#先跑一次)操作。第五章需单独选 `5`，`all` 仍然只跑前四章。

```r
source("lab.R", encoding = "UTF-8")
lab("install", 5)   # 首次安装，已有环境只检查
lab("check", 5)     # 看到 READY 后继续
out <- lab("run", 5)
head(read.csv(file.path(out, "similarity", "ranking.csv")), 3)
```

看前 3 行。第 2、3 名换了顺序，改半径后前两名其实同分。跟着[跨章节练习](docs/guide.md#chemistry)核对原因。进阶模式为 `lab("advanced", 5)`。输出位于 `05-computational-chemistry/results/`。同名基础和进阶结果会被覆盖。

## 已验证的范围

- Windows、R 4.4.1、Bioconductor 3.20 下跑通四章主示例、可选 GO、SMR 和 FUSION。主示例安装好依赖后可离线运行。它们从定量矩阵或汇总统计量开始，不包含从原始测序读段开始的全部流程。
- 在线 KEGG、真实全基因组 LDSC、FOCUS 和 FINEMAP 外部程序提供操作说明，尚未端到端验证。第 4 章实跑的是模拟协方差输入的 Genomic SEM 第二阶段。示例中的效应和排名不能用作真实研究证据。
- 第五章已运行基础、进阶和自造数据的应用示例。[验证记录](05-computational-chemistry/docs/validation.md)区分课堂计算和论文原始数据。第五章 8 篇导读单独列出，未并入前四章的 12 篇第四季度论文。
- 本项目的原创代码与配套文档采用 [MIT 许可](LICENSE)。数据库、外部程序与权重适用各自条款，仓库不打包分发这些资源。见[复用与引用说明](docs/reuse.md)。
