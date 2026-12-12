# 公开数据练习 · 8 列计数能提供几份独立证据？

[English](paired-study.en.md) · [第一章](README.md) · [主脚本](paired-study.R) · [研究方案工作表](../docs/protocol.md)

**先作判断。** 四位供者各提供一个细胞系，每个细胞系有两次测量。在四对样本中，某基因的表达都朝同一方向变化。用最简单的双侧符号翻转检验，能达到 P < 0.05 吗？

这次用真实的公开数据。原论文已经报道过 CRISPLD2，这里选择它做回顾性再分析。任务是判断配对信息如何影响估计，以及样本量给推断带来什么限制。**本练习不提供独立验证或新发现。**

## 1 · 安装一次，运行一次

在仓库根目录打开新的 R 会话。第一支脚本通过 Bioconductor 安装缺少的包到本机 `local/study-library`。首次安装需要网络，依赖齐全时可跳过。第二支脚本离线分析并覆盖 `results/paired-study/` 下同名文件。该目录和包库均被 Git 忽略。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
source("01-bulk/study-install.R", encoding = "UTF-8")
source("01-bulk/paired-study.R", encoding = "UTF-8")
```

也可在终端执行 `Rscript --vanilla 01-bulk/study-install.R` 和 `Rscript --vanilla 01-bulk/paired-study.R`。若无法加载包，请先检查 [Bioconductor 与 R 版本](https://bioconductor.org/install/)。参考环境为 R 4.4.1、airway 1.26.0、limma 3.62.2、edgeR 4.4.2。只想读结果时看下图。

![左图为四位供者各自的两次表达测量，右图为配对、忽略配对和逐人删除后的估计与区间。](../docs/pairing.png)

左侧每条线代表一个细胞系，颜色与右侧删去该供者后的行对应。右侧最上方是主分析，灰色一行故意忽略配对。横线是逐项 95% 区间。用 `pairs.csv` 的行序查 Omit 1–4。

## 2 · 确认到底测了谁

原始 [GEO GSE52778](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE52778) 包含多个条件。[airway](https://bioconductor.org/packages/3.20/data/experiment/html/airway.html) 提供其中的人气道平滑肌细胞计数子集。脚本要求 albut 均为 untrt，按 dex 比较 trt 与 untrt。先检查每位供者在两个条件下各有一个样本。测序记录或同一个人的重复测量不能当成新供者。

```r
res <- function(f) read.csv(file.path("results/paired-study", f))
s <- res("design.csv")
with(s, table(donor, group))
pairs <- res("pairs.csv")
pairs$treated - pairs$control
refits <- res("sensitivity.csv")
refits[, c("analysis", "log2FC", "lower", "upper", "BH")]
```

表应有 4 行 2 列，每格为 1。在相同样本顺序下，脚本故意打乱样本表、破坏配对，验证两种错误都会被拒绝。若自己的数据包含缺失配对或重复条件，不要删掉检查后硬套此模型。

## 3 · 先选模型，再读数值

- 从 63,677 行开始，在至少四个样本中达到 1 CPM 的 14,332 行进入模型。该规则不使用组别。用 edgeR 的 TMM 调整有效文库大小，按 [voom 方法](https://pubmed.ncbi.nlm.nih.gov/24485249/)为 log₂ CPM 估计精度权重。主模型 `~ donor + group` 比较同一供者内的处理与对照。
- 用 limma 的经验贝叶斯方法稳定残差方差，跨全部受检基因进行 BH 校正。CRISPLD2（ENSG00000103196）估计 log₂ 差为 **2.614**，逐项 95% 区间 **2.215–3.013**，BH 校正后 P 约 **2.93 × 10⁻⁵**。`df_residual` 为 3，`df_moderated` 约为 8.315，后者利用跨基因的方差信息，不增加供者人数。
- 对照模型 `~ group` 忽略配对，估计为 2.637，区间 2.063–3.211。模型应由取样设计决定。不能为了较小的 P 值在两种模型间挑选。
- 在固定受检基因集合的情况下每次删去一位供者，重新估计标准化、权重和模型。四次点估计在 2.476 到 2.874 之间。它们共享样本，只能说明单个供者的影响。

## 4 · 为什么还有一个 P = 0.125？

```r
null <- res("sign-flips.csv")$mean_change
observed <- mean(pairs$delta)
c(patterns = length(null), extreme = sum(abs(null) >= abs(observed) - 1e-10))
range(refits$log2FC[startsWith(refits$analysis, "omit_")])
```

对四个供者的 log₂ CPM 差值赋等权，均值约 2.608。若零假设下每对标签可交换，或独立的配对差值关于零对称，可逐对翻转正负号。本例共有 16 种符号模式。全部同向与全部反向同样极端，双侧 P 为 **2/16 = 0.125**。即便每对都同向，也无法跨过 0.05。

这是一个基因的未校正、等权敏感性分析。它和加权且跨基因借用方差信息的主模型使用不同假设和参照分布。请同时报告两者及局限。单独保留显著的结果会隐瞒样本量限制。

## 5 · 能否写成一篇新论文？

[Himes 等的原论文](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0099625)报告了 316 个差异基因。本次在 `all-genes.csv` 中有 4,847 行满足 BH < 0.05。两条流程在定量输入、过滤和模型上存在差异。当前练习不能把数量差异归结为配对，也不能据此断言哪条流程更优。使用时引用原论文、[airway 数据包](https://doi.org/10.18129/B9.bioc.airway)和方法来源。包元数据标记为 LGPL，原始数据的再利用条件需另行核对，仓库仅发布自写脚本和分析图。

**练习**：把 `min_samples` 从 4 改到 5，在重跑前先保存第一轮输出。比较 `summary.csv` 中受检数以及主模型系数、区间和 BH 值。受检基因集合变化既可能影响校正分母，也可能影响 TMM、均值方差关系和经验贝叶斯估计。保留两轮结果，再还原默认值。

真正的外部复核需要独立供者。先确定独立队列、处理定义、基因标识与分析方案，排查同一数据再次提交的可能，再检查效应方向、大小与区间。当前只完成同一来源的再分析。细胞系的表达对比不能外推到患者疗效。
