# 复算 2026 年第四季度的三篇论文

[English](README.en.md) · [第 01 章](../README.md) · [先读方法指南](../method-guide.md) · [来源及校验值](sources.csv)

**先挑一个问题。** 第一个案例练习数清基因与模块。第二个案例从多份研究的相关系数重新汇总蛋白探针，找到正文与附表之间的差异。第三个案例重做三种组学的多重校正，观察同一套原始 P 值如何因为检验范围变化而得到不同结论。

入门版从工作簿出发。再选一篇逐图深入，每篇都给出数据来源、复算范围、读图练习与未解决的问题。个体授权、仪器原始文件和部分中间矩阵仍限制全文复现。

| 深入阅读 | 在仓库根目录运行 `source("papers.R", encoding="UTF-8")` 后选一行 | 实际任务 |
|---|---|---|
| [Li · 图 1–8](li.md) | `paper(1, 1, figures=TRUE, install=TRUE)` | 在 97 组差异表重做校正，对 1,263 个多样性分数改变比较组，复算 28 个验证面板 |
| [Barente · 图 1–6](barente.md) | `paper(1, 2, figures=TRUE, install=TRUE)` | 从注释重做 4,438 个 GO 检验，对比两种筛选顺序 |
| [Lou · 图 1–4](lou.md) | `paper(1, 3, figures=TRUE, install=TRUE)` | 重算差异和验证指标，复核同一论文的不同筛选阈值 |
| [Lou · 从矩阵重拟合](lou.md) | `paper(1, 3, refit=TRUE, install=TRUE)` | 拟合三组 DESeq2、蛋白和代谢物模型，重做一致性聚类与固定面板验证 |

Li 另有仅限非商业学术用途的图谱扩展。Lou 涉及已发表的临床样本矩阵，先看[数据边界](lou.md)。下载包仅保留在本机安全目录中。

## 先运行

打开仓库根目录。首次在 R 中安装两个 CRAN 包。已安装可以跳过。无需运行本章其他课程。

```r
install.packages(c("readxl", "digest"), repos = "https://cloud.r-project.org")
```

在终端逐行运行。只想做一个案例时，运行对应的一行。

```sh
Rscript --vanilla 01-bulk/papers/case1.R
Rscript --vanilla 01-bulk/papers/case2.R
Rscript --vanilla 01-bulk/papers/case3.R
```

也可以直接在 R 中复制以下代码，把 1 改成 2 或 3。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
i <- 1
source(sprintf("01-bulk/papers/case%d.R", i), encoding = "UTF-8")
folder <- sprintf("results/01-papers/case%d", i)
read.csv(file.path(folder, "checks.csv"))
```

- 初次运行从 [PMC 开放数据存储](https://pmc.ncbi.nlm.nih.gov/tools/cloud/)下载七份工作簿，共约 13.3 MB。只做一课只下载该课文件。[公共读取函数](common.R) 对每份文件核对 SHA-256，相当于核对文件指纹。校验通过后，缓存可供离线重跑。不要绕过校验。
- 在 `results/01-papers/case1/` 等目录中查看 `checks.csv` 的预期值、观察值、容差和是否吻合。计数必须完全相同。论文已舍入的统计量按最后一位的半个单位设置容差。主结果不符会中止。**案例 2 有两项次要数值未吻合**，详见该节。
- `sources.csv` 记录 DOI、版本化下载网址和文件指纹，`session.txt` 记录软件环境。验证环境为 Windows、R 4.4.1、readxl 1.4.5、digest 0.6.39。重跑会覆盖相同输出。网络失败时用论文 PMC 页的 Supplementary material 下载对应原文件，按[清单](sources.csv)的文件名放在 `results/01-papers/cache/`。若指纹不同，单独保留新版并检查版本差异。
- 三篇均发表于 *Nature Communications*，ISSN 2041-1723。按 [JournalCompass 的 2026 年 6 月版条目](https://journalcompass.com/en/journals/nature-communications-20411723.html)与 [Akaturk 的 2025 年分区记录](https://akaturk.com/journals/19700182758?lang=en)，该刊在 **2025 JCR Multidisciplinary Sciences 为 Q1，8/140**。这是公开转录的 JCR 信息，未通过 Clarivate 订阅后台独立审计。分区衡量期刊，不能保证每项研究结论正确。以下日期均按期刊首次在线发表时间核对，范围为 2026-10-01 至 2026-12-13。

## 1 · 一份基因名单为什么不能直接把各列相加？

[运行脚本](case1.R) · Li 等，[Whole blood transcriptomics atlas across human diseases](https://doi.org/10.1038/s41467-026-78440-w)，17, 11547。首次在线发表 **2026-10-12**。[PubMed](https://pubmed.ncbi.nlm.nih.gov/43003845/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78440-w) · [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC13748637/)

**先想象图书馆。** 一本书可以在几门课的书单上出现。统计馆藏要数不同图书，统计各门课的阅读量则要保留这些重复关系。同理，疾病关联数和独立基因数有不同分母。

1. 打开附表 2 的 `results` 和 `criteria`。作者用疾病平均表达定义特异性。单病种富集强调相对其他疾病升高，组富集涉及最多五种疾病，增强类比较单病种与跨病种均值。阈值与检测规则见表内说明。这里复算已分类结果，没有从原始表达重新分配类别。
2. 脚本核对每个基因唯一、检出比例等于检出病种数除以 98，以及未检出行的最高平均值小于 1。再按分号拆开疾病标签，与每行 `n_enriched` 核对。查看 `category-counts.csv` 和 `leading-conditions.csv`。
3. 附表 3 统计有编号的 WGCNA 模块，排除 5 行 Unassigned。附表 4 的联合网络包含 RNA 与蛋白，需要先取出 RNA 才能和 RNA 模块比较。按图 4、图 5 对应正文给出的模块编号计算交集，检验图 6a 所讨论的重叠现象。

| 正文核对项 | 论文 | 复算 |
| --- | ---: | ---: |
| 增强、富集或组富集的独立基因 | 4,266 | 3,526 + 623 + 117 = 4,266 |
| WGCNA 共表达模块 | 21 | 21 |

白血病在富集与增强两类中均列首位，分别为 395 和 987 个。**动手做**　打开 `overlap.csv`。T 细胞对应的 RNA 模块 5 有 1,379 个基因，联合模块 6 有 144 个 RNA，交集 120 个。以联合模块的 RNA 为分母，重叠率 83.3%。以并集为分母，Jaccard 指数仅 8.6%。同一交集可以同时给出这两个结果。B 细胞对应模块 16 与联合模块 10 的 RNA 交集为 16/16。两种网络来自相关数据，不能据此宣称独立验证或调控因果。

## 2 · 两个平台测同一种蛋白，是否总把样本排成相同顺序？

[运行脚本](case2.R) · Barente 等，[Systematic comparison of affinity plasma proteomic technologies across multiple cohorts reveals generalizability of proteomic prediction](https://doi.org/10.1038/s41467-026-78443-7)，17, 12066。首次在线发表 **2026-10-08**。[PubMed](https://pubmed.ncbi.nlm.nih.gov/43099010/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78443-7) · [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC13812479/)

**想象两名评委。** 一位总给高分，一位总给低分，两人仍可能把选手排成完全相同的顺序。Spearman 相关 ρ 衡量排名的一致趋势。即使 ρ 很高，两台仪器测出的绝对值仍可能不同。

1. 附表 1 的 33,637 行是不同研究比较中探针对的相关系数。用 Olink ID 与 SomaSeq ID 组合为键，共 3,311 对。这里同一队列可以进行多次平台比较。14 个比较来自 11 个队列。统计图 1A 的覆盖范围时，每个探针对与比较组合只数一次。
2. 对每个探针对的相关系数取中位数与样本标准差 SD，逐对核对附表 3。复算这张表时保留原始全部行。另将重复组合先压为中位数，重算各阈值下保留数量，结果在 `cutoffs.csv`。中位数代表典型水平，SD 表示波动。此处没有按队列样本量加权。
3. 另用附表 2 逐行计算标准化后减标准化前的 ρ，核对每行差值，按研究取中位数，得到 `normalization.csv`。这个差值只描述作者提供的五组比较。

| 核对项 | 论文 | 复算 |
| --- | ---: | ---: |
| 出现在至少 12 个不同平台比较中的探针对 | 1,654 | 1,654 |
| 探针对中位相关系数的中位数 | 0.27 | 0.270064 |
| ρ 中位数严格大于 0.3、0.4、0.6 的对数 | 1,588、1,394、945 | 1,588、1,394、945 |
| 至少 5 个队列的探针对数与 SD 中位数 | 2,703 与 0.11 | 2,703 与 0.112079 |
| 各研究标准化前后变化中位数的最小值、最大值 | −0.0627、−0.0338 | −0.062732、−0.033779 |

**两项次要数据没有复现。** 对至少 5 个队列且 ρ 中位数大于 0.6 的探针对，正文按 SD 小于 0.1 和小于 0.2 分别报告 431 和 757 对。按附表 1 重算并与附表 3 数值逐行核对，得到 **449 和 773**。两个阈值为嵌套集合，不能相加。现有文件无法定位差异原因。主结果的 `PASS` 只覆盖 `checks.csv` 所列项目。运行 `Rscript --vanilla 01-bulk/papers/case2.R --strict` 会对该差异明确报错并以非零状态退出。

**动手做**　打开 `agreement.pdf`，当阈值从 0.3 升到 0.6 时会失去多少对？结果为 643。只有探针对的汇总相关系数，无法从这里重做个体水平的蛋白预测模型或推断哪个检测平台更准确。

## 3 · 三种组学的筛选名单如何产生？

[运行脚本](case3.R) · Lou 等，[Multi-omics profiling uncovers diagnostic biomarker panel, progression-associated subtypes, and prognostic signature in pediatric mitochondrial disease](https://doi.org/10.1038/s41467-026-78387-y)，17, 11476。首次在线发表 **2026-10-09**。[PubMed](https://pubmed.ncbi.nlm.nih.gov/42988808/) · [Crossref](https://api.crossref.org/works/10.1038/s41467-026-78387-y) · [PMC 正文与附表](https://pmc.ncbi.nlm.nih.gov/articles/PMC13740305/)

**想象三个不同规模的考试。** 同一个分数放在不同人数和成绩分布的考场里，排名会变。类似地，BH 校正既依赖 P 值排名，也依赖同时校正的检验数。不能在看到结果后只保留看起来最好的项目再做校正。

1. 从附表 5 读取发现队列中疾病组相对对照组的三个特征级工作表。以有已发表校正值的行作为相应检验集合，分别在各组学内从原始 P 值重算 BH。逐行最大绝对差小于 10⁻¹⁰。这个步骤验证校正算法，无法恢复 RNA 独立过滤的原始决策。
2. 保留 BH 校正值 < 0.05 且 `abs(log2FC) > log2(1.5)` 的特征。下调方向等价于原尺度比值 < 1/1.5。代谢物额外按方法段要求 VIP > 1。VIP 衡量某特征对投影模型的贡献，这里直接读取已发表分数，没有重新训练生成 VIP 的模型。
3. 最后核对上下调标签。图 1A 图注提到 Welch 检验，方法段分别列出 DESeq2、蛋白 t 检验和代谢分析流程。这里从已发布的统计量出发，无法从汇总值解决上游方法描述的差异。

| 组学 | 参与 BH / 总行数 | 通过 BH | 上调 + 下调 | 论文 / 复算 |
| --- | ---: | ---: | ---: | ---: |
| 代谢物 | 898 / 898 | 143 | 52 + 9 | 61 / 61 |
| RNA | 19,872 / 45,399 | 1,403 | 49 + 85 | 134 / 134 |
| 蛋白 | 821 / 821 | 0 | 0 + 0 | 0 / 0 |

**动手做**　打开 `thresholds.csv`。改为严格超过两倍，代谢物和 RNA 分别剩 29 与 13 个。若仍用 1.5 倍，把 RNA 的全部 45,399 行都纳入 BH，134 变成 116。这是一项反事实敏感性检查，不能根据喜欢的名单选择检验集合。没有蛋白通过筛选也不能证明不存在蛋白变化。本课不验证论文诊断性能、个体预测或临床适用性。

## 资料使用边界

所有代码和图形设计由本项目独立编写。仓库不随附工作簿、论文原图、全文或作者代码。案例 1 正文标注 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)，案例 2 和 3 正文标注 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。各附件、所含第三方内容和数据可能另有条款。请在适用权限内开展本地学习，公开、改编或商业使用前分别检查来源条款。仓库许可证只覆盖本项目原创部分。
