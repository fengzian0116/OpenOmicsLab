# 五章学习路线 · 从一张图到一项可复核的研究

[English](guide.en.md) · [首页](../README.md) · [安装排错](setup.md) · [12 篇论文](papers.md) · [研究方案](protocol.md) · [26 个固定版本的 GitHub 来源](sources.md)

学计算化学可以[直接跳到第五章](#chemistry)。学组学分析可以从下方的 R 练习开始。

## 第一次打开 R

把解压后的 `OpenOmicsLab` 看成实验台。数据表是材料，脚本记录步骤，`results` 收集结果。双击项目文件，或在 R 中把工作目录设到含 `start.R` 的文件夹。把以下四行复制到 Console。

```r
getwd()
stopifnot(file.exists("OpenOmicsLab.Rproj"))
source("start.R", encoding = "UTF-8")
read.csv("results/start/effects.csv")[1:2, ]
```

`<-` 表示把右边的值保存到左边的名字。`#` 后面是给人看的注释。`[1:2, ]` 取第一、二行并保留全部列。`NA` 代表未知或未计算，填成 0 会改变问题。第一张图见 `results/start/effects.png`。在模拟的 16 个样本中，Feature_A 的 log₂ 差值约 1.046。自己输入 `2^1.046`，得到约 2.06 倍。若目录检查失败，先用 `list.files()` 确认是否还在 ZIP 包的上一层。

## 跟着手头的输入选课

| 你手里有什么 | 先理解，再操作 | 进阶问题 | 论文与自己的数据 |
|---|---|---|---|
| 基因 × 样本原始整数计数，或者蛋白、代谢物连续强度 | [统计直觉与公式](../01-bulk/method-guide.md) · [主教程](../01-bulk/README.md) | [把答案提前给模型会怎样？](../01-bulk/advanced.md) | [三篇论文](../01-bulk/papers/README.md) · [公开配对研究](../01-bulk/paired-study.md) |
| 基因 × 细胞计数、细胞条形码和供者表 | [从 UMI 到伪批量](../02-single-cell/method-guide.md) · [主教程](../02-single-cell/README.md) | [细胞更多，为什么可能错得更多？](../02-single-cell/advanced.md) | [三篇论文](../02-single-cell/papers/README.md) · [自己的 10X 文库](../02-single-cell/CUSTOM.md) |
| 空间计数、坐标、组织标记和切片归属 | [从地图理解统计](../03-spatial/method-guide.md) · [主教程](../03-spatial/README.md) | [24 张切片有几次独立重复？](../03-spatial/advanced.md) | [三篇论文](../03-spatial/papers/README.md) · [经典 Visium](../03-spatial/visium.md) |
| GWAS、QTL、效应等位基因或 LD | [从位点到假设](../04-post-gwas/method-guide.md) · [主教程](../04-post-gwas/README.md) | [共定位能证明因果方向吗？](../04-post-gwas/advanced.md) | [三篇论文](../04-post-gwas/papers/README.md) · [外部工具](../04-post-gwas/external/README.md) |

每章第一次只读类比，先能说清「一行、一列、一个点各代表什么」。第二遍对着公式核对输入、单位和假设。第三遍只改一个参数，写下预期再运行。换真实数据时先把样本分组、重复和批次记录清楚，保留输入副本。连续强度、TPM 和原始计数不能随意混用。

## 低门槛的四次反例实验

与主教程独立。前三章只需基础 R，第四章另需 `coloc`。只跑一章，改动最后一个数字即可。主教程使用 `lab("check", 2)`、`lab("install", 2)`、`lab("run", 2)`，详细安装见[环境说明](setup.md)。

```r
source("lab.R", encoding = "UTF-8")
lab("advanced", 1)
# lab("advanced", 2)
# lab("advanced", 3)
# if (!requireNamespace("coloc", quietly = TRUE)) install.packages("coloc")
# lab("advanced", 4)
```

| 打开 `results/advanced/` 中的文件 | 默认模拟的核对数 | 学会纠正哪句话 |
|---|---|---|
| `01-bulk/null_repeats.csv` | 对成绩列分别求均值。30 轮无信号模拟中，提前筛选时平衡准确率均值约 0.867，训练折内筛选约 0.493，外部约 0.499 | 「交叉验证分数高，就能在新队列表现好」 |
| `02-single-cell/rates.csv` | `few_null` 中把细胞当独立重复时拒绝率 0.752，按供者为 0.056 | 「测了 1,200 个细胞，就有 1,200 次独立重复」 |
| `03-spatial/tests.csv` | 12 位供者分成两组有 924 种分配，主比较 42/924，打乱空间位置为 774/924 | 「图看起来一片红，已经足够证明组间空间差异」 |
| `04-post-gwas/evidence.csv` | 中介与水平多效性模型能给出同样约 0.9997 的 H4 后验支持 | 「两个性状共享信号，就证明 X 导致 Y」 |

这些数值是固定参数下的教学校验点，无法当作其他研究的错误率或效应预测。版本、数据和分析设置会改变结果。

## 第一次做真实分析

从[配对研究](../01-bulk/paired-study.md)的八列真实计数开始。四个人各有两次观测。读图时先沿着线看同一个人怎样变，再看组平均。重算 CRISPLD2 得到 log₂ 倍数变化 2.614，模型区间约 2.215 至 3.013。四对观测的穷举符号翻转给出 P = 0.125。两种方法的假设和可达到的精度不同。该研究是额外的经典例题，未计入 2026 年论文。

![每条连线连接同一供者的两个条件，图中展示配对表达与敏感性。](pairing.png)

再从[论文目录](papers.md)选一篇。实际操作从论文报告的效应量开始，沿着代码找到原始输入和匹配键。记录一个成功复现的数值、一次未通过的检查或敏感性结果，以及一个暂时不能回答的问题。

<a name="chemistry"></a>
## 第五章 · 用 R 核对 Python 的结果

五章都能用同一种方法做敏感性分析。固定输入，只改变一个条件，再问哪些结论能保留。组学分析得到的关联基因名单本身无法确定分子结构或证明结合。这里直接用第五章的自建教学材料。

[免安装读图](../05-computational-chemistry/docs/first.md) · [环境准备](setup.md#chemistry) · [三种 Word 教材](../05-computational-chemistry/docs/README.md) · [12 个计算化学教学仓库](../05-computational-chemistry/docs/teaching-sources.md)

环境就绪后，试着核对一个判断。如果第一名没变，保留前两名的名单会不会变？先猜，再看表。

```r
source("lab.R", encoding = "UTF-8")
out <- lab("run", 5)
x <- read.csv(file.path(out, "similarity", "ranking.csv"))
x[1:3, ]
x$id[x$rank <= 2]
x$id[x$alt_rank <= 2]
sum(x$rank != x$alt_rank)
```

半径为 2 时，前两名是丁醇和乙醇。半径为 1 时，前两名是丁醇和戊醇，两者均为 0.875。按 ID 排列解决的是显示顺序，不能证明谁更好。把两处 2 改为 3，名单相同，但仍有两个名次变化。

| 实验 | 在第五章 `results/` 下查什么 | 如何判断 |
|---|---|---|
| [分子动力学](../05-computational-chemistry/docs/advanced.md) | 对照 `md/dt1.csv` 和 `md/dt4.csv` 的 51 个对应时间点 | 比较步长要对齐物理时间。相邻帧不能算 51 次独立重复 |
| [虚拟筛选](../05-computational-chemistry/docs/virtual-screening.md) | 对比 `similarity/ranking.csv` 的 `score` 与 `alt_score` | 截点处的同分处理会影响保留名单 |
| [量子化学](../05-computational-chemistry/docs/foundations.md#qm) | 在 `h2/coarse.csv` 和 `h2/fine.csv` 分别找 `total_Eh` 最低的一行 | 同一基组下，采样最低点由 0.75 变为 0.71 Å。加密网格能减少离散误差，模型误差仍在 |

运行 `lab("advanced", 5)` 比较多个初态、不同指纹和基组。随后从[三篇写作课](../05-computational-chemistry/docs/manuscript.md)或[五篇选读](../05-computational-chemistry/docs/papers-2026.md)中选择一篇。课堂示例使用自造数据，[验证记录](../05-computational-chemistry/docs/validation.md)另列原论文复核范围。

## 学习目标与持续更新

| 阶段 | 交付的能力 | 验收或下一步 |
|---|---|---|
| 入门 | 独立跑出图、读懂方向并处理路径错误 | 复跑 `start.R`，把 `shift` 置零后预言方向，再恢复默认值 |
| 四章方法 | 能用类比解释，再给出正式定义和一个失败条件 | 四套主示例、四个进阶实验和每章三个论文入口已在 Windows R 4.4.1 运行。检查[验证说明](validation.md) |
| 论文复核 | 把一条结论追到数据版本、分母、检验和代码 | 按图补齐可公开的上游环节。优先追溯只提供汇总统计的案例。受控输入保留申请路径，无法获取时列明缺口 |
| 独立研究 | 能区分探索、复算和独立验证 | 用[研究方案](protocol.md)固定主要结局、最小有意义效应、负对照、验证人群和停止条件。假设未获支持也报告 |
| 投稿准备 | 他人能从干净环境重跑关键图表 | 保留版本、命令、结果偏差、许可证和复核人。每轮更新重跑[检查脚本](../tests/smoke.R)，不得把教材例题当作原创发现 |

期刊分区只用于阅读筛选和投稿评估。没有流程能保证发表日期、篇数或录用。先把一个值得回答的问题和它需要的证据写清楚，再选方法。
