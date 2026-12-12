# 01 进阶实验 · 没有真实信号，为什么交叉验证还能得到 87%？

[English](advanced.en.md) · [返回入门课](README.md) · [完整双语脚本](advanced.R)

**先在脑中做一次预测。** 120 个独立样本，每人 1,800 个随机特征，组别由随机数决定。从中挑出两组均值差最明显的 24 个特征，再用五折交叉验证做分类。你预计正确率接近多少？

这个实验把一个常见错误单独拿出来观察。两条路线使用同一批样本、同一折分、同一个分类器。唯一改变的是**哪一步能接触验证标签**。全部输入在本机模拟，无需第 01 章的输出，也不需安装扩展包。

## 第一次运行

在仓库根目录执行。终端用 `Rscript --vanilla 01-bulk/advanced.R`。若想跟做后面的实验，在新的 R 会话中运行下面几行即可，两种入口选一种。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
source("01-bulk/advanced.R", encoding = "UTF-8")
round(colMeans(null[, -1]), 3)
read.csv(path("null_gap.csv"))
```

打开 `results/advanced/01-bulk/validation.pdf` 左图。纵轴为平衡准确率，即灵敏度与特异度的平均数，虚线是随机水平。每个箱体概括 30 次独立无信号模拟。R 4.4.1 下默认参数运行结果如下。

| 无信号模拟 | 什么时候筛选特征 | 平均平衡准确率 |
| --- | --- | ---: |
| `leaky_cv` 故意犯错 | 在分折前使用全体开发样本的标签 | 0.867 |
| `foldwise_cv` 折内筛选 | 每折仅用该折的训练样本 | 0.493 |
| `external` 新样本 | 训练结束后锁定特征、权重与阈值，再生成 300 个独立样本 | 0.499 |

**为什么连随机标签也能“预测”？** 在 1,800 个随机特征中，总会有一些碰巧符合这 120 人的标签。若用全体标签筛选，即便拟合时拿走了 24 名验证对象，名单也已经携带他们的信息。看 `develop()` 中的 `full_panel` 和 `panels[[f]]`。两行代码都在训练折重新估计权重，只有第二行在折内重做筛选。

**自己核算一次。** 在下一个带信号的实验中，B 队列有 100 名阳性和 200 名阴性，分别判对 80 名和 171 名。平衡准确率是 (0.80 + 0.855) / 2 = 0.8275。直接计数的总准确率为 251 / 300，给人数更多的阴性组赋予了更大权重。下面用逐人预测表复核这组数字。

```r
pred <- read.csv(path("external_predictions.csv"))
with(subset(pred, startsWith(id, "B-")), table(truth = y, prediction = predicted))
read.csv(path("summary.csv"))
```

## 初学者实验 · 同一模型换一台仪器

带信号的实验另行生成 A 队列。前 8 个特征在阳性组均值高 0.85，噪声标准差为 1。用 A 的 120 人完成开发后，脚本序列化模型为 `frozen.rds`，再生成两个独立的外部队列。B 沿用 A 的测量方式。C 的前 8 个特征对所有人统一增加 1.1，模拟仪器偏移。两个队列各有 100 名阳性和 200 名阴性。看右图与 `summary.csv`。

| 评估 | 灵敏度 | 特异度 | 平衡准确率 |
| --- | ---: | ---: | ---: |
| A 全体先筛选，仅作反例 | 0.933 | 0.900 | 0.9167 |
| A 折内筛选 | 0.717 | 0.750 | 0.7333 |
| B 独立验证 | 0.800 | 0.855 | 0.8275 |
| C 偏移后独立验证 | 1.000 | 0.145 | 0.5725 |

C 中所有阳性都判对了，但 200 名阴性里误判 171 名。固定阈值下，整体向阳性方向移动就能造成这一现象。B 与 C 还抽到了不同的人。要单独观察偏移，将另一个合成队列 D 的随机种子固定，只改变偏移量。这是配对敏感性分析，四列共用同一批模拟对象。

```r
offsets <- c(0, .4, .8, 1.2)
stress <- sapply(offsets, function(offset) {
  d <- cohort("D", 1707, 100, 200, effect, offset)
  metrics(d$y, predict_margin(locked, d$x))
})
colnames(stress) <- offsets
round(stress, 3)
```

默认参数下特异度从 0.855 降到 0.070。试把 `offsets` 换成 `c(-1.2, -.8, -.4, 0)`。先猜哪项指标会下降，再运行。若已在某个中心依据标签改阈值，该中心就参与了开发，需要新的独立验证。

## 研究者复核 · 四件会改变结论的事

### 1. 选择过程属于模型

用训练样本的两组均值差绝对值除以该特征的总体样本标准差，取前 24 名。设其中一个特征的组均值为 a、b，训练集标准差为 s，新值为 x。这个特征的分数贡献为 `(x - (a+b)/2) * (b-a) / s^2`。对入选特征求和，分数不小于 0 判为阳性。这是标准化空间的最近质心分类，分数没有概率含义。

`frozen.rds` 保存特征 ID、两组中点、尺度、权重、阈值和训练对象编号。`predict_margin()` 按列名匹配，无需外部队列标签、均值或方差。五折内部评估每次用 96 人训练，最终冻结使用 120 人。两种评估的训练规模与抽样误差不同，单次 B 高于折内结果并不矛盾。

本实验在运行前固定 k。如果按结果挑 k、LASSO 的 lambda 或 SVM 的 cost，需在每个外层训练折内再划内层折，连同缺失填补、标准化、筛选一起重做。外层验证对象只用于评估。重复测量按供者整体划分。若目标是迁移到新中心，考虑按中心留出。

### 2. 区间覆盖了哪些随机性

`summary.csv` 在外部队列内按真实类别分层、有放回地重抽受试者 1,000 次，取平衡准确率的 2.5% 和 97.5% 分位数。B 得到约 0.783–0.873。模型已固定，区间不涵盖重新训练造成的变化，也不能推断新仪器偏移。交叉验证各折共享训练对象，脚本对其区间留空。

C 的阳性组 100 人全对。重抽这 100 人永远不会出现假阴性，百分位区间可能过窄。`conservative_intervals.csv` 另用二项分布对灵敏度和特异度分别求 97.5% 精确区间。每个中心内用 Bonferroni 保证两项同时覆盖至少 95%，再将对应端点取平均，得到平衡准确率的保守区间。C 约为 0.525–0.605。条件是各类内部独立同分布的二元判定。存在聚类时需按独立单位重新设计抽样和推断。

### 3. 用已知真值拆穿漂亮的结果

`selection.csv` 可用来审计每个特征的真值及五折入选次数。默认模拟里 8 个真实信号都入选，但固定 24 个名额使另 16 个无效特征也进入冻结模型。折间训练集相互重叠，五折频数不等于独立重复验证次数。

```r
with(read.csv(path("selection.csv")), table(planted, in_frozen))
q <- read.csv(path("null_repeats.csv"))
gap <- q$leaky_cv - q$foldwise_cv
c(mean_gap = mean(gap), mcse = sd(gap)/sqrt(length(gap)))
```

成对比较每轮阴性对照，两条路线的差值均值约 0.373，蒙特卡洛标准误约 0.011。这只描述给定生成机制下模拟均值的精度。它不代表真实研究的偏差一定有 37 个百分点。可修改脚本顶部的 `p` 或 `k`，一次改一个，并在重跑前保留上次输出。每轮参数与环境保存在 `settings.csv` 和 `session.txt`。

### 4. 验证坏输入确实失败

脚本会检查四种错误及其具体原因，并验证打乱列序仍得到相同分数。下面的命令应返回 `participant_overlap` 与 `missing_feature`。若返回正常预测，应停止并调查。

```r
tryCatch(predict_margin(locked, discovery$x), error = conditionMessage)
one_missing <- site_b$x[, colnames(site_b$x) != locked$features[1]]
tryCatch(predict_margin(locked, one_missing), error = conditionMessage)
```

另外两项测试拒绝非有限值与单一类别评估。编号不重复只能排除显性的重复，真实研究还需核实跨队列别名、亲缘关系和标本来源。

**一份可核查的结论。** 在指定模拟下，全体样本筛选夸大了内部评估结果。锁定模型在同测量机制的独立样本上保持部分区分能力，但仪器偏移下特异度大幅下降。该实验没有验证真实诊断价值，也不能由入选名单推出因果机制。

## 教学思路与原始研究

- [scikit-learn 常见误区](https://github.com/scikit-learn/scikit-learn/blob/main/doc/common_pitfalls.rst) 提醒在无信号数据上检查特征选择泄漏。本实验增加了成对重复、独立队列及偏移检查。
- [tidymodels 的 rsample 教程](https://github.com/tidymodels/rsample/blob/main/vignettes/Common_Patterns.Rmd) 介绍划分与重抽样。本实验保留逐人样本外预测，便于独立复算。
- [Tidy Modeling with R 的工作流一章](https://github.com/tidymodels/TMwR/blob/main/07-the-model-workflow.Rmd) 讨论评估完整建模过程。这里用 R 自带函数显式保存每个拟合量。
- [Ambroise 与 McLachlan，PNAS，2002](https://pubmed.ncbi.nlm.nih.gov/11983868/) 在基因表达分类背景下研究了选择偏差。

脚本、文字、模拟数据和图表独立编写。以上链接供方法延伸阅读。
