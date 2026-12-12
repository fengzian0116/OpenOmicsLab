# 读论文、重算结果 · 三个单细胞案例

[English](README.en.md) · [回到单细胞章节](../README.md) · [方法入门](../method-guide.md)

这里复算三篇论文中明确指定的定量结果。全部从作者公开的真实中间数据出发，用独立编写的 R 代码计算、核对并绘制新图。**范围限于指定图表的统计分析**。没有从测序读段重跑整篇论文，也没有重新训练模型。每节区分原文可核对的结论和本教程新增的检验。

| 建议顺序 | 问题 | 原文位置 | 原始下载大小 |
|---|---|---|---:|
| [案例 3](case3.R) | 同一种细胞注释方法会在所有数据集领先吗？ | Kim 等，图 2d–f | 约 0.32 MB |
| [案例 2](case2.R) | 能否从曲线坐标算回 AUC？ | Madduri 等，图 2a | 约 14.1 MB |
| [案例 1](case1.R) | 抽取更少细胞，原先的簇还稳定吗？ | Miihkinen 等，图 3G | 约 5.8 MB |

## 准备与运行

在仓库根目录启动 R。先装缺少的包。案例 1 单独需要 `arrow` 读取 Parquet 列式表。案例 2、3 需要 `readxl`。三者都使用 `digest` 核验 SHA-256。Windows 本机验证版本为 R 4.4.1、arrow 22.0.0、readxl 1.4.5、digest 0.6.39。

```r
needed <- c("digest", "readxl", "arrow")
missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
```

从终端复制任意一行即可独立运行。初次运行需要联网，之后可以从核验通过的本地缓存读取。也可以在 R 控制台用 `source("02-single-cell/papers/case3.R")`，按需替换案例编号。

```sh
Rscript --vanilla 02-single-cell/papers/case3.R
Rscript --vanilla 02-single-cell/papers/case2.R
Rscript --vanilla 02-single-cell/papers/case1.R
```

打开 `results/02-papers/case1/`、`case2/` 或 `case3/`。`source.txt` 记录网址和摘要，`session.txt` 记录版本，`checks.csv` 逐项列出目标值、实际值、允许绝对误差及是否通过。核验失败时脚本报错退出。下载失败先核对原文附件能否访问。摘要不符时保留旧文件，检查上游是否换版，不要直接删除校验条件。

## 案例 1 · 抽样深度与聚类稳定性

[图 1–3 进阶实操](miihkinen.md) · 比较元数据版本、模拟丰富度、枚举样本组合并重算最优匹配。下方是图 3G 的入门练习。

Miihkinen M, Chu Y, Vakkilainen S et al. [Estimating the completeness of large-scale single-cell sequencing projects](https://doi.org/10.1038/s41467-026-78221-5). *Nature Communications* 17, 11444. 2026-10-08. [GitHub](https://github.com/mitroe/AtlasCompleteness) · [Zenodo](https://doi.org/10.5281/zenodo.21889282) · [Parquet](https://raw.githubusercontent.com/mitroe/AtlasCompleteness/4ed49afbd63b1fe4874acd4f0d56cbce816edb9c/code/stability_long.parquet) · [R](case1.R)

**直觉。** 一本通讯录里随机抽掉一些人，再用余下的人重建朋友圈。一个团队还能和原先的成员聚在一起，说明它对这次抽样比较稳定。小团队若整个消失，就无法只靠已匹配的团队判断覆盖度。

**怎样计算。** 作者对人前额叶单核测序样本抽样并重新聚类，再按图连通度匹配原始簇与新簇。这里从固定提交 `4ed49afb` 的 1,991,060 行汇总表开始。`full` 是完整数据簇间的连接，`inter` 给出完整与抽样簇之间的连接，`assign` 给出匹配。按样本、抽样数、轮次与簇号核对 49,967 组匹配，不能直接按行号拼接。

1. 原簇内连接取 `full` 对角元素，匹配连接取 `inter` 中对应项。两边分别取最小正数，再求平均作为零值修正量，本次为 0.001586。
2. 两边各加修正量并以 1 为上限。匹配连通度除以原簇内连通度，再截到 1，得到簇一致性 CA。
3. 在每个样本每种深度上先跨匹配项取均值，再跨可用样本取中位数。原文选定的七个样本用固定表中样本键的字节排序位置匹配。更换版本需重新核对样本选择。

**原文目标与实测。** 图 3G 对应正文指出，每样本 3,000 至 4,000 个细胞时 CA 中位数超过 0.95。`stability.csv` 中 3,000 个细胞时有 7 个样本，中位数 0.966450。4,000 个细胞时仅 6 个样本有记录，中位数 0.969126。`stability.pdf` 的竖线是样本范围。3,000 个细胞时最低约 0.933，低于 0.95。

**再检查。** 让每轮抽样等权，两个中位数约为 0.965977、0.969028。比较各深度时可用样本发生了变化，因此不能仅凭这两点确定最优测序量。这里没有重新聚类，也没有重算物种丰富度估计或验证全部稀有群体的召回率。

## 案例 2 · 从 120 条 ROC 曲线重算 AUC

Madduri AV, Ellis RJ, Lakhani CM et al. [Single-cell machine learning uncovers genetically anchored, cell-type specific programs of Alzheimer’s disease](https://doi.org/10.1038/s41467-026-77651-5). *Nature Communications* 17, 11124. 2026-11-09. [GitHub](https://github.com/AdiVM/TriSCOPE_RNASeq_Alzheimers_Analysis) · [Zenodo](https://doi.org/10.5281/zenodo.21793738) · [XLSX](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-77651-5/MediaObjects/41467_2026_77651_MOESM29_ESM.xlsx) · [R](case2.R)

**直觉。** 调低一个报警器的门槛，会抓住更多真实事件，也可能增加误报。ROC 曲线记录一系列门槛下的误报率 FPR 和检出率 TPR。曲线下面积 AUC 反映排序能力。随机排序的期望 AUC 是 0.5。

**怎样计算。** 只读 `Fig2a` 工作表，保留 `individual_split` 曲线。6 类脑细胞 × 4 种特征组合 × 5 次训练测试划分，得到 120 条曲线。对每条曲线，按原顺序累加 `FPR 增量 × 两端 TPR 均值`。从 `(0,0)` 到 `(1,1)` 的对角线应得 0.5。各次划分等权求均值。标准差用偏差平方的均值再开方，分母为 5。R 的 `sd()` 默认分母为 4，本例把两者都列出。

**原文目标与实测。** 对 `APOE + Genes`，原文报告六类平均 AUC 下限为 0.620 ± 0.072，上限为 0.695 ± 0.052。`auc-summary.csv` 重算得到兴奋性神经元 0.620486 ± 0.072219，抑制性神经元 0.694878 ± 0.052152。`auc-splits.csv` 核验所有单次 AUC，最大绝对差小于 10⁻¹⁰。`auc.pdf` 中每个圆点代表一次划分，菱形代表平均。

**再检查。** 每条曲线点数不同，直接对每行重复出现的 `split_AUC` 求平均会引入隐性加权。五次划分可能复用供者，离散程度不能直接当置信区间。这里只检查已发表的曲线与汇总值，未训练分类器，也未验证临床诊断效用。

## 案例 3 · 比较 13 个图谱上的注释表现

Kim S, Cheong S, Lee S et al. [PANGEA: an integrated cell atlas across diverse biological contexts enables systematic profiling of multicellular responses in human diseases](https://doi.org/10.1038/s41592-026-03295-4). *Nature Methods* 23, 2511–2524. 2026-11-12. [GitHub](https://github.com/srkim727/pangeapy) · [Zenodo](https://doi.org/10.5281/zenodo.14607972) · [XLSX](https://static-content.springer.com/esm/art%3A10.1038%2Fs41592-026-03295-4/MediaObjects/41592_2026_3295_MOESM7_ESM.xlsx) · [R](case3.R)

**直觉。** 批改分类练习时，准确率看每张卡片的标签是否正确。调整兰德指数 ARI 看两张卡片应该在一起还是分开，并扣除偶然一致的影响。即使两组标签名字互换，成员分组完全一致时 ARI 仍可为 1。

**怎样计算。** 读取 `Fig. 2d-f`。必须恰好有 13 个数据集 × 4 种配置 × 2 个指标，共 104 行，每种组合一行。图谱等权求均值，均值标准误按样本标准差除以 `sqrt(13)`。`scType_Target` 表示使用匹配器官参考的配置。

**原文目标与实测。** 原文认为 PANGEA 在两个指标的平均表现均领先。以下为 `benchmark.csv` 的重算值，精确数值用作固定输入的回归测试。`benchmark.pdf` 中线段表示均值上下各一个标准误。

| Method | Accuracy ± SE | ARI ± SE |
|---|---:|---:|
| PANGEA | 0.9381 ± 0.0189 | 0.6341 ± 0.0813 |
| SingleR | 0.8148 ± 0.0380 | 0.5260 ± 0.0638 |
| scType | 0.4064 ± 0.0649 | 0.4088 ± 0.0501 |
| scType_Target | 0.5699 ± 0.0742 | 0.4306 ± 0.0556 |

**再检查。** `paired-differences.csv` 按数据集配对。PANGEA 对 SingleR 的准确率在 13 个数据集全部领先，ARI 在 10 个领先、3 个落后。平均领先不能保证每个组织都领先。这里只复算公开指标的汇总，未从逐细胞真值重建分类、重新训练模型或检验新组织泛化。

## 日期、分区和使用边界

日期采用期刊论文页面的首次在线发表日，均落在 2026-10-01 至 2026-12-13。早期预印本和卷期日期另计。按 [Clarivate 2026 年 JCR 发布](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/) 的 2025 JIF 年度口径，公开资料交叉核查如下。未访问订阅版 JCR。

- *Nature Communications* · Multidisciplinary Sciences · Q1, 8/140 · [JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html) · [Akaturk](https://akaturk.com/journals/19700182758?lang=en)
- *Nature Methods* · Biochemical Research Methods · Q1, 1/85 · [JournalCompass](https://journalcompass.com/en/journals/nature-methods-15487091.html) · [Akaturk](https://akaturk.com/journals/21100778827?lang=en)

案例 1 和 3 的论文标注 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)，案例 2 标注 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。数据和代码还可能适用单独条款，使用前请查阅对应来源。仓库不分发原始附件、论文插图或第三方源码。工作簿可能包含未使用的其他工作表，请勿上传缓存。
