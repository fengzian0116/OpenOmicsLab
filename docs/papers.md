# 12 篇论文实操 · 2026 年第四季度

[English](papers.en.md) · [学习路线](guide.md) · [可机读索引](papers.csv) · [R 入口](../papers.R) · [研究方案](protocol.md)

想练习读论文，先做 **01-3**。只需一张补充工作簿，就能看到为什么原始 P 值相同，显著基因数却会改变。想从表达矩阵开始，做 **03-1** 的 GEO 扩展。想学会判断别人能否复现你的结果，比较 **01-2** 的正文与附表。

**找第五章？** `paper(5)` 指向[三篇计算化学应用](../05-computational-chemistry/docs/manuscript.md)和[五篇选读](../05-computational-chemistry/docs/papers-2026.md)。这八篇发表于第四季度之前，课堂示例使用自造数据，单独列出。

## 在 R 中运行一篇

在仓库根目录打开 R。每篇先读表格中的「教学页」，核对来源的使用条件。`install = TRUE` 只安装选中练习缺少的包。Lou 重拟合同时使用 Bioconductor 和 CRAN。第一次运行还会联网下载原始来源的文件。脚本按 SHA-256 校验缓存。原作者的代码和图表不随仓库分发。

```r
source("papers.R", encoding = "UTF-8")
paper()                              # 列出 12 篇，不下载
paper(1, 3, install = TRUE)          # 第一章第三篇
# paper(1, 2, figures=TRUE, install=TRUE)
# paper(1, 3, refit=TRUE, install=TRUE)
# paper(2, 1, figures=TRUE, install=TRUE)
# paper(3, 1, geo = TRUE, install = TRUE)  # 可选，另下约 92.4 MB
# paper(4, 2, figures=TRUE, install=TRUE)
# paper(4, 1, genome="chr22", install=TRUE)
```

控制台最后一行给出第一张图的位置。`paper(2)` 只看第二章目录。也可以在终端执行 `Rscript --vanilla papers.R 4 3 --install`。没有一个默认按钮会自动下载全部论文数据。第 03-2 篇涉及 EndoRISE 的内异症研究用途限制，请先阅读[详细说明](../03-spatial/papers/haney.md)。

**范围**　下表写明可从公开数据重做的环节。12 篇均有独立脚本、数字核对与解读。完成某一图的复算并不意味着复现全部原始处理、研究队列、实验或全文。研究者应逐项报告成功、差异及未能取得的输入。

| 编号与教学页 | 首次在线 | 原论文 | 起点 → 可以核对的结果 |
|---|---|---|---|
| [01-1 全血网络](../01-bulk/papers/li.md) | 10-12 | [Li 等](https://doi.org/10.1038/s41467-026-78440-w) | 97 组差异结果与 28 个验证面板，保留两项 AUC 差异 |
| [01-2 跨平台蛋白](../01-bulk/papers/barente.md) | 10-08 | [Barente 等](https://doi.org/10.1038/s41467-026-78443-7) | 17 份附表与版本固定的注释 → 重做 4,438 个 GO 检验，核对 357 组非零系数数量 |
| [01-3 三种组学](../01-bulk/papers/lou.md) | 10-09 | [Lou 等](https://doi.org/10.1038/s41467-026-78387-y) | 真实矩阵 → 重做 DESeq2、一致性聚类与五个种子的固定面板验证 |
| [02-1 图谱完整性](../02-single-cell/papers/miihkinen.md) | 10-08 | [Miihkinen 等](https://doi.org/10.1038/s41467-026-78221-5) | 图 1–3 → 20 个器官、独立模拟、130,918 种样本组合与 3,629 次簇匹配 |
| [02-2 分类性能](../02-single-cell/papers/README.md) | 11-09 | [Madduri 等](https://doi.org/10.1038/s41467-026-77651-5) | ROC 坐标 → 图 2a 的 120 个 AUC 与分组结果 |
| [02-3 细胞注释](../02-single-cell/papers/README.md) | 11-12 | [Kim 等](https://doi.org/10.1038/s41592-026-03295-4) | 13 份图谱、4 种方法 → 准确率与 ARI 的均值、标准误和配对比较 |
| [03-1 骨组织空间结构](../03-spatial/papers/lin.md) | 10-02 | [Lin 等](https://doi.org/10.1038/s41467-026-77518-9) | 15 张表与 5 张切片的 10x 矩阵 → 29,290 个点位的质控核验、空间图与构成敏感性 |
| [03-2 内异症区域比较](../03-spatial/papers/haney.md) | 10-09 | [Haney 等](https://doi.org/10.1038/s41467-026-78453-5) | 4 张统计表 → 图 2j、4h、5g、5h 的复算及图注差异。限符合条件的研究用途 |
| [03-3 空间分区基准](../03-spatial/papers/zhao.md) | 11-03 | [Zhao 等](https://doi.org/10.1038/s41467-026-78923-w) | 逐点标签、15 份工作簿 → ARI、AMI、NMI 与置换比较 |
| [04-1 跨祖源证据](../04-post-gwas/papers/lyu.md) | 11-04 | [Lyu 等](https://doi.org/10.1038/s41467-026-79302-1) | 72,895,448 行汇总结果 → 147,256 条记录逐条匹配、候选基因筛选与证据核对 |
| [04-2 身高与代谢](../04-post-gwas/papers/height.md) | 11-22 | [Fragoso-Bargas 等](https://doi.org/10.1038/s41467-026-79465-x) | 六幅主图 → 生长轨迹、跨队列比较、39 条 IVW 与两个蛋白平台的 BH 校正 |
| [04-3 SMR 复核](../04-post-gwas/papers/francis.md) | 12-03 | [Francis 等](https://doi.org/10.1038/s41467-026-79691-3) | 619 条入选位点记录 → 固定效应合并、397 个可信集、160 个 Wilson 区间及 6,970 条 SMR |

## 选文标准与核查时间

- 截至 **2026-12-13，上海时间**，按期刊首次在线日期取 2026-10-01 至核查日。逐篇核对 Crossref 的 `published-online`，并对照 Europe PMC 的首次发表记录或期刊网页时间。期刊在线先行版计入，单独的预印本、接收日和未来卷期不计。[索引](papers.csv)含 DOI、期刊页和第二条核对路径。在线先行版可能继续校订，输入文件校验值用于识别本次版本。
- **Q1 属于期刊、学科和指标年度**。参考 [Clarivate 2026 年 6 月 17 日发布的 JCR](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/) 与 [JIF Quartile 口径](https://supportcenter.clarivate.com/s/article/Journal-Citation-Reports-Quartile-rankings-and-other-metrics?language=en_US)。这里用 2025 JIF 年度的公开交叉记录，未登录订阅版 JCR。分区与论文是否能完整复现、研究可靠性和未来录用是不同问题。
- 其中 11 篇来自 *Nature Communications*，eISSN 2041-1723，Multidisciplinary Sciences，公开 JIF 排名 8/140、Q1。[JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html) 与 [Akaturk](https://akaturk.com/journals/19700182758?lang=en) 均列为 Q1。第 02-3 篇为 *Nature Methods*，eISSN 1548-7105，Biochemical Research Methods，公开排名 1/85、Q1。[JournalCompass](https://journalcompass.com/en/journals/nature-methods-15487091.html) 与 [Akaturk](https://akaturk.com/journals/21100778827?lang=en) 均列为 Q1。正式考核前应在所在机构使用的 JCR 中按 ISSN、年份、类别和 JIF Quartile 复核，记录核查日期。
- 这是按方法覆盖和输入可得性挑选的教学样本，期刊集中，部分研究含额外实验。它不能代表所有 Q1 研究的设计，更不能用来估计纯计算论文的录用率。

## 交一份真正可检查的作业

用自己的文字写明「输入版本 → 独立单位 → 计算规则 → 原文数值 → 自算数值 → 差异原因或未知 → 结论边界」。重画一张图，补做一次提前说明的敏感性分析，把未能重做的步骤保留在报告中。若要发展成研究，换成可证伪的问题，先填[研究方案](protocol.md)，单独安排外部验证。
