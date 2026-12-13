# OpenOmicsLab 交接记录 · 2026-12-13

[English](HANDOFF.en.md) · [教材首页](README.md) · [12 篇论文索引](docs/papers.md) · [验证记录](docs/validation.md) · [方法与来源](docs/sources.md)

**第五章已整合。** 在 `12acccc` 的图解版上接入[五章路线](docs/guide.md)、[R 启动入口](docs/setup.md#chemistry)和[独立测试](05-computational-chemistry/docs/validation.md)。`lab("run", 5)` 调用专用 Python 环境，`all` 只跑前四章。`paper(5)` 列出计算化学教材入口。3 篇应用与 5 篇选读均早于第四季度，课堂演示使用自造数据。Word 版 B8 的 WSL 变量勘误见[下载页](05-computational-chemistry/docs/README.md)。

后续同步前检查远端 `main` 和本地改动。前四章原交接记录保留在下方。旧建章提示词仅供归档，维护流程见[贡献指南](CONTRIBUTING.md)。

## 已交付

- 前四章各有中英文入门教程、方法导读、模拟主流程、进阶练习和三篇论文案例。另有[零基础入口](docs/guide.md)、[真实配对研究](01-bulk/paired-study.md)、[研究方案](docs/protocol.md)和 26 个固定版本的 GitHub 来源。
- 12 篇案例均已运行指定的定量核对。**复现深度逐篇不同，尚未实现 12 篇从原始数据到全部图表的完整复现。** 论文首发日期截至 2026-12-13，JCR 使用 2026 年发布的 2025 JIF 学科分区公开记录交叉核查，未登录订阅版。正式使用时请按[索引说明](docs/papers.md)复核。
- 最近的教材提交依次为 [9743790](https://github.com/fengzian0116/OpenOmicsLab/commit/9743790)、[9138355](https://github.com/fengzian0116/OpenOmicsLab/commit/9138355)、[4f02c55](https://github.com/fengzian0116/OpenOmicsLab/commit/4f02c55)、[9656843](https://github.com/fengzian0116/OpenOmicsLab/commit/9656843)。最后一项为第二章图谱完整性扩展。[该次 GitHub 检查](https://github.com/fengzian0116/OpenOmicsLab/actions/runs/49035644255)已通过，覆盖基础测试、目录和前三章的进阶模拟。

## 每篇做到哪一步

| 教学页 | 已核对 | 还需注意 |
|---|---|---|
| [01-1 Li](01-bulk/papers/li.md) | 97 组差异结果、28 组验证面板 | 2 组 AUC 有差异，图谱扩展限符合条款的学术用途 |
| [01-2 Barente](01-bulk/papers/barente.md) | 历史注释重建 4,438 项 GO 检验 | 质控计数与正文不符，严格模式按设计失败 |
| [01-3 Lou](01-bulk/papers/lou.md) | 从真实矩阵重拟合 DESeq2、一致性聚类与固定面板 | 五个种子的 AUC 与已发布分数有差距，面板选择仍需独立验证 |
| [02-1 Miihkinen](02-single-cell/papers/miihkinen.md) | 图 1–3 部分数值、独立模拟、130,918 种样本组合、3,629 次匹配 | 缺原始整合对象和模拟总体。替代元数据 168 类，文中 137 类。未重做聚类 |
| [02-2 Madduri](02-single-cell/papers/README.md) | 图 2a 的 120 条 ROC 曲线 | 当前仅从坐标重算 AUC。尚未重训模型或核对其余主图 |
| [02-3 Kim](02-single-cell/papers/README.md) | 图 2d–f 的 13 个数据集、4 种配置、2 个指标 | 当前从汇总表起算。尚未从逐细胞预测重建评分 |
| [03-1 Lin](03-spatial/papers/lin.md) | 15 张表、5 张切片矩阵和 29,290 个保留点位 | 质控与构成敏感性受可匹配切片限制 |
| [03-2 Haney](03-spatial/papers/haney.md) | 4 张公开表，图 5g 重算约 0.0119 | 图注为 0.00119，保留差异。须遵守 EndoRISE 用途限制 |
| [03-3 Zhao](03-spatial/papers/zhao.md) | 逐点标签重算 ARI、AMI、NMI | 缺原模型推理环境，费用和运行时间仅复核历史表格 |
| [04-1 Lyu](04-post-gwas/papers/lyu.md) | 22 条常染色体，72,895,448 行中匹配 147,256 条显著记录 | 起点为汇总统计，未重做个体级 GWAS |
| [04-2 Fragoso-Bargas](04-post-gwas/papers/height.md) | 6 幅主图中的生长、IVW、蛋白平台与多重检验 | 一对加权中位数模型报告的工具数不同 |
| [04-3 Francis](04-post-gwas/papers/francis.md) | 固定效应合并、可信集、6,970 条 SMR 记录 | 按基因名及 Ensembl ID 得到 51 与 57 个交集，待核映射版本 |

## 复跑前四章上次收尾

使用 Windows R 4.4.1，在仓库根目录运行。前两条只需基础 R。最后一条在缺包时安装并从公开来源下载约 76.4 MB。已从空数据缓存通过 20 项数值核对，也从 `9656843` 导出副本重跑了入门和扩展。完整命令和其余依赖见[验证记录](docs/validation.md)。

```powershell
$R = "D:\R\R-4.4.1\bin\Rscript.exe"
& $R --vanilla tests/smoke.R
& $R --vanilla tests/paper-index.R
& $R --vanilla papers.R 2 1 --figures --install
```

输出在 `results/02-papers/case1/figures/`。先看 `checks.csv` 和 `figures.pdf`，再看 `sources.csv`、`session.txt`。跨机器只需要仓库和合规的输入权限。不要提交 `local/`、`results/`、论文 PDF、第三方源码或受限数据。[复用说明](docs/reuse.md)列出适用边界。

## 如果以后继续

1. 优先补 02-2、02-3。按[论文目录](docs/papers.csv)定位原文与附件，逐图记录输入、使用条款、统计单位、容差和无法取得的对象。先查供者划分和逐细胞标签的可得性，再决定哪些图能从更早阶段重算。
2. 按方法逐项检查「生物学类比、正式定义、输入假设、参数、反例、结果解释」。优先扩充第四章 PWMR 的具体含义及 FUSION、FOCUS、FINEMAP、SuSiE 的独立算例，明确外部软件与 R 教学模拟的差别。
3. 新增脚本同时维护中英文页面、[输入指纹](docs/figure-inputs.csv)和失败测试。先跑本机真实输入，再查看 GitHub Actions。保留阴性结果与原文差异，不能把测试通过写成全文复现或投稿保证。
