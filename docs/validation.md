# 前四章 · 可复跑记录与未解决问题

[English](validation.en.md) · [学习路径](guide.md) · [论文核对表](papers.md) · [GitHub Actions](https://github.com/fengzian0116/OpenOmicsLab/actions/workflows/check.yml)

第五章另见 [CPU 实测与整合记录](../05-computational-chemistry/docs/validation.md)。独立的[计算化学检查](../.github/workflows/check.yml)核对双语命令及 Word 版本，新建专用 Python 环境，通过 R 入口运行三个基础实验，再跑离线测试。

## 运行范围

本地核对日期 2026-12-13，64 位 Windows，R 4.4.1，Bioconductor 3.20。使用项目根目录、UTF-8 和独立的 `Rscript --vanilla` 进程。可以在 PowerShell 中先执行 `$R = "D:\R\R-4.4.1\bin\Rscript.exe"`，再运行 `& $R --vanilla tests/smoke.R`。以下终端示例假设 `Rscript` 已在 PATH。装包见[基础环境](setup.md)、[真实配对研究](../01-bulk/paired-study.md)和[各论文入口](papers.md)。

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla tests/paper-index.R
Rscript --vanilla lab.R run all
Rscript --vanilla lab.R advanced all
Rscript --vanilla gallery.R
Rscript --vanilla 01-bulk/paired-study.R
Rscript --vanilla tests/reproduce.R --geo
Rscript --vanilla tests/figures.R 01-1 01-2 01-3
Rscript --vanilla tests/figures.R 02-1
Rscript --vanilla papers.R 1 3 --refit
# Rscript --vanilla papers.R 1 1 --academic-atlas
Rscript --vanilla tests/figures.R 04-1 04-2 04-3
Rscript --vanilla papers.R 4 1 --chr22
# Rscript --vanilla papers.R 4 1 --autosomes  (~2.16 GB)
```

| 检查 | 本机实测 | 能说明什么 |
|---|---|---|
| `tests/smoke.R` 和 `tests/paper-index.R` | 解析 R 脚本、R 代码块和站内文件链接，校验首图、模拟位点与 12 个不同 DOI | 静态检查无法证明示例块全都能单独执行，DOI 存在和分区需另核查 |
| `lab.R run all` | 四个模拟主流程均运行到各章自测结束，`gallery.R` 重新绘图 | 仅涵盖随附输入。真实测序读段、全部外部软件及在线 API 另计 |
| `lab.R advanced all` | 四个进阶脚本通过自身测试 | 验证刻意构造的反例，不能估计现实世界的发生率 |
| `01-bulk/paired-study.R` | 从 airway 读入真实计数，拟合配对、忽略配对与逐人留一分析 | 8 个样本来自 4 位供者，同源再分析 |
| `tests/reproduce.R` | 分别跑过 12 个案例和 1 套 GEO 扩展。每次检查脚本退出状态、输出图和案例数值 | 13 次执行中有一次是同一篇的深一步分析。**不是 13 篇独立研究或 12 篇全文复现** |
| [第一章逐图练习](../01-bulk/papers/README.md) | 分别通过 19、22、22 项检查，图谱和重拟合另通过 6、14 项 | Li 重算公开评分，Barente 从历史注释重建 GO，Lou 从真实矩阵重拟合并固定特征面板 |
| [第二章图谱实操](../02-single-cell/papers/miihkinen.md) | 从空缓存开始下载，20 项检查通过。另用 `pdftools 3.6.0`、`clue 0.3-66`、`fossil 0.4.0`、`MASS 7.3-65` | 区分 PDF 读数、替代元数据、独立模拟和公开连通度复算 |
| [第四章逐图练习](../04-post-gwas/papers/README.md) | 工作簿分别通过 14、16、17 项具名核对。染色体 22 匹配 2,956 条，全 22 条常染色体匹配 147,256 条 | 仅覆盖汇总数据。已知分歧的核对通过表示差异被准确检出，不能算作与论文一致 |

论文集成测试需要网络或已有校验通过的缓存，默认跳过第 03-2 篇。仅当用途满足 [EndoRISE 条款](../03-spatial/papers/haney.md)时使用 `--endometriosis` 加入该项。`--geo` 单独开启骨组织矩阵分析。清单写入 `results/reproduction/runs.csv`。论文原始附件、数值明细和授权数据均不进入版本控制。

主流程版本见[直接依赖](tested-packages.csv)。本次另用 `airway 1.26.0`、`digest 0.6.39`、`readxl 1.4.5`、`arrow 22.0.0`、`Matrix 1.7.4`、`data.table 1.17.8`、`hdf5r 1.3.12`。L-STAR 标签评分另用 `mclust 6.1.2` 和 `aricode 1.0.3` 复核。版本记录无法代替完整环境锁。主流程中出现部分二进制包基于 R 4.4.3 构建、Seurat UMAP 后端提示和 GenomicSEM 导入重名函数警告，核查后脚本均正常结束。没有验证所有依赖在空包库中能一次安装成功。

[Li 图谱](../01-bulk/papers/li.md)扩展限符合条款的非商业学术用途。[Lou 重拟合](../01-bulk/papers/lou.md)使用已发表的样本矩阵，需在受保护的本机目录运行。另用 `DBI 1.3.0`、`RSQLite 2.4.5`、`mixtools 2.0.0.1`、`DESeq2 1.46.0`、`edgeR 4.4.2`、`cluster 2.1.8.1`、`ranger 0.18.0`。

## 哪些结果保留了差异？

- [01-1](../01-bulk/papers/li.md) 的 28 组 AUC 中 26 组吻合，另两组差异落在并列分数可解释范围。[01-3](../01-bulk/papers/lou.md) 的公开评分复算 AUC 0.962，五个种子重训得 0.913–0.936。
- [01-2](../01-bulk/papers/barente.md) 的两个标准差门槛下，正文为 431 和 757，工作簿复算为 449 和 773。`Rscript --vanilla 01-bulk/papers/case2.R --strict` 在输出对照表后应失败。
- [02-1](../02-single-cell/papers/miihkinen.md) 的 v5 元数据保留 168 类标签，原文为 137 类。抽 3,000 个细胞时已匹配簇 CA 中位数 0.966450，未匹配计零时 0.902020。
- [03-2](../03-spatial/papers/haney.md) 的图 5g 图注 0.00119，与公开代码及原表重算约 0.0119 不符。重复图像处理还会改变结果。
- [03-3](../03-spatial/papers/zhao.md) 的模型费用与运行时间表均值和正文近似值有小差异。两种互信息归一化的排名差异可由计算定义解释。
- [04-2 和 04-3](../04-post-gwas/papers/README.md) 中，一对加权中位数模型的工具数不同。使用基因符号或 Ensembl ID 得到的交集分别为 51、57。保留差异，等待原版本映射证据。

## 托管检查与下一轮

[持续集成](../.github/workflows/check.yml)在 Linux R 4.4.1 执行基础测试、索引检查和前三章进阶实验。它不联网拉取论文附件，不代替本机验证。下一次扩展优先查找可公开核对的逐样本或逐位点输入，按图记录来源、许可、缺失文件和数值容差。原始人群访问授权、未提供的中间文件及付费模型不能由一个脚本补齐。
