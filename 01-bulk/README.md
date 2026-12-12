# 01 · 从计数表到候选特征
[English](README.en.md) · [返回首页](../README.md) · [脚本入口](run.R)

**[2026 年第四季度三篇论文实战](papers/README.md)** · [Li 全血网络与外部验证](papers/li.md) · [Barente 从注释重做 GO 与模型评估](papers/barente.md) · [Lou 从真实矩阵重做三组学分析](papers/lou.md)

**第一次接触组学？先读[方法指南](method-guide.md)。** 从成绩单、投票站和合唱团理解方法，再用真实输出核对统计假设与常见误区。

**公开数据 · [8 列计数能提供几份独立证据？](paired-study.md)** 比较配对与非配对模型，逐位供者复查结果，再解释两种检验为什么得出不同的 P 值。

**进阶实验 · [没有真实信号，为什么交叉验证还能得到 87%？](advanced.md)** 用 R 自带功能做阴性对照，在两个独立模拟队列中验证冻结的模型，检查数据泄漏、平台偏移与区间估计。可以独立运行。

从一张表回答三个问题。**哪些特征存在组间差异？哪些集合整体偏移？哪些特征能在留出的新样本上预测组别？** 三个问题可以产生三份不同的名单。这里用 64 个独立模拟样本和已知的模拟信号，让你看清差别。

## 第一次运行

在仓库根目录打开 R 控制台。安装需要联网，主示例运行时不联网。示例会覆盖 `results/01-bulk/` 下的同名文件。准备自己的数据请使用下文的独立目录。

```r
source("lab.R")
lab("install", 1)
lab("run", 1)
```

终端用户可先运行 `Rscript --vanilla lab.R install 1`，然后运行 `Rscript --vanilla 01-bulk/run.R`。[依赖表](packages.csv)中 TRUE 表示主示例需要的包。测试环境为 Windows、R 4.4.1、DESeq2 1.46.0、GSVA 2.0.7。用 `session.txt` 核对实际环境。末尾看到 `PASS` 后，先看下面四个文件。

| 打开 | 先看什么 | 本机示例 |
| --- | --- | --- |
| `qc.pdf` | 文库大小、检出数、PCA、样本距离 | 两批次的每组各有 16 个样本 |
| `rna_de.csv` | `log2FoldChange`、`padj`、`call` | 420 个基因通过过滤，24 上调、24 下调 |
| `gsea.csv` | `NES` 正负、`padj` | Set_B 在负端富集 |
| `metrics.csv` | 留出集平衡准确率 | LASSO 0.75，SVM 0.875 |

机器与包版本可能影响数值，尤其是随机估计和模块颜色。所有组名、集合名及 G 开头的基因编号均为虚构。分数仅演示方法。

## 0 · 读表、换数据

这里从**定量后**的矩阵开始。[00-simulate.R](00-simulate.R) 生成示例，也故意打乱样本表。想逐步运行时，在同一个 R 会话先复制这段。Windows 出现 `invalid input` 且当前不是 UTF-8 时，此处会切换本会话的字符编码。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
lesson <- function(name) source(file.path("01-bulk", paste0(name, ".R")), encoding = "UTF-8")
options(openomics.bulk.input = NULL)
lesson("00-simulate")
head(read_sheet(input("samples.csv")))
read_sheet(input("counts.csv"))[1:3, 1:5]
```

**改用自己的表**时，跳过生成步骤，把可合法使用、去标识化的 UTF-8 CSV 放进 `data/bulk/`。执行 `options(openomics.bulk.input = "data/bulk")` 后从适用的课开始。输出变为 `results/01-bulk/custom/`。每次换输入都重跑对应的上游脚本，勿混用旧 RDS。切回示例用 `options(openomics.bulk.input = NULL)`。

| 文件 | 第一行示意 | 内容 |
| --- | --- | --- |
| `samples.csv` | `sample_id,batch,group` | 每个生物学重复一行，例如 `S01,A,control`。两组名固定为 control 和 case |
| `counts.csv` | `feature_id,S01,S02,...` | 每行一个基因，每列一个样本，原始非负整数，无缺失 |
| `protein.csv`、`metabolite.csv` | 同上 | 正的原始强度，缺失填 NA 或留空。只运行第 3 课时无需计数表 |
| `sets.csv` | `set,feature_id` | 每行一个集合与基因的关系，例如 `Set_A,G001`。仅第 4 课需要 |

[common.R](common.R) 保留前导零与原列名，拒绝重复编号，按样本编号重新排列表达列。重复基因名应先查明是转录本、别名还是重复测量。技术重复不能当独立样本。若有供者配对，需重新设计模型并按供者划分训练集。该模板假定两组独立，每组至少 3 个样本。这是练习的运行门槛，样本量应按实际功效规划。确认只有一个批次时，batch 列统一填 A，脚本会自动使用 ~ group 并跳过去批次。不要把未知批次当成单一批次。

第一次替换数据时，先单独运行下面一段。多批次时每行写真实批次标签，例如 A、B、C。若模型打印 `~batch + group`，表示在批次相同的条件下比较组别。若打印 `~group`，请确认确实只有一个批次。第 2、3、4、6 课共用这条规则，下文的批次调整针对多批次示例。第 5 课的预测模型不使用批次作为特征。

```r
lesson("common")
meta <- read_samples(input("samples.csv"))
table(meta$batch, meta$group)
analysis_formula(meta)
```

## 1 · 检查能否比较

运行 [01-read-qc.R](01-read-qc.R)。

```r
lesson("01-read-qc")
read.csv(out("design.csv"))
head(read.csv(out("qc.csv")))
```

1. 先数每个批次的组别。如果 A 全是 control 且 B 全是 case，模型无法分离批次与组别效应。脚本会停止，此时需回查设计。
2. `min_count = 10`，要求计数达到 10 的样本数不少于较小组的样本数。本例每组有 32 个模拟样本，所以至少需要 32 个达标样本，不限组别。检查 `filter.csv`，根据测序深度和研究目的预先确定阈值。
3. 翻阅 `qc.pdf`。PCA 使用 log2(CPM+1)，颜色代表组别，形状代表批次。样本偏离时先核查标签、测序深度、比对率、链特异性、注释版本和处理记录。图上位置本身不足以决定删除。保存排除依据。

## 2 · 用 DESeq2 解释一个基因

[02-deseq2.R](02-deseq2.R) 读取第一课保存的原始整数计数，在负二项模型中使用 `~ batch + group`，对比 case 相对 control。不要把 TPM、FPKM、VST 或四舍五入后的连续值交给这个入口。转录本定量请查 [DESeq2 的导入说明](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)。

```r
lesson("02-deseq2")
d <- read.csv(out("rna_de.csv"))
table(d$call)
head(transform(d, ratio = 2^log2FoldChange), 3)
```

示例中的 G029 的 `log2FoldChange` 约 −2.00，按模型估计 case 约为 control 的四分之一。`baseMean` 是归一化计数的跨样本均值，`lfcSE` 是效应标准误，`lower95` 与 `upper95` 为逐基因近似区间。`stat` 是带方向的 Wald 统计量。`pvalue` 检验效应是否为零，`padj` 默认经 BH 多重检验校正。独立过滤或异常值处理可产生 NA，勿改成零。

`alpha = 0.05` 和 `effect_cutoff = 1` 同时筛选调整后 P 值和效应估计。要检验效应是否超过指定幅度，请另用 `results(..., lfcThreshold = 1, altHypothesis = "greaterAbs")`。在 `de.pdf` 对照火山图、MA 图、离散度趋势与前 25 行的行标准化热图。热图已用组别信息选行，不能用作独立预测证据。合成数据有时会自动改用局部离散度拟合，可结合趋势图检查。

## 3 · 蛋白组与代谢组强度

[03-intensities.R](03-intensities.R) 单独读取样本表和两份强度表。如果只有蛋白组，可在脚本中设 `assays <- "protein"`。示例从已完成仪器质控、峰或肽段汇总的特征表开始。

```r
lesson("03-intensities")
head(read.csv(out("protein_de.csv")))
head(read.csv(out("metabolite_detection.csv")))
```

- 先查 `*_detection.csv`。每组至少 75% 可观测，且该行剩余样本仍能估计各项系数，才进入模型。脚本保留 NA。低于检出限导致的非随机缺失可能有偏，整组缺失需要单独研究检出率。先区分仪器零值、未检出和已经 log2 的数值。
- log2 后按样本中位数居中，假定大部分特征稳定。看 `*_qc.pdf` 两张图。若有系统性的整体改变或此前已完成归一化，应核对内标、混合质控样本及进样顺序，重新评估 `center_medians`。已取对数的输入还需修改尺度检查和 log2 步骤。
- [limma](https://bioconductor.org/packages/release/bioc/html/limma.html) 按批次和组别拟合，再用经验贝叶斯稳定方差。读 `logFC`、`CI.L`、`CI.R` 与 `adj.P.Val`。示例蛋白 p001 约 +1.05，即 case 强度约为 control 的 2.06 倍。代谢峰编号需要独立鉴定才能赋予分子名称。

## 4 · ORA、GSEA、GSVA 分别回答什么

[04-gene-sets.R](04-gene-sets.R) 接在第二课之后。集合均由模拟脚本预先定义，不含 GO 或 KEGG 条目。

```r
lesson("04-gene-sets")
read.csv(out("ora.csv"))
read.csv(out("gsea.csv"))[, c("pathway", "NES", "padj")]
read.csv(out("gsva_de.csv"))[, c("set", "score_difference", "adj.P.Val")]
```

| 方法 | 输入与计算 | 避坑 |
| --- | --- | --- |
| ORA 过度代表分析 | 以 padj 有效的基因为背景，取上调名单做超几何上尾检验。Set_A 的 32 个成员命中 24 个，背景共 420 个，全部上调基因共 24 个 | 依赖命中阈值。分析下调时把 hits 条件改为 down，背景保持不变 |
| [fgsea](https://bioconductor.org/packages/release/bioc/vignettes/fgsea/inst/doc/fgsea-tutorial.html) 预排序 GSEA | 保留原始 P 值与统计量均有效的基因，按带符号的 Wald 统计量排序。NES 表示标准化富集分，leadingEdge 是驱动富集的成员 | 可以没有显著单基因。不要只传差异名单。基因间相关可能影响结果 |
| [GSVA](https://bioconductor.org/packages/release/bioc/vignettes/GSVA/inst/doc/GSVA.html) | 对 VST 连续矩阵使用 Gaussian 核，得到集合 × 样本分数。再用 limma 调整批次估计组间分数差 | `score_difference` 的单位是分数。跨批次或队列直接比较绝对分数要谨慎 |

每种方法分别按有效背景重算集合大小，默认 10–500，课内至少保留两个集合。核查物种和 ID 类型，重复的集合成员关系会去重。Set_B 在上调 ORA 中命中为零，GSEA 却呈负向富集，两者可以同时成立。Set_A 的 GSVA 组间差异在本机校正后约 0.087，即使 ORA 显著也不能跳过多重检验。

## 5 · LASSO 和线性 SVM

[05-classifiers.R](05-classifiers.R) 从样本表和全部原始计数重新开始，每类至少 10 个独立样本。不要把上面筛出的基因直接作为输入，这会让测试样本的标签提前参与筛选。

```r
lesson("05-classifiers")
read.csv(out("metrics.csv"))
w <- read.csv(out("features.csv"))
subset(w, lasso_beta != 0)
head(w, 10)
```

1. 每个样本单独换算 log2(CPM+1)。按组分层，留出约四分之一用于最后评估。训练集做四折交叉验证，`split.csv` 的 0 代表留出样本。每折都只在该折训练行上过滤低检出、零方差特征并估计中心和标准差。
2. 对 [glmnet](https://glmnet.stanford.edu/articles/glmnet.html) 的逻辑回归设 alpha=1，提高 lambda 通常让更多系数变为零。线性 [e1071 SVM](https://cran.r-project.org/web/packages/e1071/index.html) 的 cost 控制误分类惩罚。在 `cv.csv` 按平均平衡准确率选参。并列时取网格中先出现的值。
3. 用全部训练样本重拟合两种模型，仅一次查看 `held_out.csv`。平衡准确率是灵敏度和特异度的平均值。本例每组仅留出 8 个样本，0.125 的差异仅相当于两个样本。换独立数据前无法据此断言优劣。
4. `features.csv` 给出标准化尺度的 LASSO 系数和线性 SVM 权重绝对值。示例 LASSO 只有 3 个非零项，SVM 权重最高的 G370 在模拟真值中没有组别效应。相关特征可能互相替代。可在训练集内重复抽样检查入选频率，同时调查批次、中心或样本来源是否可预测标签。

## 6 · WGCNA 共表达模块

[06-network.R](06-network.R) 使用第二课的 VST 矩阵，要求至少 20 个样本。目标是找到一起变化的基因群。组别没有用来筛选入网基因。

```r
lesson("06-network")
read.csv(out("modules.csv"))
members <- read.csv(out("membership.csv"))
head(subset(members, module != "grey"))
```

1. 为了画网络，去掉估计的批次信号并保留组别。转置后每行一个样本，每列一个基因。[WGCNA](https://cran.r-project.org/web/packages/WGCNA/index.html) 先检查缺失和零方差。
2. 有符号网络将相关系数 r 转为 `((1+r)/2)^power`。读 `powers.csv` 和 `network.pdf`，同时看拟合度、斜率及平均连通性。教学固定 power=6，这次模拟在 6 的拟合 R² 约 0.008，不能据此声称无标度结构。练习可比较 4、6、8 时的模块稳定性。
3. 根据拓扑重叠聚类，设 `minModuleSize = 18`、`mergeCutHeight = 0.2`。灰色代表未分类。模块特征向量是表达的第一主成分。脚本再用组别和批次解释每个模块的特征向量，跨模块做 BH 校正。
4. `membership.csv` 的 kME 是基因与所属模块特征向量的相关。优先复核模块内绝对 kME 较大的成员。组间均值差本身就可能制造共表达，需在独立样本、组内或敏感性分析中检验。模块关联与预测权重都不能证明因果。

## 7 · 把集合分析接到 GO 和 KEGG

[07-human-annotation.R](07-human-annotation.R) 是可选扩展，依赖 [clusterProfiler](https://bioconductor.org/packages/3.20/bioc/html/clusterProfiler.html)、AnnotationDbi 和 org.Hs.eg.db。先运行 `Rscript --vanilla lab.R install 1 --optional`。以下第一段只从本机人类注释库随机抽取 4,000 个编号，指定其中 200 个为模拟命中，演练 GO Biological Process 过度代表分析。这里的标签与 P 值是人为构造的，不能得出生物学结论。

```r
options(openomics.bulk.input = NULL)
lesson("07-human-annotation")
practice <- go_practice()
head(practice[, c("ID", "Description", "GeneRatio", "BgRatio", "p.adjust")])
```

**换用有授权的人类数据**时，先按第 0–2 课用自己的数据生成 `custom/rna_de.csv`。不要把示例 G001 等标签当成人类基因。将 `from` 设为 ENSEMBL、SYMBOL 或 ENTREZID。Ensembl 仅去除末尾的数字版本，随后保留双向一对一映射。核查 `human_mapping.csv` 中未匹配与多义编号的比例和分布。

```r
options(openomics.bulk.input = "data/bulk")
lesson("07-human-annotation")
d <- readRDS(out("expression.rds"))$de
mapped <- map_human(d, from = "ENSEMBL")
bp <- human_ora(mapped, direction = "up", database = "GO", ont = "BP")
head(bp[order(bp$p.adjust), ])
# mf <- human_ora(mapped, direction = "up", database = "GO", ont = "MF")
# cc <- human_ora(mapped, direction = "down", database = "GO", ont = "CC")
```

输出名含本体和方向，例如 `GO_BP_up.csv`。练习时也可用 `go_practice(ont = "MF")`。分别运行多个本体或方向时，每张表的 BH 校正只覆盖本次运行。若合并报告，预先明确检验范围和相应校正策略。

- `GeneRatio` 反映在有效命中名单中的成员比例，`BgRatio` 是有效背景中的比例。数据库可注释范围会改变分母。阅读 `Count`、`geneID` 与 `p.adjust`，检查多个相似术语是否由同一小组基因驱动。要查分子功能或细胞组分，可将 `ont` 改为 MF 或 CC，分别记录检验范围。记录物种、注释包版本、运行日期及 [GO 引用与许可要求](https://geneontology.org/docs/go-citation-policy/)。
- **KEGG 可选联网步骤**。先查 [API 规则](https://www.kegg.jp/kegg/rest/) 和 [使用条款](https://www.kegg.jp/kegg/legal.html)。公开 REST 服务面向学术用户的学术用途，每秒最多 3 次请求。非学术用途和提供服务的情况需核实适用许可。只在具备相应权限并确认客户端符合请求频率限制后启用下行。此处仅核过 R 参数，未发出在线请求。保持原始映射、缓存和第三方结果在本地。

```r
# kegg <- human_ora(mapped, direction = "up", database = "KEGG", kegg_permitted = TRUE)
```

## 自测与排错

- **为什么 G029 可以下调但不进入 LASSO？** 差异分析逐个估计组别关联，预测模型同时使用许多特征。相关变量可以分担或替代预测信息。
- **把 `effect_cutoff` 改成 1.5 后，哪些文件会变？** 重跑第二、四课。`call` 和 ORA 可能改变，原始 Wald 排序应保持一致。GSEA 与 GSVA 不使用这个筛选阈值。
- **如何故意触发保护？** 查看 [checks.R](checks.R)，它生成临时的批次混杂、计数带小数和重复编号反例，验证脚本拒绝这些输入。
- **出现 `gsvaParam` 找不到**，检查 `packageVersion("GSVA")`，请用支持参数对象的版本。WGCNA 的 `%dopar% sequentially` 提示表示以串行运行。若 `cor` 报多余参数，在新 R 会话中完整运行第六课，让 WGCNA 加载自身的相关函数。
- 汇报时用 `citation("DESeq2")` 等查看各软件的引用建议。积累分析记录时保留输入版本、过滤规则、模型设计、参数、所有结果表与会话信息。真实个体数据及输出不应提交到公共仓库。
