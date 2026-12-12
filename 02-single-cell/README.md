# 02 · 单细胞转录组，从条形码到供者

[English](README.en.md) · [返回首页](../README.md) · [下一章，空间转录组](../03-spatial/README.md)

第一次接触单细胞？从[单细胞方法入门](method-guide.md)开始。每一步都有生活类比、计算原理和看结果时容易踩的坑。

[三篇 2026 年第四季度论文复算](papers/README.md) · 用作者公开数据重算聚类稳定性、ROC 曲线下面积和细胞注释表现。

[图谱完整性实操](papers/miihkinen.md) · 聚类一致性很高，为什么仍会漏掉稀有簇？

[进阶实验 · 同样测 1,200 个细胞，8 位与 40 位供者有何区别？](advanced.md) 只需基础 R，即可复现伪重复造成的假阳性。

已有每位供者一个 10X 文库？直接打开[自己的数据，从读取到差异分析](CUSTOM.md)。下面的模拟课无需准备数据。

**同一类细胞在两组供者中有哪些表达差异？** 先按细胞做质控、分群和注释，再把同一供者的同类细胞合在一起比较。这里从基因 × 细胞的 UMI 计数矩阵开始。UMI 是用来辨别独立分子的一段标签。若手里只有 FASTQ，需要先按平台、化学版本、物种和参考基因组生成计数矩阵。

## 第一次运行

在仓库根目录打开 R。第一条安装命令需要联网。已有[依赖包](packages.csv)可跳过安装。执行示例会覆盖 `results/02-single-cell/` 下的同名教学文件。

```r
source("lab.R")
lab("install", 2)
lab("run", 2)
```

终端中也可以运行 `Rscript --vanilla 02-single-cell/run.R`。想一行行检查对象时，在新 R 会话中按顺序运行下面四段，每个脚本都要用到前面的对象。

```r
source("02-single-cell/01-input.R", encoding = "UTF-8")
dim(raw)
with(unique(meta[c("donor", "capture", "condition")]), table(capture, condition))
source("02-single-cell/02-qc.R", encoding = "UTF-8")
print(limits)
table(qc$doublet_class, read.csv(file.path(out, "answer-key.csv"))$mixed)
source("02-single-cell/03-map.R", encoding = "UTF-8")
print(votes)
with(info, table(seurat_clusters, condition))
source("02-single-cell/04-pseudobulk.R", encoding = "UTF-8")
head(de, 10)
```

## 1 · 读表与核对实验设计

[输入脚本](01-input.R)生成 800 行虚构基因、1,200 列条形码和 8 位模拟供者。每人 150 个条形码，每组 4 人。C1、C2 是两个混样捕获通道，每个通道都有 2 位 case 和 2 位 control。`counts.rds` 保留稀疏矩阵，`cells.csv` 每行一个细胞。列 `cell` 唯一，`donor` 标识独立供者，`condition` 表示组别，`capture` 指一起捕获的细胞。

表格写出时特意打乱了行序。`setequal` 检查条形码集合，`match` 恢复顺序，`identical` 做最后确认。缺行、重复或非整数计数都会报错。打开 `answer-key.csv` 只用于最后验证，不能用它给未知样本做注释。

## 2 · 先看分布，再决定过滤标准

打开 [质控脚本](02-qc.R) 和 `qc.pdf` 对照。每行对应一个通道，红线是 `thresholds.csv` 里的阈值。检查红线是否切入主峰，以及某一组是否被过度过滤。

| 指标 | 这里怎样处理 | 换数据先看什么 |
|---|---|---|
| `umi`、`detected` | 总分子数和非零基因数经 `log1p` 后，取中位数减 3 个 MAD，再转回原尺度 | 低值是否来自真实小细胞，分布是否多峰 |
| `mt` | 线粒体百分比超过通道中位数加 4 个 MAD 时标记 | 基因 ID 和物种前缀是否匹配，细胞核与整细胞应分别判断 |
| `tracer` | 模拟污染标记 `Soup` 合计超过 5% 时标记 | 该阈值及标记只存在于模拟器。真实样本应检查空液滴背景、跨群异常表达和去污染前后结果 |
| `doublet_class` | 通过前述过滤后，scDblFinder 按捕获通道用加权邻域分数标记混合液滴 | `dbr = 0.04` 是人为设定的混合率。按实际装载信息校准，检查高 UMI 和互斥标志物共表达 |

MAD 衡量相对中位数的离散程度。`qc.csv` 保留每个过滤理由，同一条形码可能命中多条，不能把 `qc-by-donor.csv` 各剔除列直接相加。本机测试中，1,041 个条形码通过。80 个被叫为双细胞，其中 48 个确实是模拟混合，32 个是误判。`not_tested` 指初筛未过。这个对照说明应对阈值做敏感性分析。

## 3 · 从降维到可解释标签

[构图脚本](03-map.R) 把每个细胞的计数按总量缩放到一万，再做自然对数 `log1p`。在每个通道挑选 180 个高变基因后取并集，去掉质控标记并标准化。`pca.csv` 给出各主成分标准差。尝试把 `pcs` 从 `1:10` 改为 `1:6`，检查主结论是否稳定。

以主成分构建近邻图，`k.param = 20` 控制邻域，`resolution = 0.3` 控制分群粒度。`map.pdf` 在同一套 UMAP 坐标上分别展示簇、标签、通道和条件。先看通道是否在同一类型中混合。若技术批次主导结构，可在保留未整合基线的前提下试用下方 Seurat 整合教程，检查是否误删已知组别差异。完全混杂时无法仅靠整合区分组别与批次。

`markers.csv` 给出簇内外平均对数表达之差与检出比例，供描述使用。`labels.csv` 将每簇三个模拟标记面板的平均分比较，前两名差值小于 0.5 就保留 `unknown`。差值没有概率含义。本次 4 个簇对应 3 个标签，两个 A 簇按条件分开。看到两个岛不能直接命名两个新类型。结合多组正负标记、供者分布和匹配组织的独立参考复核。

## 4 · 用供者做差异分析

[差异脚本](04-pseudobulk.R) 选 `target = "A"`，按供者加总这一类细胞的原始 UMI。打开 `design.csv` 数一数，独立观测有 8 个。某供者少于 15 个目标细胞时，本例停下来复核。细胞缺失不能补成全零样本。`composition.csv` 另列类型数量，类型比例变化需要另做供者级组成分析。

`pseudobulk.csv` 输入 edgeR。先按设计过滤低表达，再用 TMM 校正文库组成，估计离散度并做准似然 F 检验。设计 `~ capture + condition` 在控制通道后比较 case 对 control。`case-vs-control.csv` 中 `logFC` 为以 2 为底的倍数对数，正值表示 case 较高，`FDR` 为在本次受检基因内做 BH 校正的结果。`donors.pdf` 可逐人检查 `Shift1` 是否由单个异常值推动。实测前八位都是人为植入的 `Shift` 基因，`Shift1` 的 `logFC` 约 3.65。数值和分群可能随软件版本变化。

## 5 · 换成自己的 10X 文件

[可选读取器](import-10x.R)用于每个捕获通道只含一位供者的场景。把以下结构的表存到本地 `data/samples.csv`。每条路径指向包含矩阵、特征表和条形码表的目录。示例两行仅用于演示读取。

```csv
capture,donor,condition,path
C1,D01,control,data/library1/filtered_feature_bc_matrix
C2,D02,case,data/library2/filtered_feature_bc_matrix
```

```r
source("02-single-cell/import-10x.R", encoding = "UTF-8")
z <- read_captures("data/samples.csv")
dim(z$raw)
head(z$meta)
```

在本地副本中用 `z$raw`、`z$meta` 替换模拟输入并另设输出目录。按真实标识重新定义线粒体集合和标记面板，移除模拟 `tracer` 相关逻辑并单独评估环境 RNA，修改 `Shift1` 绘图基因。混样数据先按条形码合并拆样结果。一个通道一位供者时，通道和供者重合，不能照抄 `~ capture + condition`。若两组有足够独立重复且无其他混杂，可考虑 `~ condition`。重复测量要按供者和条件分别汇总，配对设计可考虑 `~ donor + condition` 并验证满秩。不要把原始数据或可识别信息提交到 GitHub。

**练习** 把目标改为 B 并在单独目录重跑差异步骤。若 `Shift1` 被低表达过滤，换成保留的基因再画图。预期八个 Shift 不再一起上调，因为植入信号仅限 A。分析多个细胞类型时预先定义多重检验范围。

## 软件与方法原文

[Seurat · Read10X](https://satijalab.org/seurat/reference/read10x) · [Clustering](https://satijalab.org/seurat/articles/pbmc3k_tutorial.html) · [Integration](https://satijalab.org/seurat/articles/integration.html) · [Differential expression](https://satijalab.org/seurat/articles/de_vignette.html) · [scDblFinder](https://bioconductor.org/packages/release/bioc/vignettes/scDblFinder/inst/doc/scDblFinder.html) · [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
