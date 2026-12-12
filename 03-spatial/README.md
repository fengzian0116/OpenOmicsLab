# 03 · 空间转录组，从坐标到组织结构

[English](README.en.md) · [返回首页](../README.md) · [上一章，单细胞](../02-single-cell/README.md)

[方法详解 · 从城市地图理解空间统计](method-guide.md) · [三篇空间论文复算](papers/README.md)

[进阶实验 · 24 张切片如何比较两组供者？](advanced.md) 用基础 R 比较邻接图，按供者做精确置换检验。

**相邻点位的表达是否更相似？一个点位可能混合哪些来源？** 在一张人工切片上，把分子计数、位置和参考谱连接起来。一个 spot 是一次空间采样，可能含多个细胞。全章只有一张切片，可以描述这张切片的结构，无法推断人群中的组间差异。

## 运行与预期结果

从仓库根目录启动 R。若已安装[所需依赖](packages.csv)，跳过安装步骤。只有安装时需要网络。重复运行会覆盖 `results/03-spatial/` 下同名教学文件。

```r
source("lab.R")
lab("install", 3)
lab("run", 3)
```

或者在终端运行 `Rscript --vanilla 03-spatial/run.R`。打开 `maps.pdf`，左上应出现一片椭圆形高计数区，右上标示组织外和低质量点，左下是模拟基因 Band1 的表达，右下是三个表达簇。想查看每步的中间对象，在新 R 会话中依次执行以下各节命令。

## 1 · 先检查点位是否对齐

```r
source("03-spatial/01-coordinates.R", encoding = "UTF-8")
dim(spe)
head(SpatialExperiment::spatialCoords(spe))
with(loc, table(in_tissue, pass))
```

[生成和读取脚本](01-coordinates.R) 构造 20 × 16 的方格，模拟 180 个基因。`counts.csv` 首列是基因，其余列为点位原始计数。`positions.csv` 包含 `barcode`、`x`、`y`、`in_tissue`。`x` 向右增大，`y` 向下增大，单位为网格间距。这里的坐标不带微米单位。

坐标表故意打乱。先排查重复、缺失和非整数计数，再按条形码匹配，最后用 SpatialExperiment 把原始计数、点位表和坐标封装进 `section.rds`。如果把表达矩阵转置、把横纵轴调换或误用低分辨率坐标，图形可能仍很平滑。实际分析先用切片边界和至少两个已知地标检查方向、尺度与偏移。

模拟背景计数约 40，组织内部通常上千，另有 3 个低深度点。查看 `qc.csv`，示例要求处于组织内、总计数至少 300 且检出基因至少 80 个。320 个点位最后保留 245 个。真实切片应比较每张片和各组织区域的分布，核查低信号是否来自组织结构、切片缺损或背景，避免误删天然低密度区域。

## 2 · 只用表达分群，再放回空间

```r
source("03-spatial/02-domains.R", encoding = "UTF-8")
table(s$domain)
head(read.csv(file.path(out, "domain-markers.csv")))
```

[分群脚本](02-domains.R) 在各点位内按总量缩放到一万，再取 `log1p`。选方差最大的 80 个基因，中心化后做 PCA，将前 5 个主成分输入 k-means。`centers = 3` 是模拟中预先给定的教学选择，`nstart = 30` 让算法尝试多个起点。`domains.csv` 的簇号是无序标签，`domain-markers.csv` 记录簇内外平均对数表达差。

分群没有使用坐标，因此可以在地图上检查表达簇是否连片。不能凭颜色直接标注解剖区。先看标志物和原始计数是否支持，再对照组织图像。聚类后按同一批数据挑出的标志物只能做探索性描述。

## 3 · 用 Moran’s I 衡量相邻点的相似程度

```r
source("03-spatial/03-moran.R", encoding = "UTF-8")
nrow(edges)
print(spatial)
```

[检验脚本](03-moran.R) 只连接上下左右相距一格的保留点，不跨越孔洞。`neighbors.csv` 有 898 条有向边，每对邻居记录两次，权重都是 1。中心化后的表达值记为 `z`，点数为 `n`，边数为 `E`。

```text
I = (n / E) × sum_edges(z_i × z_j) / sum_spots(z_i²)
```

邻居同高或同低时乘积为正。固定坐标和图，把某个基因的表达在同一张片的保留点中打乱 999 次。单侧 `p_positive` 为大于等于观测值的次数加 1，再除以 1,000。最小可报告值是 0.001。`BH` 校正预先选好的 8 个基因。本机 `moran.csv` 中 Band1 的 I 约 0.766，校正值约 0.0027，Base1 的 I 约 −0.040。后者缺少正相关证据。

该零假设要求点位之间允许交换。若测序深度、技术批次或组织区室本身形成梯度，显著性也可能来自这些因素。多张切片分别建图，禁止跨切片连边或无条件混洗。研究问题若要求控制区室，应预先设计合适的分层置换或空间模型，并说明变更后的零假设。

## 4 · 把连续混合与离散分群放在一起看

```r
source("03-spatial/04-mixtures.R", encoding = "UTF-8")
head(proportions)
colMeans(err)
```

[混合脚本](04-mixtures.R) 使用 `reference.csv` 中 A、B、C 三个已知来源的基因比例。先按基因名对齐，检查各列和为 1、无负值且满秩。将每个点位原始计数转换为比例，在线性尺度用非负最小二乘拟合，再将系数归一化到和为 1。它与直接加入和为 1 的约束拟合可能得到不同结果。

把 `mixtures.pdf` 和 `maps.pdf` 并排看，簇边界附近常有两个来源同时贡献。`rna-fractions.csv` 为估计的 RNA 份额。不同细胞的 RNA 总量可能不同，不能直接换算成细胞数量。`accuracy.csv` 的平均绝对误差约 0.014–0.016。生成和拟合用了同一参考谱，属于理想演示。真实项目要评估独立参考、缺失类型、平台偏差和共线性，不能预期同等精度。

## 5 · 导入自己的经典 Visium 文件

**[从真实格式输入直接完成质控、分区、绘图和六邻接 Moran 检验](visium.md)**。可先运行内置小型格式测试，再只改输入路径和参数。

[可选读取器](import-visium.R) 需要 Seurat。准备一个本地 `outs/`，其中包含 `filtered_feature_bc_matrix/` 和有表头的 `spatial/tissue_positions.csv`。脚本保留稀疏计数，按条形码从可能更长的坐标表中取出对应行。

```r
source("lab.R")
lab("install", 3, optional = TRUE)
source("03-spatial/import-visium.R", encoding = "UTF-8")
v <- read_visium_section("data/section1/outs", "section1")
xy <- SpatialExperiment::spatialCoords(v)
plot(xy[, 1], xy[, 2], asp = 1, ylim = rev(range(xy[, 2])), pch = 16, cex = 0.3,
     xlab = "x (full-resolution pixels)", ylab = "y (full-resolution pixels)")
```

全分辨率像素列对应 x，行对应 y。叠加缩放图像时，应用这张图像对应的缩放因子。经典 Visium 六邻接阵列与本例方格不同，需按阵列行列构图并绘制邻边复核。不可把像素值直接交给 `grid_edges()`。旧版无表头文件、HD 分箱和细胞分割结果需另选适配器。大型矩阵应保留稀疏表示并限制进入 PCA 的特征数量，避免全矩阵转为普通矩阵。

**练习与排错** 将 `centers` 改为 4，重新运行第 2 至 4 节。簇可能拆开，Moran’s I 应保持一致，因为其输入只依赖表达和坐标。`Constant feature` 表示该基因无变异，无法计算统计量。邻接图检查若失败，先排查坐标单位、缺口及孤立点，记录如何处理后再检验。

## 软件与方法原文

[SpatialExperiment](https://bioconductor.org/packages/release/bioc/html/SpatialExperiment.html) · [Space Ranger spatial outputs](https://www.10xgenomics.com/support/software/space-ranger/latest/analysis/outputs/spatial-outputs) · [Seurat spatial tutorial](https://satijalab.org/seurat/articles/spatial_vignette.html) · [Moran permutation test in spdep](https://r-spatial.github.io/spdep/reference/moran.mc.html)
