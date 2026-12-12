# 经典 Visium · 从一个 outs 文件夹到空间图

[English](visium.en.md) · [返回第三章](README.md) · [运行函数](visium.R) · [模拟输入](test-visium.R)

## 1 · 先验证本机

在仓库根目录完成第三章的依赖安装。在 R 控制台运行下列代码。此扩展还需要 Seurat，稀疏矩阵计算使用随依赖安装的 Matrix。

```r
if (!requireNamespace("Seurat", quietly = TRUE)) install.packages("Seurat")
source("03-spatial/test-visium.R", encoding = "UTF-8")
```

脚本在 `results/03-visium/` 下新建小型模拟输入和带 `-demo` 后缀的结果目录。参考运行读入 119 个条形码，排除 1 个零计数点和 1 个组织外点，117 个点进入模型。Signal1 的 Moran’s I 约为 .736，199 次置换得到单侧 P = .005，另一项故意缺失。自动检查还覆盖坐标乱序、坐标表多一行、阵列奇偶性错误与孤立点。这里验证的是文件格式和分析程序，没有使用患者数据。

## 2 · 改成自己的切片

每次只处理一张经典 Visium 切片。`outs/filtered_feature_bc_matrix/` 下需要 `matrix.mtx.gz`、`features.tsv.gz` 和 `barcodes.tsv.gz`。`outs/spatial/tissue_positions.csv` 必须带表头。参见 [10x 坐标规范](https://www.10xgenomics.com/support/software/space-ranger/2.1/analysis/spatial-outputs)。此入口不处理 HD、无表头旧文件、单独的 H5 或图像叠加。

```r
source("03-spatial/visium.R", encoding = "UTF-8")
res <- run_visium(outs = "data/section1/outs", section = "section1",
                  min_umi = 300, min_genes = 80, n_features = 300,
                  n_pc = 8, k = 4, genes = NULL, permutations = 999)
head(res$spots)
res$moran
```

换成你的 `outs` 路径和唯一的 `section` 名称。名称只用英文、数字、下划线或短横线。每次调参都用新名称，避免覆盖旧结果。即使流程在质控后退出，仍可能留下 `qc.csv`。输出在 `results/03-visium/<section>/`。

## 3 · 根据输出调参数

1. 打开 `qc.csv` 和 `maps.pdf`。读入器按表达矩阵条形码对应坐标。第一张图展示总量，第二张展示是否在组织中且达到两个阈值。`min_umi` 是总计数下限，`min_genes` 是非零基因数下限。示例值需要根据测序深度和组织形态调整，检查是否系统性删掉某类组织。这里只能检查过滤矩阵中仍存在的点。
2. 查看 `pca-genes.csv`。按点归一化至一万并取自然对数 log1p，按方差取最多 `n_features` 个基因。仅此子矩阵转为普通矩阵。`n_pc` 指保留的主成分数，至少 2 个。`k` 是表达聚类数，允许 2–12。第三张图用原图像素坐标显示聚类，y 轴向下。试改 k 后比较分区边界，图中没有使用坐标训练，分区也不能直接解释为细胞类型。
3. 看第四张图与 `neighbors.csv`。同一阵列行的左右列差为 2，相邻行的列差为 1。仅连接实际保留的点，每条边记录两个方向，每点最多 6 个邻居。用像素图确认没有跨越空洞的长边。`domains.csv` 保存主成分、分区、邻居数量和是否参与 Moran 检验。`filtered.rds` 保留原计数与归一化矩阵。
4. `genes = NULL` 自动展示最高方差基因，仅用于探索。正式分析前指定小型面板，如 `genes = c("Signal1", "Signal2")` 用于格式测试。真实名称可从 `rownames(readRDS(file.path(res$directory, "filtered.rds")))` 查询。`moran.csv` 对缺失、常量基因或最大连通区域少于 10 个点标注原因。`settings.csv` 与 `session.txt` 保存参数和环境。

**统计边界**。只在最大连通区域计算基于二元对称权重的全局 Moran’s I。固定邻接图，打乱点位表达，检验正空间相关，按 (1 + 不小于观测值的次数)/(1 + 置换次数) 计算 P。`permutations` 支持 99–99,999，默认最小可达 .001。BH 按指定面板总数调整。若深度、组织构成或技术梯度使点位不可交换，置换 P 的解释受限。最大区域可能遗漏其他组织岛，查看 `in_moran`。单张切片不能支持供体间比较。
