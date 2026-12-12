# 用自己的 10X 计数做单细胞分析

[English](CUSTOM.en.md) · [回到模拟课](README.md)

[分析函数](analyze.R)适用于人类整细胞、每个独立供者一个捕获通道、一个文库的常规 10X RNA 计数。分群和画图可以单独做。差异分析只接受两组独立非配对样本，无额外批次或其他混杂，且有经复核的细胞标签。混样、重复测量、不同批次不平衡、单核或空间数据需要另行调整设计。

## 一 · 准备清单

在项目根目录创建本地 `data/samples.csv`。以下四行仅示范最低重复数。每组两人通常难以稳定估计变异，正式分析按效应和变异做样本量规划。使用去标识化编号。每个目录包含 10X 的矩阵、条形码和特征表，各库基因及顺序一致。选用已做细胞识别且保留原始 UMI 的 filtered 矩阵，检查背景 RNA 后再使用。

```csv
capture,donor,condition,path
L1,D01,control,data/D01/filtered_feature_bc_matrix
L2,D02,control,data/D02/filtered_feature_bc_matrix
L3,D03,case,data/D03/filtered_feature_bc_matrix
L4,D04,case,data/D04/filtered_feature_bc_matrix
```

## 二 · 初筛，再决定阈值

在仓库根目录的 R 会话里运行。安装过依赖可跳过安装。再次执行时使用新的结果目录。

```r
source("lab.R")
lab("install", 2)
source("02-single-cell/analyze.R", encoding = "UTF-8")
sheet <- "data/samples.csv"
map_captures(sheet, "results/02-screen", qc_only = TRUE)
```

查看 `results/02-screen/screen.pdf`，每页一个文库。对照 `screen.csv` 中的检测基因数、UMI 总数和线粒体百分比。下方仅为示例阈值。`mt_pattern` 默认匹配以 `MT-` 开头的符号，找不到需复核特征表。该脚本不估算或移除环境 RNA。请另外核查空液滴表达和跨群污染。

## 三 · 获取图、标志物和待注释细胞

```r
out <- "results/02-custom"
map_captures(sheet, out, min_umi = 500, min_genes = 200, max_mt = 15,
             mt_pattern = "^MT-", dbr = NULL, pcs = 15, resolution = 0.4)
q <- read.csv(file.path(out, "qc.csv"))
with(q, table(capture, doublet_class))
head(read.csv(file.path(out, "markers.csv")))
```

`dbr = NULL` 使用 scDblFinder 的估计。已知可信预期双细胞比例时可输入小数。`dbr_sd` 保持默认，测试中的固定比例只适合已知模拟数据。任一通道初筛少于 100 个细胞时，本教学入口停下，避免在极小文库上自动判断双细胞。该门槛并不能保证结果可靠。若整库被剔除，检查加载量、起始细胞数、环境污染与 QC 分布，勿强行保留。

查看 `umap.pdf` 的簇、供者、组别三页与 `embedding.csv`，核查技术来源。调整 `pcs` 与 `resolution` 检查稳定性。`markers.csv` 每簇最多 30 个基因，按平均对数表达差排序。结合独立参考和已知标志物复核身份，保留不确定标签。`cells.rds` 保留通过质控的原始计数与 Seurat 对象。

## 四 · 仅在有独立标签时比较供者

把 `labels-template.csv` 复制到 `data/reviewed.csv`，保持 `cell` 不变，逐个条形码填写 `label`。可按条形码合并独立参考注释。条形码含捕获通道前缀，例如 `L1:AAAC-1`。不确定时写 `unknown`。不要用组别或待检验基因的高低定义目标类。将 `ClassA` 替换成你实际使用的标签。

```r
de <- compare_donors(out, "data/reviewed.csv", target = "ClassA",
                     reference = "control", test = "case", min_cells = 20)
head(de)
```

每位供者都要有足够多的目标细胞，默认至少 20 个。`contrast/design.csv` 列出供者和细胞数，`counts.csv` 为按供者加总的原始 UMI，`de.csv` 给出 edgeR 准似然结果。正 `logFC` 表示 test 高于 reference，`FDR` 仅涵盖本次受检基因。复核单个供者的影响。额外比较请设置新的 `destination` 并事先定义多重检验范围。隐私输入和结果留在受保护的本地目录。

[集成测试](check-import.R)用 8 个自建模拟文库验证全流程以及空标签拦截。运行测试会重新生成模拟课输入文件。

```r
source("02-single-cell/check-import.R", encoding = "UTF-8")
```
