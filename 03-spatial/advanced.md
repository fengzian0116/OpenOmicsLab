# 进阶实验 · 24 张切片如何比较两组供者？

[English](advanced.en.md) · [基础课](README.md) · [导入自己的 Visium](visium.md) · [完整脚本](advanced.R)

两张切片可以有相同的平均表达，一张呈现连续梯度，另一张像散点。**怎样比较两组供者的空间聚集程度？** 我们先为每张切片算一个全局 Moran’s I，再把同一人的切片合并，最后才比较两组。

## 1 · 运行并核对三个层级

从仓库根目录打开 R，复制下面一段。无需先跑基础课或安装额外包。也可从终端执行 `Rscript --vanilla 03-spatial/advanced.R`。重复运行会替换同名教学文件。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
source("03-spatial/advanced.R", encoding = "UTF-8")
path <- "results/advanced/03-spatial"
read_result <- function(name) read.csv(file.path(path, name))
spots <- read_result("spots.csv")
sections <- read_result("sections.csv")
donors <- read_result("donors.csv")
c(nrow(spots), nrow(sections), nrow(donors))
with(sections, table(donor, group))
```

默认得到 2,400 个点位、24 张切片、12 位独立供者。每组 6 人，每人两张 10 × 10 方格切片。两张切片共享同一人的梯度强度，另有切片间扰动和点位噪声。每个点的 `score` 是模拟连续表达得分。横坐标先中心化，增强左右梯度时不会改变整张片的期望均值。

打开 `sections.pdf`。上排使用相同色标，展示两组各自第一位供者的第一张切片。红色是高分，蓝色是低分。下排左图空心点为各张切片，实心点为每人的平均值。注意 D08 与同组其他人的差异。两张示意图无法代替全部供者。

## 2 · 每张片单独建图

`primary` 只连上下左右，`diagonal` 另加四个对角方向。所有边权重为 1，两个方向分别计数。一个 10 × 10 方格包含 90 对水平邻居和 90 对垂直邻居，所以应有 360 条有向边。八邻接再多 324 条。不同切片复用相同的坐标原点，拼在一起建图会虚构邻接关系。

```r
unique(sections[c("n", "edges4", "edges8")])
subset(sections, donor == "D08")
mean(sections$primary[sections$donor == "D08"])
subset(donors, donor == "D08")
```

D08 的平均 I 约为 0.241。Moran’s I 用邻接点的中心化得分乘积衡量空间自相关。给整张片加相同常数或乘正数，I 保持不变，脚本自动检查这一点。均匀抬高所有基因得分不会让地图更有空间结构。反过来，梯度方向翻转也可能保留同样的 I，因此这个统计量不能定位高分区或确定变化方向。

## 3 · 在供者层面穷举分组

以 case 组的供者平均 I 减去 control 组的供者平均 I。若标签在供者之间可交换，可将 12 人中的任意 6 人分到 case，隶属同一人的两张片始终一起移动。用下面几行独立复核主检验。

```r
y <- donors$primary
g <- which(donors$group == "case")
contrast <- function(i) mean(y[i]) - mean(y[-i])
observed <- contrast(g)
all_differences <- combn(length(y), length(g), FUN = contrast)
c(effect = observed, allocations = length(all_differences),
  p = mean(abs(all_differences) >= abs(observed) - 1e-12))
read_result("tests.csv")
```

共 `choose(12, 6) = 924` 种分法，已包括真实分组。双侧比较用绝对值。减去 `1e-12` 只是为了避免舍入把数学上相同的结果排除。默认种子下有 42 种分法至少同样极端，双侧 P 值为 `42 / 924 ≈ 0.0455`。这里穷举全部分法，基础课则随机抽取置换，两者的计数方法有所区别。

| `tests.csv` 行 | case 减 control | 用途 |
|---|---:|---|
| `primary` | +0.189 | 预先指定的四邻接 I 对比 |
| `diagonal` | +0.186 | 改变图定义后，方向和大小是否接近 |
| `shuffled` | −0.007 | 每片内打乱得分一次，破坏位置对应的负对照 |
| `average` | −0.063 | 比较的是得分均值，单位和前三行不同 |

只把第一行作为主检验。另三行用于诊断。一次打乱不能估计误报率。若要同时检验多个基因、邻域或区域，应提前规定多重检验范围。切勿按最小 P 值挑图。

## 4 · 检查结论是否依赖某一位供者

```r
leave <- read_result("leave-one-out.csv")
range(leave$case_minus_control)
leave[which.max(abs(leave$change)), ]
read_result("rejected-inputs.csv")
```

每次拿掉一位供者的全部切片，重新计算效应。范围约 +0.159 至 +0.236，去掉 D08 时变化最大。这是敏感性检查，没有提供删除 D08 的理由。`rejected-inputs.csv` 记录了跨片建图、片内坐标重复、常量特征和重复供者进入检验时的预期报错。

**动手实验** 将 `sections_each` 从 2 改为 4。切片变成 48 张，供者仍为 12 人，分组仍有 924 种。再试 `per_group = 3L`，两组总共只有 20 种分法，互补分组总是成对出现，所以最小双侧 P 值为 0.10。增加同一人的切片无法突破这个分辨率。

**实际边界** 真实切片的分辨率、方向、组织区、缺口及边界处理必须可比。若病例和对照来自不同批次，标签未必可交换。配对设计需在配对内部处理标签，批次与组别完全重合时无法凭置换消除混杂。方格代码不可直接用于经典 Visium 六邻接阵列。

## GitHub 延伸阅读

- [OSTA 教材仓库](https://github.com/lmweber/OSTA) 的[空间统计章节](https://bioconductor.org/books/release/OSTA/pages/ind-spatial-statistics.html)展示权重矩阵和空间自相关的选择。
- [Satija Lab · 空间数据教程](https://github.com/satijalab/seurat/blob/2fee3a4edca6406110483bf0cbb8acc193b32584/vignettes/spatial_vignette.Rmd) 讨论多切片对象和空间特征可视化。
- [Harvard Chan Bioinformatics Core · 空间转录组课程](https://github.com/hbctraining/Intro-to-spatial-transcriptomics) 可用于继续学习平台质控及空间变异特征。

本课的方格模拟、穷举检验和图表由本仓库脚本独立生成。
