# 进阶实验 · 1,200 个细胞能算 1,200 次重复吗？

[English](advanced.en.md) · [单细胞基础课](README.md) · [本地 10X 分析](CUSTOM.md) · [完整脚本](advanced.R)

想比较两组人同一类细胞的平均得分。方案 A 招募 8 人，每人测 150 个细胞。方案 B 招募 40 人，每人测 30 个细胞。两组始终各占一半。**如果两组人本来没有差异，哪种分析会经常误报？** 先写下你的预测。

## 一步运行

在仓库根目录启动 R，复制下面一段。只用 R 自带功能，无需先装 Seurat 或运行基础课。脚本会替换结果目录下的同名教学文件。

```r
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(Sys.setlocale("LC_CTYPE", "English_United States.utf8"))
}
source("02-single-cell/advanced.R", encoding = "UTF-8")
path <- "results/advanced/02-single-cell"
read_result <- function(name) read.csv(file.path(path, name))
read_result("worked-test.csv")
read_result("rates.csv")
```

终端也可直接执行 `Rscript --vanilla 02-single-cell/advanced.R`。先打开结果目录下的 `replication.pdf`。左侧一个浅色点代表一枚细胞，菱形代表一位供者的平均值。右图橙色虚线标示零效应下的目标误报率 5%。

## 1 · 亲手复核第一场实验

`cells.csv` 中每一行都有一个虚构的连续得分。模型把组别效应、同一位供者共享的偏移和每个细胞独立的噪声相加。第一场实验把组别效应设为零。供者之间依然不同，这就是在单细胞数据里需要处理的相关性。

```r
x <- read_result("cells.csv")
with(x, table(donor, group))
a <- aggregate(score ~ donor + group, data = x, FUN = mean)
print(a)
with(a, t.test(score[group == "case"], score[group == "control"], var.equal = TRUE))
```

检查 `donors.csv` 是否得到相同的 8 个均值。`worked-test.csv` 的两行都估计 case 减 control 约为 −0.069。每人提供相同数量的细胞，所以两种加权方式恰好一致。逐细胞计算标准误只有 0.066，自由度 1,198。按供者计算为 0.502，自由度 6。本次两种方法都未达到显著，单看这一场无法衡量一种方法有多常犯错。

把同一个人身上的相关测量当成独立重复就是**伪重复**。这里为教学使用等方差双侧 t 检验，模拟器确实给两组设置了相等方差。若每人贡献的细胞数不同，逐细胞分析还会给细胞多的人更大权重，连估计的平均差都可能改变。

## 2 · 看完 5,000 场实验再判断

每种情景重新生成 1,000 批独立供者及其细胞，同一场实验分别用两种方法计算 P 值。`rejection_rate` 是 P 值小于 0.05 的实验比例。下表为默认种子在 R 4.4.1 上的实测。

| 情景 | 每组供者数 | 每人细胞数 | 逐细胞误当独立 | 按供者 |
|---|---:|---:|---:|---:|
| 无组差、无共享偏移 | 4 | 150 | 4.6% | 4.7% |
| 无组差、有共享偏移 | 4 | 150 | 75.2% | 5.6% |
| 无组差、有共享偏移 | 20 | 30 | 54.2% | 5.8% |
| 组差 0.60、有共享偏移 | 4 | 150 | 90.7% | 17.4% |
| 组差 0.60、有共享偏移 | 20 | 30 | 98.6% | 77.2% |

前三行的拒绝率估计单次检验的第一类错误概率。第一行是负对照，关闭共享偏移，两种方法都接近 5%。第二行加入供者差异，逐细胞的方法频繁把供者间波动判为组间差异。最后两行有真实信号，按供者分析的检出率从 17.4% 升至 77.2%。逐细胞方法在无效应时就大量误报，不能凭高检出率推荐它。

`MCSE` 是重复模拟造成的标准误，约为 `sqrt(p * (1 - p) / B)`。第二行供者检验的 5.6% 对应约 0.73 个百分点的模拟标准误。这里的百分比只适用于本模型，不能直接当作任何真实项目的功效或多基因 FDR。

## 3 · 为什么测更多细胞不能消除供者差异？

设同一供者内的相关系数为 `ICC`，每位供者测 `m` 个细胞。在这个均衡随机截距模型下，有以下关系。

```r
tau <- 0.65
sigma <- 1
m <- c(30, 150, 1500)
ICC <- tau^2 / (tau^2 + sigma^2)
data.frame(m, donor_mean_variance = tau^2 + sigma^2 / m,
           design_effect = 1 + (m - 1) * ICC)
```

`donor_mean_variance` 中只有细胞噪声随 `m` 减少。`design_effect` 是组均值的真实方差与假设所有细胞独立且边际方差相同时的理论方差之比。默认 ICC 约 0.297，每人 150 个细胞时设计效应约 45.3。它描述方差，不能直接乘到 P 值上。

**动手改参数** 在脚本顶部把 `n_per_arm` 改成 `c(6L, 12L)`，总数保持 1,200。每人分别有 100、50 个细胞。增加 `B` 到 4,000 时，相同拒绝概率下 MCSE 约减半。先把前一次的 `rates.csv` 留作比较。不要把这道题当成招募建议，稀有群体能否采够细胞、各人建库成本和质控失败率都没有模拟。

## 4 · 回到真实分析

`rejected-inputs.csv` 记录三种预期失败。重复细胞编号需要检查表连接。供者跨组出现可能意味着配对设计，要按供者和条件分别汇总并显式建模配对。每组一人无法估计人群组内变异。增加同一人的细胞数不能补足生物学重复。

本例只演示一个连续得分。回到 [UMI 差异分析](04-pseudobulk.R) 时，同一细胞类型内对每位供者的原始计数求和，用适合计数的模型处理文库量、离散度和协变量。多个细胞类型、多个基因要重新定义多重检验范围。

## GitHub 延伸阅读

- [Satija Lab · Seurat 差异表达教程](https://github.com/satijalab/seurat/blob/main/vignettes/de_vignette.Rmd) 对照单细胞与按样本聚合的推断，重点看检验对象如何变化。
- [Harvard Chan Bioinformatics Core · Pseudobulk 教程](https://github.com/hbctraining/Pseudobulk-for-scRNAseq/blob/18c06cfef4a91c870e1cf39aedf8e3d082e4f937/lessons/03_pseudobulk_DESeq2.md) 演示如何核对供者、条件、细胞类型与计数列的对应关系。

本页的连续得分模拟、比较表和图由本仓库脚本独立生成。
