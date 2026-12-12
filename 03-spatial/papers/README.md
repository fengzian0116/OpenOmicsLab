# 空间论文实操 · 先核数，再问这个数字代表谁

[English](README.en.md) · [第三章](../README.md) · [方法课](../method-guide.md) · [全书论文索引](../../docs/papers.md)

三篇都是 2026 年第四季度首次在线发表的 *Nature Communications* 研究。一张图的数字吻合，只能说明从当前输入到该数字的计算可重复。每课都有逐图范围表。这里没有声称重跑整篇研究中的采样、实验、全部上游计算和外部验证。

| 先解决哪个困惑 | 阅读与脚本 | 第一次核对 |
|---|---|---|
| 五张切片怎样核对 29,290 个点位？ | [林等 · 10 月 2 日](lin.md) · [原表](case1.R) · [从 5 个矩阵开始](case1-geo.R) | CC2 增加 10.77 个百分点。再算每张 HD 切片等权的结果 |
| 同一份表为什么会出现不同 P 值？ | [Haney 等 · 10 月 9 日](haney.md) · [脚本](case2.R) | 对照内异症研究图 4h 和 5g 的计数、分母与重复图像。先读下方用途限制 |
| 如何比较两张分区图？ | [Zhao 等 · 11 月 3 日](zhao.md) · [脚本](case3.R) | 用逐点标签重算 3 种聚类指标，再追踪 28 个缺失标签和 5,000 次随机排名 |

## 安装一次

在仓库根目录打开 R。前三个 `case` 脚本需要 `readxl` 和 `digest`。额外的 GEO 实操还需要 `Matrix`、`hdf5r` 和 `data.table`。`aricode` 和 `mclust` 同时存在时，第三个案例自动用它们复核独立公式。

```r
needed <- c("digest", "readxl")
# 做 GEO 实操再取消下一行注释。若 Matrix 已随 R 安装，将跳过它。
# needed <- c(needed, "Matrix", "hdf5r", "data.table")
missing_pkgs <- setdiff(needed, rownames(installed.packages()))
if (length(missing_pkgs)) install.packages(missing_pkgs, repos = "https://cloud.r-project.org")
stopifnot(file.exists("03-spatial/papers/common.R"))
```

## 每次只选一课

直接复制所选页面的 `source` 命令。每课独立，结果写入 `results/03-papers/case1`、`case2` 或 `case3`。首次运行只下载该课所需数据，以后先检查已有文件的 SHA-256。校验失败时保留旧文件，检查 [来源与校验值](common.R) 或 [GEO 清单](lin-files.csv) 有没有更新。不要为了通过测试而关闭校验。需要在命令行中运行时可用 `Rscript --vanilla 03-spatial/papers/case3.R`。

**使用范围**　这里分发的是原创代码和教学解释。林等及 Haney 等的论文标注 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)，Zhao 等的论文标注 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。源数据、引用图像、平台和代码可能另有条件。请在各来源允许的范围内使用。Haney 等另有 [EndoRISE 用途、致谢和禁止公开再分发要求](https://www.nature.com/articles/s41467-026-78453-5#data-availability)。仅在符合内异症研究用途时运行该案例。一般统计练习可以选第一、第三课或[模拟实验](../advanced.md)。不要把缓存、个人数据或无权发布的输出提交到 GitHub。
