# 第四章论文实操 · 从公开补充表重新计算关键结果

[English](README.en.md) · [方法入门](../method-guide.md) · [返回第四章](../README.md)

**逐图复现** · [Lyu 的全基因组统计](lyu.md) · [Fragoso-Bargas 的成长轨迹](height.md) · [Francis 的双向 MR](francis.md)

这三次练习都读取**作者公开的真实汇总数据**。你会从表中重做特定统计判断、构建区间、核查交集并绘制新图。原始队列招募、个人基因型质控、全基因组回归和模型训练不在复算范围内。请将成果描述为「基于公开补充数据的指定结果复算」，不要写成整篇研究的独立重复。

| 入门顺序 | 期刊首次在线时间 | 先看哪个输出 | 可以回答的问题 |
|---|---|---|---|
| [案例二](case2.R) · 身高与代谢性状 | 2026-11-22 | `case2/effect-intervals.pdf` 第 6 页 | 调整成年身高后，比值和区间怎样变？ |
| [案例一](case1.R) · 炎症性肠病 | 2026-11-04 | `case1/evidence.pdf` | 两类证据支持的基因重叠多少？ |
| [案例三](case3.R) · Y 染色体嵌合性缺失 | 2026-12-03 | `case3/smr-audit.pdf` | 只有 GWAS 和 eQTL 的估计值，能算回 SMR 吗？ |

## 从空目录到第一次核对

下载完整仓库，打开 RStudio，把工作目录设在仓库根目录。运行 `file.exists("04-post-gwas/papers/run.R")` 应得到 TRUE。把下一段粘到 Console。只需两个扩展包，首次联网下载约 62.5 MB 的补充表。想先试最小的文件，把末行的 `run.R` 换为 `case2.R`，约 0.8 MB。

```r
if (!requireNamespace("readxl", quietly = TRUE) || !requireNamespace("digest", quietly = TRUE)) {
  install.packages(c("readxl", "digest"), repos = "https://cloud.r-project.org")
}
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
source("04-post-gwas/papers/run.R", encoding = "UTF-8")
```

已安装依赖也可在项目根目录的终端直接运行下列命令。每个案例的脚本都能单独运行。

```sh
Rscript --vanilla 04-post-gwas/papers/run.R
```

全部文件在 `results/04-papers/`。看到三次 `Checks passed` 后，进入相应目录打开 `checks.csv`。`expected` 是文中目标或从指定表可核对的参考值，`observed` 是本次重算值，`tolerance` 为允许的绝对误差。所有整数要求准确相等。`source.csv` 记录 DOI、首次在线日期、下载地址与校验值，`session.txt` 记录环境。结果允许覆盖，已核验的工作簿可离线复用。

[读取程序](common.R) 对每个工作簿校验 SHA-256。若机构网络阻断自动下载，使用各节的出版社补充表链接，按 `case1.xlsx`、`case2.xlsx`、`case3.xlsx` 命名并放在 `results/04-papers/`，然后重跑。校验失败时保留当前版本，核对是否下载到了网页、错误附件或作者的修订文件。不要直接替换哈希来绕过检查。若检查失败，先看终端的报错与数据版本，避免使用上一次的旧输出。

## 案例一 · 441 个候选基因中，哪些还有其他证据？

Lyu 等，[Multi-ancestry genome-wide and transcriptome-wide association analyses identify new risk loci and genes for inflammatory bowel disease](https://doi.org/10.1038/s41467-026-79302-1)，2026-11-04。[出版记录](https://www.nature.com/articles/s41467-026-79302-1) · [补充工作簿](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79302-1/MediaObjects/41467_2026_79302_MOESM2_ESM.xlsx) · [作者代码入口](https://github.com/XingyiGuo/IBD_genetics) · [本课独立脚本](case1.R)。

想象两位评审都能给一个候选人盖章。数人头时，一个人拿到两章也只算一次。

1. **重建发现标签**。SD9 列出 755 条已筛选关联。按欧洲分析 P < 0.05/15,307 判断，再对未达标或缺少欧洲结果者检查跨祖源 P < 0.05/16,447。逐行与 `Meta_Tag` 比对。按基因 ID 去重，欧洲 376 个，新增 29 个，总计 405 个。按名称只有 404 个。不能用已筛出的 755 行作全研究校正分母。
2. **核查精细定位**。SD10 中筛选 PIP > .5，按该表提供的基因名称得到 141 个。只针对整体表达 FOCUS 模型。SD23 是作者整合各类证据后提供的候选清单，945 行对应 441 个 ID，按该表的既往报道注释有 324 个标为未报道。这里没有重新做历史文献检索。
3. **重算支持证据**。SD24 从 b 和 SE 重算双侧正态 P，再用每行的 Bonferroni 阈值。SD25 检查 H0–H4 之和并筛 H4 > .8。两组分别有 283、88 个 ID，交集 80 个。并集为 283 + 88 − 80 = **291**，其中仅共定位额外贡献 8 个。论文报告的 291 个得到复核。`membership.csv` 列出每个候选的归属。

**练习**。`thresholds.csv` 将 H4 门槛收紧到 .95 后还剩 38 个共定位基因，两类证据并集为 286。作者只公开了这些表中的入选行，因此本练习能收紧门槛，无法推算放宽到 .5 时会增加哪些未列出的基因。未从个体数据重新训练 TWAS、拟合 FOCUS 或估计后验。

## 案例二 · 重建图 5 所需的效应和区间

Fragoso-Bargas 等，[The genetic and proteomic determinants of pediatric stature development and their link to adult height and type 2 diabetes](https://doi.org/10.1038/s41467-026-79465-x)，2026-11-22。[出版记录](https://www.nature.com/articles/s41467-026-79465-x) · [补充工作簿](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79465-x/MediaObjects/41467_2026_79465_MOESM1_ESM.xlsx) · [作者公开汇总数据](https://doi.org/10.5281/zenodo.23210695) · [本课独立脚本](case2.R)。作者声明未为分析编写定制代码。

同一把尺子量不同年龄的身高，问「单独看童年」与「把成年身高一起放进模型」是两个估计目标。多变量 MR（MVMR）要在其他暴露给定时估计某项暴露的直接效应，要求足够的条件工具强度及相应的工具有效性。两模型采用的 SNP 集也可能不同。

- `S_22` 提供 55 对 LDSC 遗传相关及标准误。脚本核对 z 和 P，重建 95% 区间。前 5 页按生长阶段分别画图，保留原表中两种不同的青春期指标标签。
- `S_23` 和 `S_24` 分别有 45、72 条系数。脚本用 β / SE 重算全部 117 个双侧正态 P，与表中结果绝对误差小于 10⁻¹²。主分析取 15 个单变量 IVW 和 24 个多变量 IVW 系数。多变量模型成对列出儿童项与成人项。第 6–8 页采用独立版式。
- 对二分类结局，先计算 β ± 1.96 × SE，再对点和两端取指数。下表为 `t2d-adjusted.csv` 里的儿童项。程序使用精确正态分位数。只对二分类结局使用优势比（OR）解释。空腹血糖、胰岛素在图中保留 β，`mr-all.csv` 另保留指数值供核算。

| 暴露 | 表中系数推算的 OR | 实测 OR 与逐项 95% 区间 |
|---|---:|---|
| 出生身长 | .8549 | .8549 [.8105, .9018] |
| 1 岁身高 | 1.0217 | 1.0217 [.9750, 1.0707] |
| 7 岁身高 | 1.0973 | 1.0973 [1.0506, 1.1460] |
| 10 岁比较体型代理指标 | 1.4180 | 1.4180 [1.2240, 1.6427] |

用于核验的四位小数直接来自补充表 β 的指数变换。1 岁区间包含 1。勿将结果外推为对个体生长的干预建议。原 `S_24` 空腹胰岛素、7 岁配对模型的加权中位数两项分别列出 1,656 和 1,761 个工具。`discordant-instrument-counts.csv` 留存差异，未自行修改。该组属于敏感性分析，主 IVW 对的工具数一致。

**独立扩展**。从 `S_5` 的 179 个 SNP 与 `S_6` 的 173 个跨研究记录出发，按 ID、坐标、两个等位基因和 MoBa 效应核对。6 个缺失项单独列出。对 173 个可比位点，UKB 10 岁代理与成人性状分别有 164、166 个效应同向。去掉回文位点后为 131/139 与 134/139。看 `direction-check.csv` 和 `omit-chromosome.csv` 的逐染色体剔除结果。该分析使用表中的共用等位基因编码，无法验证原始链方向。不同年龄的性状、选择过的 SNP 以及效应相关性限制了外推。这是方向一致性检查，未重新运行 GWAS、LDSC 或 MR 工具筛选。

## 案例三 · 从 6,970 个血液探针算回 SMR

Francis 等，[Genome-wide analyses identify 240 novel loci for mosaic Y chromosome loss in the Million Veteran Program](https://doi.org/10.1038/s41467-026-79691-3)，2026-12-03。[出版记录](https://www.nature.com/articles/s41467-026-79691-3) · [补充工作簿](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-79691-3/MediaObjects/41467_2026_79691_MOESM4_ESM.xlsx) · [本课独立脚本](case3.R)。

1. 从 S37 读入结局 GWAS 的 bY、sY 和表达 eQTL 的 bX、sX。令 b = bY/bX。假定两项估计误差独立，用 delta 法求 `SE = √[(sY/bX)² + (b × sX/bX)²]`。用 b / SE 重算 P，在全部 6,970 个探针上做 BH。作者的 SMR 结果列只用于核对。`rounding.csv` 显示最大绝对误差，输入的舍入使效应值相差最多约 0.00000493。
2. 470 个探针的 BH 值 < .05。再要求原表 HEIDI P ≥ .05，排除 233 条低于阈值及 3 条缺失，剩 **234** 条。未从 LD 和多个位点重新计算 HEIDI。未检测到异质性仍然无法证明表达介导。
3. S34、S35、S36 使用全分析 `Bonferroni_all` < .05，重现血液 117 条、脑组织 191 条和跨组织聚合检验 ACAT 683 条。以基因名称匹配上述 234 条，血液交集 **23**，三表并集与其交集 **51**，逐条符合 S37 的 `IN_TWAS`。不能把三个名单长度直接相加。
4. **独立复核**。改用去版本号的 Ensembl ID，交集变为 **57**。`discordant.csv` 列出差异的 6 个 ID。需要进一步追查符号历史和注释版本。不能自动把额外的匹配认定为新发现。

```r
d <- read.csv("results/04-papers/case3/smr-recomputed.csv")
with(d, table(adj < .05, heidi >= .05, useNA = "ifany"))
read.csv("results/04-papers/case3/thresholds.csv")
```

把 HEIDI 下限从 .05 改为 .10，合格数降至 193，按名称匹配后交集为 37。这个门槛检查无法解决组织选择、工具有效性和样本重叠问题。

## 选文、分区与授权

截至 2026-12-13，三篇的期刊记录均位于 2026 年 10 月 1 日至 12 月 13 日内，以期刊首次在线时间为准，包含在线先行稿。接收时间、卷期归档或预印本发布日期另计。三篇均为 *Nature Communications*，eISSN 2041-1723。按 2025 数据年、Multidisciplinary Sciences 类别的 JIF 分区，[Akaturk](https://akaturk.com/journals/19700182758?lang=en) 标为 JCR Q1，[JournalCompass](https://journalcompass.com/en/journals/nature-communications-20411723.html) 列出 8/140。这里通过公开二级记录交叉核验，未直接登录 Clarivate JCR。正式申报时请复查[分区定义](https://supportcenter.clarivate.com/s/article/Journal-Citation-Reports-Quartile-rankings-and-other-metrics?language=en_US)及指定年度记录。

第一篇文章标示 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)，第二、三篇标示 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。附件及第三方材料须逐项查阅原始条款。仓库提供独立编写的程序、说明和引用。工作簿留在本机，不随仓库发布。另行传播前，请核实使用目的与具体材料的授权范围。
