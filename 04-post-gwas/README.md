# 第四章 · 从 GWAS 汇总统计量到可检验的假设

[English](README.en.md) · [返回首页](../README.md) · [SMR、HEIDI、FINEMAP、FUSION 与 FOCUS](external/README.md)

**[三篇 2026 年第四季度论文的实数据复算](papers/README.md)**。下载公开补充表，复核 TWAS 与共定位交集、发育阶段的 MR 区间，以及 SMR 与 HEIDI 的筛选结果。

**第一次接触遗传统计？** 先读[从类比到公式的方法指南](method-guide.md)，用一个位点练习判断每种方法能回答什么。

**[进阶实验 · 同样的遗传证据，为什么会有两种因果解释？](advanced.md)** 一条命令比较五种模拟机制，再用 10,000 次重复实验检查区间覆盖率。

拿到一组显著的变异，第一步是说清自己想回答的问题。本章会动手改变一个等位基因、一个协方差或一个先验，再看看结论如何改变。所有性状、样本、变异和信号都由脚本构造，不能作为真实人群研究结果。

| 你的问题 | 从哪里开始 | 最先打开的文件 |
|---|---|---|
| 用遗传工具估计暴露与结局的效应，结果受哪条工具影响？ | [双样本 MR](01-mr.R) | `mr/leave-one-out.pdf` |
| 扫描许多蛋白或许多结局，如何定义检验总数？ | [两种 PWMR](02-pwmr.R) | `pwmr/proteome.csv` |
| 四种性状的遗传协方差能否用一个共同因子描述？ | [Genomic SEM](03-sem.R) | `sem/small-paths.csv` |
| 一个区域内哪些变异获得支持，两种性状是否共享信号？ | [SuSiE 与 coloc](04-region.R) | `region/region.pdf` |
| 表达、关联和精细定位如何衔接？ | [外部工具实操](external/README.md) | 单独准备输入，查看该节的验证状态 |

## 先跑一次

从仓库根目录打开终端。第一条命令安装依赖，需要联网。已有依赖时只执行第二条。

```sh
Rscript --vanilla lab.R install 4
Rscript --vanilla lab.R run 4
```

如果你在 RStudio，重启 R，将工作目录设为项目根目录，在 Console 执行下面这组等价命令。

```r
source("lab.R")
lab("install", 4)
lab("run", 4)
```

结果都在 `results/04-post-gwas/`。重复运行会替换教学结果。四节核心课断网可运行，命令末尾出现 `checks passed` 才表示自动检查通过。外部软件独立运行。后文各课的 R 示例会把变量放在当前会话中，建议每课使用新会话并按顺序运行。标为「自有数据」的代码需要额外输入，无需用它完成本课。

本机验证使用 Windows、R 4.4.1、MendelianRandomization 0.10.0、GenomicSEM 0.0.5、susieR 0.14.2 和 coloc 5.1.0。版本差异可能改变数值。`session.txt` 记录实际环境。

## 1 · 从两张表开始做 MR

### 1.1 搞清每一行的意义

一个 SNP 在暴露研究中有一个估计值，在结局研究中另有一个估计值。两项研究可以来自不同样本。先问两个效应针对的是不是同一个等位基因。若一项以 A 为效应等位基因，另一项以 G 为效应等位基因，同一 A/G 位点的结局 beta 就需要变号。

```r
source("04-post-gwas/01-mr.R", encoding = "UTF-8")
table(a$audit$status)
s
loo[order(loo$Q), c("omitted", "estimate", "Q", "Q_p")][1:3, ]
```

脚本写出 `mr/exposure.csv` 和 `mr/outcome.csv`，打乱行顺序后按 ID 匹配。可以拿这两个文件当格式模板。`mr/audit.csv` 为暴露表的每一行记录首个排除理由或对齐状态。只有 `a$keep` 可传给模型。

| 列名 | 定义与检查 |
|---|---|
| `id, build, chr, pos` | 双等位 SNP ID、参考基因组版本、染色体、1 起始碱基位置。每表 ID 和坐标分别唯一，先统一版本与正链。 |
| `ea, oa, eaf` | 效应等位基因、另一等位基因和前者频率。使用大写 A/C/G/T。交换时频率变为 1 − EAF。 |
| `beta, se` | 每增加一个效应等位基因对应的效应及其正标准误。示例都是标准化连续性状。逻辑回归需使用 log(OR) 及同尺度标准误。 |

20 条候选中，12 条同向、2 条翻转。其余 6 条分别因缺失、坐标冲突、回文 SNP、等位基因不符、频率偏差和弱工具排除。`IV3` 翻转时 SE 不变。这里保守排除 A/T 和 C/G，不自行推断链方向，也不替换缺失位点。重复、多等位、缺列、非正 SE 或混合版本会使流程停止。`max_eaf_diff = .10` 是可以修改的示例阈值，频率差也可能反映祖源差异。

### 1.2 工具先于结局确定

研究开始前写下暴露、结局、单位、目标人群、样本重叠情况和检验计划。MR 需要工具与暴露有关，工具与暴露和结局的混杂因素独立，且工具影响结局的路径只通过暴露。群体分层、家系效应、选择偏倚和水平多效性都值得排查。单 SNP 近似 F = (beta / SE)²。阈值 10 是教学筛查，不能保证工具有效。需要留意发现样本中的效应高估，以及弱工具与样本重叠共同引起的偏倚。

演示的工具在生成时彼此独立。真实候选通常有连锁不平衡（LD）。在上节后运行这个独立小练习，按暴露绝对 z 从大到小保留信号，跳过与已保留工具的相关平方超过阈值者。

```r
panel <- x[1:3, ]
panel$beta <- c(.20, .10, .01)
R <- diag(3)
dimnames(R) <- list(panel$id, panel$id)
R[2, 1] <- R[1, 2] <- -.8
select_iv(panel, R, max_p = 5e-8, max_r2 = .001)$audit
```

第一个通过，第二个因 r² = .64 被排除，第三个未过暴露 P 值门槛。`R` 是有符号的相关系数矩阵，行列 ID 均须与输入同序。`select_iv()` 适合小型候选集，对所有候选逐对比较。全基因组项目应使用祖源匹配的 LD 参考和经验证的分块或窗口筛选工具，记录窗口、阈值及参考版本。保留相关工具时需换用支持相关矩阵的模型。本课的独立工具估计器不能直接套用。

### 1.3 看估计值，也看分歧

1. 对每条工具计算结局效应与暴露效应之比。只有一条时报告 Wald 比值，近似 SE 为结局 SE 除以暴露效应绝对值，忽略了后者的不确定性。
2. 多条独立工具用逆方差加权（IVW）拟合过原点的直线。脚本使用乘法随机效应，按结局方差的倒数加权。`ivw.csv` 中估计约 0.346，95% 区间约 0.226 至 0.465。单位为每增加 1 个暴露标准差对应的结局标准差。模拟真值设为 0.30。
3. 读 `sensitivity.csv`。加权中位数约 0.287，通常要求超过一半权重来自有效工具。MR-Egger 允许截距，其斜率依赖工具强度与直接效应独立等假设，并可能受暴露估计误差影响。截距检验 P 约 0.59，无法排除水平多效性。
4. 再看异质性 Q 约 69.0（13 个自由度）。逐一去掉工具后，省略 `IV1` 时 Q 降至约 22.5，斜率约 0.313。图中虚线代表全工具估计。练习把 `direct` 从 0.095 改为 0 再跑，比较 Q 与区间宽度。我们预先给 IV1 加入了直接效应，所以能解释这个变化。真实项目要调查异常来源并同时报告原分析和敏感性分析，不能凭结果挑工具。

**自有数据**。把合规文件放入本地 `private/`。使用上面的列名，提供与暴露候选同序的 LD 矩阵，CSV 首列为行名。示例只处理同一版本、正链、双等位 SNP。先检查两个审计表，再解释效应。

```r
source("04-post-gwas/mr-functions.R", encoding = "UTF-8")
xx <- read.csv("private/x.csv")
yy <- read.csv("private/y.csv")
ld <- as.matrix(read.csv("private/ld.csv", row.names = 1, check.names = FALSE))
selected <- select_iv(xx, ld)
aligned <- align_iv(selected$keep, yy, max_eaf_diff = .10, min_F = 10)
print(selected$audit)
print(table(aligned$audit$status))
estimate_mr(aligned$keep)
```

方法与复核可参阅 [MR 研究指南](https://pmc.ncbi.nlm.nih.gov/articles/PMC7384151/)、[TwoSampleMR 的等位基因说明](https://mrcieu.github.io/TwoSampleMR/articles/harmonise.html)、[MendelianRandomization 包](https://cran.r-project.org/package=MendelianRandomization)及 [STROBE-MR](https://jamanetwork.com/journals/jama/fullarticle/2785494)。

## 2 · PWMR 有两个常见含义

[蛋白质组范围 MR](https://github.com/globalbiobankmeta/multi-ancestry-pwmr)依次把不同蛋白作为暴露。[表型组范围 MR](https://pmc.ncbi.nlm.nih.gov/articles/PMC12219178/)固定暴露，遍历多个结局。建议在方法部分写出全称。这里是两项彼此独立的教学设计，每项预设 8 个检验。

```r
source("04-post-gwas/02-pwmr.R", encoding = "UTF-8")
subset(wide_protein, k < 2)
subset(wide_outcome, p_BH < .05)
scan_mr(list(P1 = proteins$P1), list(Y = py))
```

- **蛋白质组**。每个蛋白使用自己的独立模拟工具。P1 有 4 条，IVW 估计约 0.402。P5 只有 1 条，Wald 估计约 −0.889，无法做工具间异质性检验。P8 的工具均太弱，保留行且结果为 NA。实际应区分 cis 和 trans pQTL，核对蛋白检测平台、编码变异对结合的影响及邻近位点混杂，再检查共定位。
- **表型组**。同一组 9 个工具分别对齐 8 个结局。`phenome.csv` 中 Trait2 和 Trait6 经 BH 校正仍小于 .05，估计一正一负。结局单位、样本来源和重叠情况必须逐一记录。缺失或编码变化会使每次分析保留的工具不同。
- **校正**。`p_BH` 在适当的独立或正依赖条件下控制错误发现率，`p_Bonf` 对整个检验族控制至少一次误报的概率。未能估计的测试仍计入预设总数。练习比较最后一行代码与 P1 原结果，点估计相同，但只跑一项时校正值改变。不得按结果拆小检验族。若原计划检验所有蛋白与所有结局的组合，应在一次 `scan_mr()` 中传入两组命名列表，按整个组合校正。

换数据时，每个列表元素是一张第 1 节格式的表。暴露端先分别筛出独立工具，结局端保留对应的完整候选。两种扫描都只是逐次单暴露 MR，不能估计其他暴露调整后的直接效应。

## 3 · 用 Genomic SEM 解释共享遗传结构

结构方程模型可以对不同的协方差建模。这一课拟合的是遗传协方差，需要同时考虑其估计误差。普通表型相关矩阵无法提供这些信息。

```r
source("04-post-gwas/03-sem.R", encoding = "UTF-8")
read.csv(file.path(out, "small-fit.csv"))
read.csv(file.path(out, "large-fit.csv"))
subset(read.csv(file.path(out, "small-paths.csv")), op == "=~")
```

**看输入**。第 1 阶段通常对全基因组汇总数据运行多变量 LD score 回归（LDSC）。第 2 阶段的 `S` 是 4×4 遗传协方差矩阵，对角为各性状的遗传方差。下三角连同对角有 10 个不同元素，其抽样协方差组成 10×10 的 `V`。这里直接模拟两者，从第 2 阶段调用 `GenomicSEM::usermodel()`。真实分析必须保留联合估计的非对角元素和原始顺序，不可把单独的标准误拼成 V。

**看模型**。`F1 =~ Trait1 + Trait2 + Trait3 + Trait4` 让四个性状加载于同一个潜在遗传因子。固定因子方差为 1，自由估计 4 个载荷和 4 个残差方差，所以有 10 − 8 = 2 个自由度。`=~` 行看载荷，`~~` 自身行看方差。`STD_All` 中 Trait1 载荷约 0.811，在该单因子模型下平方约 0.66，表示模型解释的该性状遗传方差比例。因子整体变号不改变拟合。

**看错配**。把性状 1 与 4 的额外协方差从 .014 改为 .065，SRMR 约从 .010 增到 .042，卡方检验 P 从 .72 降到 .0042，CFI 仍约 .990。只看一个指标可能漏掉局部错配。练习把扰动设为 0，观察残差下降。未收敛、负残差方差、严重非正定都应回到估计精度、数据和模型设定排查。共同因子不能确定性状间因果方向。

**自有数据，第 1 阶段模板，未用真实 GWAS 验证**。先运行本节第一个代码块得到 `fit_factor` 和 `model`。在全新的 `private/sem/` 下准备 Trait1.tsv 到 Trait4.tsv，均为连续性状，每行提供 SNP、A1（效应）、A2、BETA、P、N，可包含 INFO、MAF。按官方指南准备合规的 SNP 清单和同祖源 LD score 与权重。本例假设二者在同一参考目录，样本量来自每个 SNP 的 N 列。生成后核对日志、保留 SNP 数、遗传力及误差再拟合。二分类性状涉及样本与人群患病率、有效样本量及尺度转换，不可照抄 NA。

```r
run_ldsc <- function() {
  folder <- normalizePath("private/sem", mustWork = TRUE)
  previous <- setwd(folder)
  on.exit(setwd(previous))
  traits <- paste0("Trait", 1:4)
  files <- paste0(traits, ".tsv")
  ref <- normalizePath("reference/ld", mustWork = TRUE)
  stopifnot(all(file.exists(files)), file.exists("reference/hm3.snplist"))
  GenomicSEM::munge(files = files, hm3 = "reference/hm3.snplist",
                    trait.names = traits, N = rep(NA_real_, 4),
                    info.filter = .9, maf.filter = .01, overwrite = FALSE)
  munged <- paste0(traits, ".sumstats.gz")
  stopifnot(all(file.exists(munged)))
  GenomicSEM::ldsc(traits = munged, sample.prev = rep(NA_real_, 4),
                   population.prev = rep(NA_real_, 4), ld = ref, wld = ref,
                   trait.names = traits)
}
covs <- run_ldsc()
print(covs$S)
print(dim(covs$V))
fit_factor(covs$S, covs$V, model)
```

查阅 [GenomicSEM 软件与版本说明](https://github.com/GenomicSEM/GenomicSEM)和 [官方全基因组模型教程](https://github.com/GenomicSEM/GenomicSEM/wiki/3.-Genome%E2%80%90wide-Models)。

## 4 · 区域精细定位与共定位

MR 常筛选相对独立的工具，这一节则保留同一区域完整、通过质控的变异及其相关结构。只留下显著 SNP 会丢失解释信号所需的信息。

```r
source("04-post-gwas/04-region.R", encoding = "UTF-8")
head(fine$variants[order(-fine$variants$pip), c("snp", "z", "pip")])
fine$cs
fit_region(A, R, L = 1, in_sample = TRUE)$cs
post[c("pair", "p12", "H3", "H4")]
```

### 4.1 SuSiE 在相关变异之间分配支持度

每个模拟队列有 1,800 个样本和 72 个 SNP。性状 A 的信号来自 v16 和 v57。脚本逐 SNP 拟合含截距的线性回归，以 z = beta / SE、样本量与同一批样本的基因型相关矩阵调用 `susie_rss`。

- `variants.csv` 中 PIP 表示给定数据和模型后该变异被纳入的后验概率。v56 的 PIP 约 .66，高于实际植入的 v57。相邻位点的相关性使单点排名不可靠。
- `sets.csv` 给出每个单效应的可信集和实际累积概率，默认目标为 .95，最低绝对相关阈值 .5。参考运行得到 v15–v18 和 v56–v58 两组。集合内每个 SNP 并不各有 95% 的概率。`L = 4` 是效应数量上限。练习限制为 1，模型最多只能给出一个集合。若返回空集，核对信号强度、相关性与纯度条件。
- `diagnostic.csv` 中，故意翻转最大绝对 z 值后，LD 一致性诊断参数 s 约从 .00058 升至 .60。这个比较提示输入不一致，不能单凭 s 确认原因或用一个通用界值判定。核查变异顺序、计数等位基因、样本来源与协变量处理。

**自有数据**。先统一基因组版本、坐标、正链与变异集合，解决回文位点。本示例的 `region.csv` 使用 `snp,position,ea,oa,beta,se,n`，同一区域、固定样本量。`ld-alleles.csv` 以 LD 的顺序记录 `snp,ea,oa`，其中 ea 是基因型矩阵计数的等位基因。`ld.csv` 为有行列名的有符号 r 矩阵，不能提供 r²。`orient_ld` 重排并同步改变相关矩阵的行列符号。外部参考保持 `in_sample = FALSE`。只有与回归设计匹配的同样本 LD 才考虑 TRUE，回归有协变量时须考虑相同的残差化处理。

```r
source("04-post-gwas/region-functions.R", encoding = "UTF-8")
d <- read.csv("private/region.csv")
coding <- read.csv("private/ld-alleles.csv")
panel <- as.matrix(read.csv("private/ld.csv", row.names = 1, check.names = FALSE))
ld <- orient_ld(d, panel, coding)
susieR::estimate_s_rss(d$beta / d$se, ld, d$n[1])
fit <- fit_region(d, ld, L = 4, coverage = .95, in_sample = FALSE)
fit$cs
```

详见 [SuSiE-RSS 教程](https://stephenslab.github.io/susieR/articles/finemapping_summary_statistics.html)及 [LD 诊断](https://stephenslab.github.io/susieR/articles/susierss_diagnostic.html)。

### 4.2 两个性状是否共享区域信号

B 与 C 共享 v16，方向相反。D 的信号在 v57。三者来自不同的模拟队列，每个性状在本区域只有一个信号，因此使用 `coloc.abf`。`varbeta` 必须是 SE²，`sdY = 1` 只适用于已经标准化的连续性状。先比较共同覆盖的密集区域，检查两个研究的信号是否都足够清晰。

`coloc.csv` 中 H0 指两者均无信号，H1 和 H2 分别指仅第一个或第二个性状有关联，H3 指均有关联但位点不同，H4 指同一位点。固定单性状先验参数 p1、p2 为 10⁻⁴，把共享先验 p12 从 10⁻⁵ 降到 10⁻⁷，B–C 的 H4 从约 .986 降至 .405，B–D 的 H3 始终约 .998。报告完整假设及先验敏感性。低 H4 也可能源于信息有限，共享变异不能证明中介关系。

性状 A 含多个信号，因此未用于单信号比较。多信号情形请使用每个研究各自对齐的 LD，参见 [coloc 数据要求](https://chr1swallace.github.io/coloc/articles/a02_data.html) 和 [coloc.susie 教程](https://chr1swallace.github.io/coloc/articles/a06_SuSiE.html)。

## 5 · 检查、排错与记录

```sh
Rscript --vanilla 04-post-gwas/run.R
Rscript --vanilla 04-post-gwas/tests.R
```

首条命令会自动调用测试。第二条只复查已有的默认输出。修改模拟参数后请先还原再运行默认回归测试。检查包括手算 IVW、拒绝重复 ID、不同基因组版本、非正 SE、LD 乱序或无效对角线，以及校正检验数量和后验概率总和。

- `replacing previous import` 在本机加载 GenomicSEM 时出现 23 条，来自包命名空间内的同名函数。用 `warnings()` 阅读日志，尤其注意额外的收敛和非正定警告。
- LD 顺序或 ID 错误时同时检查行名、列名和等位基因表。读取时设置 `check.names = FALSE`，避免 R 自动改名。切勿单纯覆盖矩阵标签。
- 报告至少保留人群、样本重叠、版本与尺度、参考面板、筛选前后行数、模型和先验、区间、敏感性结果、失败项与软件环境。第三方软件与数据分别适用原许可。请勿上传受限输入或可识别个人的信息。

接下来学习 [SMR / HEIDI、FINEMAP、FUSION、FOCUS](external/README.md)。
