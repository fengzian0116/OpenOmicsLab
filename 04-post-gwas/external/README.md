# 一个区域里，变异、表达和性状怎么联系起来？

[English](README.en.md) · [返回第四章](../README.md)

先在仓库根目录打开终端。这一节可独立于第四章主流程运行。将 `Rscript` 替换为实际可执行程序即可。**先运行一次准备脚本**，它只用基础 R，不下载数据。

```sh
Rscript --vanilla 04-post-gwas/external/prepare.R
```

[prepare.R](prepare.R) 生成 24 个模拟变异。1,200 个样本提供表型 GWAS 和同样本 LD，另有 800 个独立样本提供分子性状关联。两个性状都受 `sim009` 影响，生成公式中没有让分子性状影响表型。这一点是解读后面结果的关键。所有输出在 `results/04-post-gwas/external/`。

| 问题 | 方法与输入 | 本次验证范围 |
|---|---|---|
| 一个表达探针的遗传关联与表型关联相容吗？ | SMR + HEIDI，用 GWAS、QTL、LD | Windows SMR 1.3.1 实跑 |
| 加权预测的表达和表型相关吗？ | FUSION，用带符号的 GWAS Z、权重和 LD | 官方脚本实跑，另用基础 R 独立核算 |
| 哪些变异可能解释区域关联？ | FINEMAP，用边际效应、标准误和 LD | 已生成并回读输入。外部命令未实跑 |
| 多个相关预测模型中哪些可解释 TWAS 信号？ | FOCUS，用整理好的 GWAS、模型库和 LD | 提供独立环境与数据模板，未实跑 |

## 1 · SMR 与 HEIDI

从 [Yang Lab](https://yanglab.westlake.edu.cn/software/smr/index.html) 选择符合平台和许可的版本。将可执行文件加入 PATH，或把下文的 `smr` 换成完整路径。Windows PowerShell 运行带空格的路径时使用 `& "路径"`。先打开 `exposure.txt` 和 `trait.ma` 看表头。前者是一条探针与多个变异的关联，后者每行一个变异。`freq` 对应 A1，`b` 必须也是 A1 的效应。二分类结局若提供 OR，需取得对应的 log(OR) 及其标准误，不能直接填 OR。

```sh
cd results/04-post-gwas/external
smr --qfile exposure.txt --add-n 800 --make-besd --out qtl
smr --bfile panel.1 --beqtl-summary qtl --gwas-summary trait.ma --out shared
cd ../../..
Rscript --vanilla 04-post-gwas/external/check.R smr
```

1. 转换命令将 QTL 样本量 800 写入二进制数据，生成同前缀的 `.besd`、`.epi` 和 `.esi`。不要单独重排任一索引。`panel.1` 指向 [PLINK](https://www.cog-genomics.org/plink/1.9/formats) 三件套，参数不要加 `.bed`。
2. 先看日志核对保留的 SNP 数，本例为 24。再读 `shared.smr`。顶端工具是 sim009，`b_SMR` 约为 0.3619 / 0.6341 = 0.571，`p_SMR` 约为 1.01 × 10⁻¹¹。实际研究需按测试的探针集合校正多重比较。
3. HEIDI 使用 14 个位点，`p_HEIDI` 约为 0.425。未检出强异质性，仍可能有水平多效性、检验效能不足等解释。这个模拟正好说明，即使两个检验都符合常用筛选条件，也不能证明表达介导因果效应。
4. 若输出为空，依次查基因组版本、等位基因频率、cis 窗口及强 QTL 是否存在。`p_HEIDI = NA` 时查可用变异数和 LD 筛选。不要把 NA 当作通过。更改 `--peqtl-smr` 会改变入选探针集合，应预先指定并报告。参考[参数表](https://yanglab.westlake.edu.cn/software/smr/download.html)。

## 2 · FUSION 的三个预测模型

使用[上游代码](https://github.com/gusevlab/fusion_twas/tree/9346c1222bffbb34499fa7a8e23c1b701b55cb05)和[方法说明](https://gusevlab.org/projects/fusion/)。下面第一条终端命令联网获取指定提交的两个源文件和许可证，校验 SHA-256，保存到忽略目录 `local/fusion/`。可以先审阅再运行下一条。不要载入来源不明的 R 工作空间或权重文件。

```r
# R console / R 控制台
need <- setdiff(c("here", "optparse", "digest"), rownames(installed.packages()))
if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")
```

```sh
Rscript --vanilla 04-post-gwas/external/fetch-fusion.R
Rscript --vanilla 04-post-gwas/external/fusion.R
Rscript --vanilla 04-post-gwas/external/check.R fusion
```

- [fusion.R](fusion.R) 从上游目录启动独立进程。`trait.sumstats` 提供 SNP、A1、A2、Z。`toy.pos` 列出三个模型和文件名。`--ref_ld_chr` 的值以 `panel.` 结尾，程序会追加染色体号。若找不到 `utils` 或 `panel.1.bed`，先查工作目录和前缀。
- 对齐等位基因后，令 w 为权重向量、z 为 SNP 统计量、R 为带符号的相关矩阵。预测量的统计量为 `sum(w * z) / sqrt(t(w) %*% R %*% w)`。`expected.tsv` 是独立核算，`twas.tsv` 是上游输出。三个 TWAS.Z 约为 8.41、8.40、2.79。检查脚本允许三位有效数字的舍入误差。
- `predictor-correlation.tsv` 中 ToyA 与 ToyB 相关约 0.9988。把两个信号当作两个独立发现会重复计数。这里的 `--force_model toy` 只用于固定的演示权重，CV 列留空，HSQ 占位值没有解释意义。真实分析要换成已许可且经过验证的组织模型，移除该参数，检查预测质量、交集 SNP、缺失 Z 插补比例和全体模型的多重校正。

## 3 · FINEMAP 变异精细定位

下文将 FINMAP 理解为 [FINEMAP 1.4 系列](https://christianbenner.com/)。核对下载页的许可和平台要求。以下命令假设 Unix 环境下程序可用且命名为 `finemap`。Windows 用户在 Linux/WSL 中进入同一项目目录后再运行。若使用不同版本，先检查帮助中的参数和文件扩展名。

```sh
cd results/04-post-gwas/external
finemap --sss --in-files toy.master --n-causal-snps 2 --log
cd ../../..
Rscript --vanilla 04-post-gwas/external/check.R finemap
```

1. `toy.master` 每行表示一个区域，以英文分号分隔且路径相对当前目录。`n_samples=1200` 来自 GWAS。`toy.z` 的 maf 是较小等位基因频率。`toy.ld` 无表头，行列都严格按 `ld-order.tsv` 排列。用带符号的 r，平方会丢失方向。若将某个位点的效应等位基因反转，效应值以及 LD 矩阵对应的行和列都要同步变号。
2. `--sss` 搜索模型组合。`--n-causal-snps 2` 设置上限。查看日志和收敛信息，再看 `.snp` 的 prob（变异边际后验纳入概率）、`.config` 的组合概率和 `.cred*` 的可信集合。多个信号时纳入概率总和可以大于 1。[check.R](check.R) 只核查输出的 ID 和概率范围。
3. 练习：另存 master 并更换全部输出前缀，将上限调为 1。对照第四章 SuSiE 的集合解读方法。若名单改变，先检查先验、上限、样本和 LD。两章数据不同，不能直接对比位点名称或概率。模拟真值只用于验证，不应为了命中真值反复改阈值。

## 4 · FOCUS 的基因层面精细定位

采用[维护中的 FOCUS / MA-FOCUS](https://github.com/mancusolab/ma-focus)。使用专用 Python 环境，先按上游安装说明检查兼容版本。请从其示例数据入口自行获取授权。下面是**文件名模板**，须准备一个相互匹配的 GRCh38、欧洲祖源、第 22 号染色体示例。不要将本课的模拟权重或 FUSION 结果表直接交给 FOCUS。

```sh
git clone https://github.com/mancusolab/ma-focus.git local/ma-focus
git -C local/ma-focus checkout f3a38fd70e7fa3f3c43a05c641201fdc45f1ab46
python -m pip install ./local/ma-focus
focus finemap --help
focus finemap private/study.tsv.gz private/ld.22 private/weights.db --chr 22 --locations 38:EUR --prior-prob gencode38 --credible-level 0.90 --out results/04-post-gwas/external/study
```

1. `study.tsv.gz` 为上游要求的已整理 GWAS 汇总数据，可按 `focus munge --help` 确认字段，核对染色体、坐标、SNP、A1/A2、带符号的 Z、样本量和 P。`ld.22` 是 PLINK 前缀，`weights.db` 是兼容的模型库。`38:EUR` 选择分区，`gencode38` 指定先验选项。换版本或人群时须一起换分区、LD、坐标和适用的权重。
2. 读日志检查进入分析的区域、模型数、缺失和过滤原因，再打开 `study.focus.tsv`。对照模型标识和组织，比较 TWAS Z、后验纳入概率及 90% 可信集合。记录空模型支持度（若输出提供）。高相关模型可能分散后验概率，排名首位不能确证因果。
3. 练习：更换输出前缀，以 0.95 重跑。保持其余输入不变，解释集合纳入门槛的变化。若完全没有结果，先核对显著位点是否落在目标分区、模型是否覆盖该区、变异 ID 是否一致。过滤后没有数据与零效应是两件事。

**复现记录**：保留命令、软件版本、数据来源和许可、基因组版本、样本量、LD 祖源、变异对齐日志、检验总数及敏感性分析。只分享有明确再分发权限的内容。
