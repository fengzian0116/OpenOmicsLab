# 虚拟筛选实习 · 只看前三名，能找回几张标记卡？

[English](virtual-screening.en.md) · [第五章](../README.md) · [指纹先修课](foundations.md#bits) · [论文总表](papers-2026.md) · [计算代码](../scripts/screening.py) · [六项测试](../tests/test_screening.py)

如果显微镜室只够你复核三张照片，一套“整体上分得不错”的自动排序，能让你先看到最需要看的照片吗？这就是虚拟筛选中**早期识别**的问题。先用 11 张卡片体验排序、平局和对照，再回到两篇 2026 年论文。课堂卡片可以完整重算。论文部分只提供复核方案，编写时仅检查公开数据结构，未重做论文分析。

| 今天能用的材料 | 做什么 | 你能据此回答什么 |
|---|---|---|
| [本章卡片](#cards) | 读结构、去重、打分、合并名次、揭晓标签、画曲线 | 排名方法和查看数量怎样影响找回的标记数？ |
| [DockM8 图 2](#dockm8) | 从公开计数表重算三条文献基线的相对富集 | 两种百分比、一种倍数怎样区分？ |
| [G-screen 表 3](#gscreen) | 在三套数据中分别对照三种方法 | 整体排序和前 1% 的评价是否一致？ |

## 先弄清工具分别做什么

虚拟筛选用计算规则给一组结构排序，决定先查看哪些条目。已知参考结构时，可以按二维邻域相似度检索。另一条思路从[早期几何匹配研究](https://pubmed.ncbi.nlm.nih.gov/7154081/)发展而来，把小分子的候选空间摆法称为姿势，对接程序尝试生成姿势并打分。一个结构可能有很多姿势。要评价“前多少个分子”时，先弄清一行是一个姿势、一个分子还是一个评测任务。

| 工具 | 输入与操作 | 读输出前先问 |
|---|---|---|
| RDKit | 在 [similarity.py](../scripts/similarity.py) 查 `read_examples`，把 SMILES 解析成分子图，用规范字符串查重。在 `rank` 用 Morgan 位指纹算相似度 | 查询本身是否还在队列里？不同写法的同一分子算了几次？ |
| [AutoDock Vina](https://pubmed.ncbi.nlm.nih.gov/19499576/) | 对接软件，论文中作为比较方法。阅读作者表格时分清原始对接分数与后来计算的富集指标 | 原始 Vina 分数通常越低越靠前，表中 AUROC 和富集则越高越好。是否反了两次方向？ |
| [DockM8](https://github.com/DrugBud-Suite/DockM8) | 组织多个对接、姿势选择、重打分和共识步骤。这里直接读作者发布的比较数据 | 是固定一套流程，还是在知道答案后为每个任务选最优流程？ |
| [G-screen](https://github.com/seoklab/gscreen) | 把柔性分子对齐和蛋白环境信息用于预筛。表中 GS-SP 是作者的一种组合，Flexi-LS-align 是对齐基线 | 比较是否在同一数据集、同一截点上？ |
| Python、NumPy、Matplotlib | `csv.DictReader` 按列名读数，`np.percentile` 汇总分布，`figure.png` 显示结果 | 原始行数、分母和图上单位能否对得上？ |

后面两题从作者已发表的结果表开始。使用本章 Python 环境即可，不需要安装对接引擎或下载大型姿势库。

<a name="cards"></a>
## 第一步 · 用卡片练完整的排名流程

**给初学者。** 取 11 张卡片，在其中三张背面画星星。让两位同学只看正面图案，按与样卡有多像分别排序。等他们交卷后才翻面。星星只是实验课人为指定的答案。在真实文献中，要追问“阳性”是怎么测出来的，以及对照是实测阴性还是为了评测而挑出的诱饵。诱饵没有被证实有活性，并不意味着做过实验且结果为阴性。

按[安装说明](../README.md)建好环境，从仓库根目录操作。只选自己的终端。测试通过后运行课堂练习。首次运行由程序创建输出目录，已跑过可把 `first` 换成新名字，并同步替换下文路径。

**Windows · PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_screening.py" -v
& $py "$c/scripts/papers_2026.py" classroom --run first
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_screening.py" -v
"$py" "$c/scripts/papers_2026.py" classroom --run first
```

打开 `05-computational-chemistry/results/papers-2026/classroom/first/`，按下面的次序读文件。

1. **留住失败记录。** `input_log.csv` 中有 14 条原始输入。`broken` 解析失败，`ethanol_copy` 与乙醇重复。保留 12 个结构，再移除作为查询的丙醇，余下 11 个。保留失败原因才能解释为什么表变短。
2. **先排队。** `ranking.csv` 里 `score_r1` 和 `score_r2` 分别使用半径 1、2，长度均为 2,048 位。`butanol` 与 `pentanol` 在第一列同为 0.875，占据第 1、2 名，所以各自的平均名次为 1.5。平均名次能避免按字母排序让某个分子平白占先。
3. **合并两位同学的名次。** [共识评分](https://pubmed.ncbi.nlm.nih.gov/16426063/)尝试综合多份判断。这里取两份平均名次的均值，再按均值从小到大排。丁醇为 (1.5 + 1)/2 = 1.25，戊醇为 (1.5 + 3)/2 = 2.25。`consensus_rank` 写的是重新排过的名次。合并可以减轻单个方法的影响，两份相似规则也可能一起犯错。
4. **最后揭晓。** `card=1` 是预先指定的乙醇、戊醇、丙酮。它们没有任何实测活性含义。代码在生成分数时看不到标签。课堂采用固定的前三名作为主要例子，再看第一名和前五名有多大差别。

![课堂卡片的累计找回数与相对随机抽取的富集倍数](screening.png)

*本章自造标签的实测图。横轴是从榜首开始查看的张数。两种半径的曲线在许多位置重合。左图数找回几张，右图问是随机查看的多少倍。所有卡片都看完时，两种方法都只能找回三张，富集都回到 1。*

## 第二步 · 手算四个常被混用的量

假设全班有 N 张卡，n 张有星号，前 k 张找回 h 张。`metrics.csv` 中 `k=3` 的共识行有 N=11、n=3、h=2。

| 统计量 | 直觉和算式 | 课堂结果 |
|---|---|---|
| 精确率 `precision_pct` | 看过的里面有多少带星？100 × h/k | 66.67% |
| 富集因子 `EF_fold` | 与乱抽相比高几倍？(h/k)/(n/N) | 2.44 倍 |
| 相对富集 `REF_pct` | 在这个名额下最多能找回多少？100 × h/min(k,n) | 66.67% |
| AUROC | 从两类中各抽一张，带星的能否排在前面？平局算半次 | 共识约 0.604，来自全部 3 × 8 个异类配对 |

**前两种百分比相等只是巧合。** 查看 5 张仍找回 2 张时，精确率变为 40%，REF 仍为 66.67%。[早期识别指标](https://pubmed.ncbi.nlm.nih.gov/17288412/)关注有限查看名额。源于信号检测的 ROC 曲线则让分数门槛从高到低移动，每次记录误报率和找回率。[曲线下面积](https://doi.org/10.1148/radiology.143.1.7063747)有上表的配对解释。分数方向正确时，随机排序的期望 AUROC 为 0.5。它没有告诉你第一张卡是什么。

**为什么会有半张？** 半径 1 的第一名有两个并列者，只有戊醇带星。如果只够看一个，随机拆平局，重复很多次约一半会找到星。`hits_expected=0.5` 表示期望。`tied_at_cut` 是边界同分的总数，`slots_at_cut` 是还剩几个位置。改用固定 ID 顺序，答案可能变成 0 或 1。写报告要交代平局处理。

### 自己写一小段 Python

从仓库根目录，在 PowerShell 输入 `& $py` 或在 Bash 输入 `"$py"` 进入 Python。整段粘贴，`with` 代码块后保留一个空行再继续。完成后输入 `exit()`。

```python
from pathlib import Path
import csv

base = Path("05-computational-chemistry/results/papers-2026/classroom/first")
with (base / "ranking.csv").open(encoding="utf-8") as f:
    rows = list(csv.DictReader(f))

assert len({r["id"] for r in rows}) == len(rows) == 11
k = 3
positive = sum(int(r["card"]) for r in rows)
top = [r for r in rows if float(r["consensus_rank"]) <= k]
assert len(top) == k, "Tie crosses cutoff. Use evaluate() instead."
hits = sum(int(r["card"]) for r in top)
print(hits, round((hits / k) / (positive / len(rows)), 3))
```

预期看到 `2 2.444`。文件里的数字读进来是字符串，`int` 把标签变成整数，`float` 让 1.5 这样的并列名次也能参与比较。花括号创建集合，用它检测重复 ID。最后一条断言能防止边界平局造成少选或多选。把 `k` 改为 4，会遇到并列第 4.5 名。此时读[完整代码](../scripts/screening.py)中的 `evaluate`，看它如何分配剩余名额。

<a name="dockm8"></a>
## 第三步 · DockM8 图 2 的三条公开文献基线

Lacour 等，[*DockM8: an all-in-one open-source platform for consensus virtual screening in drug design*](https://doi.org/10.1186/s13321-026-01287-2)，2026-09-18。[原图 2](https://link.springer.com/article/10.1186/s13321-026-01287-2/figures/2) · [表 4](https://link.springer.com/article/10.1186/s13321-026-01287-2/tables/4) · [作者数据](https://github.com/DrugBud-Suite/DockM8/blob/3b765ea1122d01b6d3484ea25ec789f4456d8f8a/analysis/data/literature/lit_calc_data_rounded/dekois_complete_metrics.csv) · [作者指标定义](https://github.com/DrugBud-Suite/DockM8/blob/3b765ea1122d01b6d3484ea25ec789f4456d8f8a/analysis/lit_metrics.py)

**复核问题。** 图中的箱线是在多个任务上统计分数。就像比较两位阅片员，应先确认两人读的是同一批片。这里选三种已有文献对照，核查它们在 DEKOIS 2.0 上的分布。不会跑 DockM8，也不计算图中的 DockM8-best 或 DockM8-median。原文给出的最优方法数值不能直接用作这三条基线的验收值。

继续用开头的终端变量。`--fetch` 获取固定提交 `3b765ea` 中的取整版表。`--check` 只离线检查，二者都不做研究计算。

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" dockm8 --fetch
& $py "$c/scripts/papers_2026.py" dockm8 --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" dockm8 --fetch
"$py" "$c/scripts/papers_2026.py" dockm8 --check
```

**先查输入。** 在 `.local/papers-2026/dekois_complete_metrics.csv` 里查看 `Percentile=1.0`。这是前 1%，非前 100%。每种选定方法在文件中各有 81 组。将 `Target` 统一成小写，与表 4 名单核对，移除没有出现在该表里的两个额外组。三列方法必须拥有同一组 79 个键，重复键就停止。代码会单独核对每组 `Ns = ceil(N/100)`。这里的取整版 `ns` 来自作者对文献记录的整理，无法据此还原逐分子的原始排名。

<details><summary>选做计算 · 逐组重建并对照文献基线</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" dockm8 --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" dockm8 --run first
```

1. 进入 `results/papers-2026/dockm8/first/`。`groups.csv` 应为 79 × 3 = 237 行。用原表 `N、n、Ns、ns` 依次代入课堂的 N、n、k、h。
2. **当心命名。** 在这一份作者脚本中，`EF_calc` 是 100 × h/k，`NEF_calc` 对应课堂的富集倍数。图 2 比较的是 `REF`。用公式认列，不能只看缩写。
3. `delta_pp` 是自己算的 REF 减文件 REF，单位为百分点。若文件按三位小数四舍五入，仅由显示精度产生的差应约在 0.0005 个百分点内，另留浮点误差。大幅不符时查取整版、百分号、键和分母，保留异常行。
4. 看 `summary_by_model.csv`。每个任务贡献一个值，样本量大的任务不会因此多投票。将 79 个值排序，正中间的第 40 个是中位数。P10 和 P90 夹住中间约八成，图中粗线是 P25 到 P75。`figure.png` 用点和线重画这些位置，右图显示逐组误差。分位数采用线性插值，原图的须端可能落在附近的实际观测点。
5. 图例的 `Autodock Vina`、`GlideSP/GlideSP`、`GenScore(ft_0.5)` 是作者比较表的标签。只对照相同标签，别把带有 `@DockM8` 的另一组结果混入。

</details>

<a name="gscreen"></a>
## 第四步 · G-screen 表 3 中的两种排序问题

Jung 等，[*G-screen: scalable protein-aware virtual screening through flexible ligand alignment*](https://doi.org/10.1186/s13321-026-01297-0)，2026-09-16。[表 3](https://link.springer.com/article/10.1186/s13321-026-01297-0/tables/3) · [Europe PMC 结构化全文](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC13821900/fullTextXML)

**复核问题。** 想象一位阅片员很少把明显阴性排在阳性之前，但他最先递给你的三张片子恰好都不典型。整体识别和榜首表现可以不一致。这里在每个数据集内比较 GS-SP 与 AutoDock Vina、Flexi-LS-align，检查 AUROC 及三个早期截点。两篇论文均发表于 Journal of Cheminformatics，在 [2025 JIF 的 Chemistry, Multidisciplinary 类为 Q1，第 118 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118)。[分区核查口径](papers-2026.md)相同。

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" gscreen --fetch
& $py "$c/scripts/papers_2026.py" gscreen --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" gscreen --fetch
"$py" "$c/scripts/papers_2026.py" gscreen --check
```

**先查输入。** 网络受限时，把上面的结构化全文按原始字节另存为 `.local/papers-2026/PMC13821900.xml`，用 `--check` 检查。程序只从缓存的 `PMC13821900.xml` 读取 `Tab3`。网页把数据集名合并了六行。程序记住组名，再读取选定的三种方法。应得到 DUD-E、LIT-PCBA、MUV 三套数据各三行。`EF0.1%`、`EF1%` 和 `EF5%` 的百分号指截取多少条目，表中数值按倍数读。不要拿它们和上一题的 REF 百分比直接相减。

<details><summary>选做计算 · 对比同一组里的方法</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" gscreen --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" gscreen --run first
```

1. 打开 `results/papers-2026/gscreen/first/contrasts.csv`。三套数据各有两个对照，合计六行。每一列都用 GS-SP 减去当前行的基线，正值代表该指标较高。
2. 从表 3 找同一数据集下的两行，手算 `delta_AUROC` 和 `delta_EF1`。看 `figure.png` 的左右面板是否指向零线的同一侧。再查前 0.1% 和 5% 的差值是否改变判断。
3. 只保留原表支持的精度。四舍五入后差为零无法证明等效。表内是汇总值，缺少逐任务误差时，不能把六行当独立重复来估计显著性。不同数据集的诱饵设计、阳性比例和参考结构可能都不同。
4. 这里只复核表格中的对比，无法验证原始构象、对接姿势、预筛速度或真实命中。跨论文即便数据集名称相同，也先核对版本与任务清单。

</details>

## 交作业前的最后一问

如果把查看预算从 1 张增到 3 张，你对两种半径的评价会改变吗？请用一行课堂数据解释，再从两篇论文中各选一个**不能**直接套用这行数据的理由。记录输入版本、排序方向、平局规则、分母、结果文件和未做的步骤。若只完成了输入检查，写“已验表，尚未计算”。

[回到论文总表](papers-2026.md) · [回到第五章](../README.md)
