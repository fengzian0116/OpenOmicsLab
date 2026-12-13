# 应用论文 B　用对接与分子动力学解释薄荷醇的通道作用

[English](application-docking-md.en.md)　[第五章](../README.md)　[Word 教材](README.md)

[从选题到初稿](manuscript.md)　[A　小分子发现](application-screening.md)　[C　量子化学应用](application-quantum.md)　[写作与投稿](submission.md)

<a name="bpose"></a>
## B1　先把作者的四种证据摆在一起

[Méndez-Reséndiz 等，Nature Communications，2026](https://doi.org/10.1038/s41467-026-70759-8)。阅读图 1、3、4d 和[补图 S9](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=9)。

把 TRPV5 想成一扇让钙离子通过的小门。测电流好比数一段时间内有多少人通过。拍一张门口的照片能告诉你谁站在那里。对接像试着把一件行李摆在门边，模拟则观察模型里接下来发生的运动。即使门框没动，通行也可能改变。

![图解 B1　左为预测姿势，右为文中所述模拟起点。橙点只示意配体位置，数量和形状已简化。](figures/b1.zh-CN.png)

*图解 B1　左为预测姿势，右为文中所述模拟起点。橙点只示意配体位置，数量和形状已简化。*

| 文章位置 | 方法和证据 | 稿件里能写到哪里 |
| --- | --- | --- |
| 图 1 | 电生理记录兔 TRPV5 电流 | 在所测条件下，薄荷醇与电流改变相关。 |
| 图 3 | 冷冻电镜密度与拟合结构 | 据此查看通道入口的空间位置，另查配体身份。 |
| 图 4d | 对接给出一个候选姿势 | 据此提出相互作用假设。 |
| 补图 S9 | 四条轨迹的统计量 | 描述模型中的运动，并检查四次结果是否一致。 |

### 先抄清两个起点

作者在图 4d 展示对接姿势。动力学部分则从开放态结构出发，配体最初分散在水相。不要把两段方法合写成“从最佳对接姿势开始模拟”。对照[结构 9O6G](https://www.rcsb.org/structure/9O6G)与[起始模型 8FFO](https://www.rcsb.org/structure/8FFO)。

本课先交一张四行证据表。每行同时标出“实测”“结构模型”“预测”或“轨迹统计”。

<a name="bidentity"></a>
## B2　先查分子身份，再决定能否对接

原文材料部分写的是 (−)-薄荷醇，建模部分同时出现 IT9。像检查基因别名一样，先查名称、分子式和立体构型。只对上三个字符并不能说明化学结构一致。下表记录的是本课核对到的文件信息。

| 核对来源 | 分子式或计数 | 建议写进记录 |
| --- | --- | --- |
| [PubChem 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666) | C₁₀H₂₀O | 左旋薄荷醇，有指定立体构型。 |
| [PDB 配体 IT9](https://www.rcsb.org/ligand/IT9) | C₁₀H₁₄O | 字典记录为 (−)-Isopiperitenone。 |
| [归档](https://zenodo.org/records/18472580) `it9.itp` | 10 C，14 H，1 O | `topol.top` 包含这个文件名。 |
| `men.itp` 和 `singleMenthol_IT9.itp` | 各有 10 C，20 H，1 O | 仅数元素不能确认连接方式、手性或实际运行所用文件。 |

### 在自己电脑上核对四个小文件

从仓库根目录按[第一次上机](manuscript.md#orientation)设置 `c` 和 `py`，选择相应终端的命令。

**Windows PowerShell**

```powershell
& $py "$c/scripts/check_labels.py" --fetch
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/check_labels.py" --fetch
```

[核对脚本](../scripts/check_labels.py)验证文件摘要，读取原子名和质量。把 `--fetch` 换成 `--check` 可离线重查。它没有读取大轨迹。

结论先停在“记录之间存在差异”。请核对对应批次的生产输入、拓扑和原子映射。确认前，可复核公开的蛋白曲线。不要据此断言原作者实际模拟了哪一种化合物。

<a name="bdock"></a>
## B3　读结构，记录一次对接需要什么

### 先在结构库中定位，再用 PyMOL 看局部

打开 [9O6G](https://www.rcsb.org/structure/9O6G)，查看小分子表中的配体代码与链。若已安装 PyMOL，在它的命令栏逐行输入下列指令。IT9 只作定位标签。

```text
fetch 9o6g, async=0
select deposited, resn IT9
count_atoms deposited
select rim, byres (polymer.protein within 5 of deposited)
show sticks, deposited or rim
zoom deposited, 9
```

`resn` 按残基名选原子。`byres` 把附近的原子扩展成完整残基。5 Å 是课堂显示范围。若计数为零，检查是否加载正确结构以及残基名是否更新。把对象名、链名和编号写进图注。

### 按论文建立一份对接记录

读[论文的 Molecular docking 段](https://doi.org/10.1038/s41467-026-70759-8)和 [SwissDock 手册](https://www.swissdock.ch/documentation.php)。作者使用 AutoDock Vina，搜索区域包含 W583，边长为 18、18、8 Å，搜索强度为 64。程序尝试许多位置和朝向，按近似评分函数排序。

在记录表分五栏填入配体结构与构型、蛋白与链、盒中心和尺寸、软件版本与搜索参数、输出姿势及分数。原文没有给出可唯一定位的中心三坐标。缺项写“未报告”。若另选中心，标为自己的敏感性分析。

图 4d 的虚线表示可能的接触。距离接近只能提供几何线索。参考 [PyMOL 选择语法](https://pymolwiki.org/index.php/Selection_Algebra)。

<a name="btrace"></a>
## B4　自己读出四条曲线的差别

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --demo first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --demo first
```

![课堂 B　左图为四条自造曲线，虚线标出 20 ns。右图逐条改变取样起点，终点都为 500 ns。](application-b.png)

*课堂 B　左图为四条自造曲线，虚线标出 20 ns。右图逐条改变取样起点，终点都为 500 ns。*

拍两张鱼骨标本照片。把整条鱼平移和旋转到尽量重合，再看每根骨头还偏离多远。把距离平方、取平均、再开方，就是均方根偏差 RMSD 的直觉。这里比较的是蛋白主链的 Cα 原子。必须说明参考帧、拟合原子和测量原子。

打开 `results/applications/B/demo/first/windows.csv`。找 `run=1`、`start_ns=20`。虚构曲线每 1 ns 存一次，保留 481 帧，中位数约 1.975 Å。右图同色的三个点反复使用同一条轨迹。

把“曲线平了，配体一定结合”改写成“在给定参考和时间窗内，蛋白 Cα 偏差变化较小”。要判断配体运动，另查配体坐标与接触记录。

<a name="bfile"></a>
## B5　用作者的表重画补图 S9e

[Source Data 工作簿](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM4_ESM.xlsx)　[补充材料第 9 页](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=9)　[作者的归档清单](https://zenodo.org/records/18472580)

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --fetch
& "$py" "$c/scripts/applications.py" B --check
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --fetch
"$py" "$c/scripts/applications.py" B --check
```

打开文件名含 `70759` 的工作簿，选择 `Figure S9-panel e`。第 1 行写单位，A 列是时间（ns），B 至 E 列是四次模拟的 Cα RMSD（Å）。A2 是 0，A5002 是 500，相邻行差 0.1 ns。

![图解 B5　从第 2 行的 0 ns 起，每行增加 0.1 ns。保留首尾两帧，帧数为 5002 − 202 + 1。](figures/b5.zh-CN.png)

*图解 B5　从第 2 行的 0 ns 起，每行增加 0.1 ns。保留首尾两帧，帧数为 5002 − 202 + 1。*

### 选做原文复算

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" B --run first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --run first
```

去 `results/applications/B/paper/first/`。先比 `backbone.csv` 和工作簿的首尾时间，再对照 `figure.png` 左图与 S9e。要核查 Run 1 从 20 ns 开始的中位数，在副本输入 `=MEDIAN(B202:B5002)`，对照 `windows.csv` 中的 `median_A`。

本课增加了三个窗起点 10、20、50 ns，分别保留 4,901、4,801、4,501 帧。20 ns 取自作者的描述，另两个是敏感性检查。四次模拟各有三行，共十二行。

别把 S9b 当成无符号距离。它有方向。原图把 Men 10 放在 Run 4，工作表 Q1 标为 Run 1。保留两种标注，待查轨迹映射，不直接把 Q 列并入某一组。

<a name="bprotocol"></a>
## B6　另做一轮姿势对照时，怎样留记录？

下面是一项独立的课堂设计，只用公开结构。它回答“重新指定一个明确的起点，预测的姿势怎样变化”。对照表最上方写明配体来源与版本，保留[身份核对](application-docking-md.md#bidentity)的说明。

### 在 SwissDock 里按顺序检查五项

**1　选择程序**　打开 [SwissDock 操作说明](https://www.swissdock.ch/documentation.php)，选择 AutoDock Vina。

**2　准备配体**　使用 [CID 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666) 的立体化学明确的 SMILES。用二维预览逐个对照手性标记。点 Prepare ligand 后记录软件返回的结构。

**3　核对受体**　确认 PDB 条目、组装体和链。记录保留的脂质与水，确认原配体已移出搜索位置。准备后重新核对编号。

**4　界定搜索区域**　在预览里确认盒子覆盖[原文所述位置](application-docking-md.md#bdock)。把中心坐标、尺寸、搜索强度和日期记在同一行。

**5　比较姿势**　如果决定运行自己的对照，保留输入副本和全部返回姿势。先按受体对齐，在同一视角逐个检查姿势。至少选一个与第一名朝向不同的结果，用同一尺度展示。讨论模型对取向的支持程度。

若配体转换丢失立体信息、程序删掉所需链或搜索设置不可用，先停下并记录限制。只把自己实际运行的版本写进方法。研究组未公开的材料不要上传。

<a name="bprotocolmd"></a>
## B7　从论文还原模拟条件

回到[作者的方法](https://doi.org/10.1038/s41467-026-70759-8)，找到 Molecular dynamics 段落和[补充材料](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf)中的系统组成。打开一张空表，每读到一个参数就问“它控制的是哪一件事，能在哪个文件核查？”

| 逐项核对 | 作者报告 | 核查时做什么 |
| --- | --- | --- |
| 模型与环境 | 开放态 8FFO、脂质双层、显式水和盐 | 坐标文件看形状，拓扑看不同分子各有多少份。 |
| 配体初态 | 作者描述水相起始放置 20 个薄荷醇分子 | 另核对原子名、连接、构型和生产输入。保留身份疑点。 |
| 力场与软件 | GROMACS 2024.3，CHARMM36m | 力场给出原子如何相互作用。记录参数文件版本和所含分子。 |
| 控温与控压 | 303 K，1 bar | 核对温度和压力记录。目标值与瞬时读数有别。 |
| 生产阶段 | 0 mV，4 次，每次 500 ns | 为每次单独存参考构象、时间轴和结果。 |

### 为什么四次模拟要画成四条线？

你让四名同学各跟拍一只鱼。把第一段视频的末帧接到另一只鱼的首帧，会凭空出现一次跳跃。四次模拟的总时长可以相加，但不能拼成一次连续运动。每条轨迹中相邻的帧也往往彼此相似。

原作者描述了准备和平衡阶段。本章只教核对已有数据。重建全体系还需生产参数、初始速度或随机种子、匹配的拓扑和边界处理记录。

<a name="bgmx"></a>
## B8　从归档轨迹独立核对 Cα 曲线

[作者 Zenodo 清单](https://zenodo.org/records/18472580)　[补充材料第 18 页](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-70759-8/MediaObjects/41467_2026_70759_MOESM1_ESM.pdf#page=18)　[GROMACS 2024.3 的 rms 说明](https://manual.gromacs.org/2024.3/onlinehelp/gmx-rms.html)

这一步可跳过。需要另装 GROMACS。切换到 WSL2 Bash 后，从同一个仓库根目录重新设置变量。若用自定义虚拟环境，先改 `py`。请先完成 [B5 工作簿检查](#bfile)。下框依次检查环境、已缓存的工作簿和 GROMACS，全部成功才创建目录。若任何一项报错，先停下排查。

**WSL2 Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
d="$c/.local/applications/md"
"$py" "$c/scripts/check_env.py" &&
  "$py" "$c/scripts/applications.py" B --check &&
  gmx --version &&
  mkdir -p "$d"
```

将 `step6.6_equilibration.gro`、`index.ndx`、`step7_run1.xtc` 至 `step7_run4.xtc` 下载到 `$d`。四个 XTC 共约 28.2 GB。对照归档逐个检查 MD5。B10 继续使用这个 Bash 窗口。

```bash
md5sum "$d"/*.xtc "$d"/index.ndx "$d"/*.gro
gmx check -f "$d/step7_run1.xtc"
```

先核对原子顺序、帧数、时间间隔、周期边界和蛋白完整性。作者给的命令引用 TPR 和 TRR，归档中有 GRO 和 XTC。下面用 GRO 作为参考，拟合组和测量组都选 Cα，各原子等权。只有在确认蛋白完整时才按此方式比较。

**WSL2 Bash**

```bash
for i in 1 2 3 4
do
  gmx rms -s "$d/step6.6_equilibration.gro" -f "$d/step7_run$i.xtc" \
    -n "$d/index.ndx" -o "$d/RMSD_run$i.xvg" -tu ns \
    -fit rot+trans -nomw -nopbc || break
done
```

每次在两个提示中都选 C-alpha 组。若跨边界断裂，先用匹配的拓扑验证整分子处理，勿在断裂轨迹上使用 `-nopbc`。这条替代路线未实跑，不承诺与原曲线逐点一致。

<a name="bcompare"></a>
## B9　回到电流曲线，检查结构解释

假设你手里只有一张对接图和一条几乎水平的曲线。审稿人问“这和离子能否通过有什么关系？”先找直接测通道功能的图。一个接触距离和一条蛋白偏差曲线都无法替代电流。

### 按图注把三类数字分开

| 来源 | 照着图注记录 | 核对重点 |
| --- | --- | --- |
| [图 1e](https://www.nature.com/articles/s41467-026-70759-8/figures/1) | 野生型，7 份膜片记录，作者报告 IC₅₀ 为 142.6 µM | 膜片外侧朝向浴液，核对记录模式和浓度单位。 |
| [图 4c](https://www.nature.com/articles/s41467-026-70759-8/figures/4) | W583Q，7 份全细胞记录，IC₅₀ 为 3.70 mM | 图中的虚线是参照曲线。先核实条件是否匹配。 |
| 图 4d 与补图 S9 | 姿势、运动和蛋白偏差 | 不能把距离换算成半数抑制浓度。 |

IC₅₀ 描述某个测量条件下达到一半抑制所需的浓度。3.70 mM 等于 3,700 µM。即使换成同一单位，也要考虑记录方式及通道自身开闭的改变。不能把两个数相除，就宣称某一根氢键贡献了相应倍数的亲和力。

> 交稿时用三句话。电流测量给出功能变化。模型提出一种空间解释。通道开闭或其他相互作用也可能参与，仍需能区分这些解释的对照。

<a name="bwrite"></a>
## B10　把静态结构和时间序列写进同一篇稿

如果已生成四份 XVG，先用文本编辑器检查每个文件的第一列是 ns，第二列是 nm。确认只有两列数值后，在[核对轨迹](application-docking-md.md#bgmx)时使用的同一个 Bash 窗口执行下行。

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" B --run compare --xvg-dir "$d"
```

在 `paper/compare/aligned.csv` 里核对 `delta_A`。脚本把 nm 乘以 10 换成 Å，再按时间点相减。时间对不上会停止。若偏差呈固定比例先查单位，若在某帧突然跳变先查周期边界，再查拟合组和参考结构。

### 示范写法，取自课堂 B

**方法**　我们分别从 10、20 和 50 ns 开始截取四条虚构时间序列，每条保留到 500 ns，按运行编号报告 Cα RMSD 的中位数。三个窗口共享数据。

![图解 B10　课堂模拟每 1 ns 一帧。三段彩条重叠的部分反复用了同一批帧。](figures/b10.zh-CN.png)

*图解 B10　课堂模拟每 1 ns 一帧。三段彩条重叠的部分反复用了同一批帧。*

**结果**　第一次模拟的中位数依次为 1.976、1.975 和 1.987 Å。三个值接近，说明这条曲线的中位数对上述起点选择较不敏感。这个量无法单独判断孔道是否阻塞。

### 把练习发展为自己的文章

先定一个有独立功能数据的公开体系，写下哪种观察会反驳你的结构解释。计划图 1 放实验与结构背景，图 2 放不同姿势，图 3 展示独立轨迹和反例。缺少功能测量，标题限定在模拟的构象行为。试写[三个结果小标题](submission.md#bms)。

[从选题到初稿](manuscript.md)　[A　小分子发现](application-screening.md)　[C　量子化学应用](application-quantum.md)　[写作与投稿](submission.md)
