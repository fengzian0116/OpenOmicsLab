# 应用论文 C　从构象互变到荧光定量

[English](application-quantum.en.md)　[第五章](../README.md)　[Word 教材](README.md)

[从选题到初稿](manuscript.md)　[A　小分子发现](application-screening.md)　[B　对接与动力学](application-docking-md.md)　[写作与投稿](submission.md)

<a name="cstory"></a>
## C1　为什么同一个分子能分成两份？

[Xu 等，Nature Communications，2026](https://doi.org/10.1038/s41467-026-69109-5)。先看图 1d 和图 3a，再翻到图 4d 与[补充材料第 27 页](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27)。

想象一扇双向弹簧门。两侧各放着一把椅子。哪边坐起来更舒服，会影响那里通常有多少人。门推起来有多费力，影响两边的人交换得多快。读构象论文也要分清“各有多少”和“换得多快”。

有些分子绕单键旋转时受到空间阻碍，可以在不同形态上停留很久。这类由受阻旋转形成的异构体叫阻转异构体。本文把两种相对取向标为 syn 和 anti。先观察作者怎样画出这两种结构，再跟随每个构象在能量图中的位置。

![图解 C1　课堂假设值。横轴表示构象变化。两根箭头都指向同一过渡态，起点不同，能垒就不同。](figures/c1.zh-CN.png)

*图解 C1　课堂假设值。横轴表示构象变化。两根箭头都指向同一过渡态，起点不同，能垒就不同。*

| 读图顺序 | 观察对象 | 写出的研究判断 |
| --- | --- | --- |
| 图 1d–f | 22-NB 与 11-NB 的互变时间和核磁信号 | 受阻旋转怎样影响光谱的时间平均？ |
| 图 3a–c | 11-NB-2DMe 的两种形态及发光 | 能否分开观察它们？ |
| 图 4a、d、g | 已知比例混合物和随时间变化的光谱 | 能否从信号比反推出组成？ |

第一张草图先画两口井和中间一道山脊。标出两个井底之差，再从每个井底分别画一根箭头到山脊。这里要读出三个不同的差值。

<a name="cdft"></a>
## C2　作者为什么需要两种量子化学计算？

先把原子核排在指定位置，问电子在这样的环境里怎样分布。密度泛函理论（DFT）用电子密度来描述基态能量。可以想成把全班每位同学的位置换成一张教室人数密度图。它保留了各处有多少人的信息。实际计算还要近似处理电子间复杂的关联。

分子吸收光后，电子状态可能改变。含时密度泛函理论（TD-DFT）从电子密度随扰动的响应出发，可以估计激发能。分子转动有多慢与吸光后发出什么颜色是两件事，前者要看自由能垒，后者还涉及激发态结构和能量。

| 原文术语 | 初学者可以怎样读 | 需要记录 |
| --- | --- | --- |
| B3LYP | 估算交换与相关能的一套近似 | 实现、版本和计算类型 |
| 6-31G(d,p) | 表示轨道的一组函数 | 是否为同一基组 |
| D3BJ | 对色散作用的修正 | 修正方式和阻尼 |
| S₀、S₁、TS | 基态、第一激发单重态、过渡态 | 不同坐标块各自代表什么 |

读[原文 Computational details](https://doi.org/10.1038/s41467-026-69109-5)。先修课见[基组和轨道](foundations.md#qm)。历史线索可读 [Hohenberg–Kohn](https://doi.org/10.1103/PhysRev.136.B864) 和 [Runge–Gross](https://doi.org/10.1103/PhysRevLett.52.997)。

<a name="ccoords"></a>
## C3　从工作簿取出 20 组坐标

[作者 Supplementary Data 1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM3_ESM.xlsx)　[补图 38](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27)　[终端变量](manuscript.md#orientation)

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" C --fetch
& "$py" "$c/scripts/applications.py" C --check
& "$py" "$c/scripts/applications.py" C --prepare first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" C --fetch
"$py" "$c/scripts/applications.py" C --check
"$py" "$c/scripts/applications.py" C --prepare first
```

打开文件名含 `69109` 的工作簿。四个工作表依次对应 22-NB、11-NB、11-NB-8DMe、11-NB-2DMe。每张表的第 1 行给出结构，第 2 行写电子态，第 5 行开始才是原子。

| 列 | 标签 | 用途 |
| --- | --- | --- |
| A–D、F–I | S₀ syn、S₀ anti | 两个基态端点 |
| K–N | S₀ TS | 候选过渡态 |
| P–S、U–X | S₁ syn、S₁ anti | 激发态几何，另行分析 |

打开 `results/applications/C/prepare/first/`。对照 `22-NB_S0_syn.xyz` 与原表 A–D。文件第一行是原子数，第二行是说明，从第三行开始读元素和三个坐标。前两种分子各有 44 个原子，后两种各有 50 个。

`--prepare` 原样保留坐标数值，不进行单位换算。表头只写 X、Y、Z。启动电子结构计算前应核实长度单位、电荷和多重度。`levels.csv` 是待填写的空表。

<a name="cformula"></a>
## C4　从能垒算出等待时间

从 syn 出发，能垒是过渡态自由能减去 syn 自由能。从 anti 回去时，先换起点。假设 syn、anti 和过渡态的自由能依次为 0、4 和 64 kJ/mol。两侧能垒分别是 64 和 60 kJ/mol。站在较高的井底，到山脊的路就短一点。

### 把单位写在公式旁边

过渡态理论把越过能垒的过程近似成一种速率。令传输系数为 1，Eyring 公式给出 k = (kB × T/h) exp(−ΔG‡/RT)。一阶单向模型中，t½ = ln(2)/k。程序把 kJ/mol 乘 1,000 换成 J/mol，温度用 K。kB 是玻尔兹曼常数，h 是普朗克常数，R 是摩尔气体常数，T 为绝对温度。

**Python**

```python
from math import exp, log
kB, h = 1.380649e-23, 6.62607015e-34
R, T = kB * 6.02214076e23, 298
barrier = (64 - 0) * 1000
k = (kB * T / h) * exp(-barrier / (R * T))
print(round(log(2) / k, 6))
```

在 Python 提示符运行，预期显示 0.018439 秒。把起点 0 改成 4，预期约 0.003670 秒。能垒只相差 4 kJ/mol，指数运算会把等待时间的差距放大。

这些数是单向互变的模型半衰期。双向体系回到平衡的时间还要同时考虑正反速率。发光寿命则属于另一种过程。[IUPAC 过渡态理论](https://goldbook.iupac.org/terms/view/T06470)　[NIST 常数](https://physics.nist.gov/cuu/Constants/)。

<a name="cplot"></a>
## C5　先用自造数据核对图和单位

若仍看到 Python 的 `>>>`，输入 `exit()` 回到终端。按[第一次上机](manuscript.md#orientation)设置 `c` 和 `py` 后执行下方命令。

**Windows PowerShell**

```powershell
& "$py" "$c/scripts/applications.py" C --demo first
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/applications.py" C --demo first
```

![课堂 C　左图为两个方向的自由能垒，右图为单向模型的半衰期。M1–M4 为自造示例。右图纵坐标每跨一个大刻度，时间乘以 10。](application-c.png)

*课堂 C　左图为两个方向的自由能垒，右图为单向模型的半衰期。M1–M4 为自造示例。右图纵坐标每跨一个大刻度，时间乘以 10。*

在 `results/applications/C/demo/first/directions.csv` 里先选 M1。`start` 说明起点。`barrier_kJ_mol` 两行应为 64 和 60。再找 M3，它的 syn 能量更高，从这一侧出发的时间更短。千万别把图的左右位置当作固定名称。

选择 M1 和 M2 的 syn 两行。二者的能垒分别为 64、84 kJ/mol，时间从约 0.0184 秒变为约 59.1 秒。把这一对数写在图注旁边，解释为什么右图要用对数轴。

检查 `minus_0_1_s` 和 `plus_0_1_s`。它们表示把能垒上下移动 0.1 kJ/mol 后重新计算的时间，只用来检查舍入敏感性。

<a name="cdata"></a>
## C6　对照补图 38，逐行重算两种方向

打开[补充材料第 27 页](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=27)。上半页的补表 2 给出势能面极值，下半页的补图 38 才是这道题需要的自由能图。先读图例，再认 syn、anti、TS。注意 11-NB-8DMe 左边标的是 anti。

在 `prepare/first` 内复制 `levels.csv`，副本命名为 `filled.csv`。保留首行和四个分子名，只抄三个能量，不抄半衰期。请同学独立再录一次，逐格核对后再运行。

| 列名 | 应该填写的内容 |
| --- | --- |
| `compound` | 分子名，不能更改大小写 |
| `syn_kJ_mol` | 同一张图里标有 syn 的井底 |
| `anti_kJ_mol` | 标有 anti 的井底，二者之一为 0 |
| `ts_kJ_mol` | 该分子的过渡态相对自由能 |

**Windows PowerShell**

```powershell
$f = "$c/results/applications/C/prepare/first/filled.csv"
& $py "$c/scripts/applications.py" C --run first --levels "$f"
```

**WSL2 Bash**

```bash
f="$c/results/applications/C/prepare/first/filled.csv"
"$py" "$c/scripts/applications.py" C --run first --levels "$f"
```

在 `C/paper/first/directions.csv` 看八行。先选同一时间单位，再与图上的数值对照。作者给 22-NB 从 syn 出发约 186 ns、从 anti 出发约 101 ns。先核对方向，再看舍入和温度。

<a name="cquant"></a>
## C7　原作者的计算与自己的单点检查

[作者的计算细节](https://doi.org/10.1038/s41467-026-69109-5)　[PySCF 的 DFT 用法](https://pyscf.org/user/dft.html)　[过渡态与频率](https://www.faccts.de/docs/orca/6.1/tutorials/react/tsopt.html)

原文用 Gaussian 16 做 B3LYP/6-31G(d,p) 优化、D3BJ 色散修正和频率分析，并用 Shermo 提取 298 K 的自由能，报告零点振动能缩放系数 0.9806。激发态另用 TD-DFT。计算前要查清软件许可和原始输入。

### 只检查固定坐标的一次电子能

以下独立练习只适用于已确认坐标为 Å、体系中性且为闭壳层单重态的情况。把代码存为仓库根目录的 `point.py`。它不会做结构优化或计算自由能。

```python
from pathlib import Path
from pyscf import gto, dft
folder = Path("05-computational-chemistry/results/applications/C/prepare/first")
xyz = (folder / "22-NB_S0_syn.xyz").read_text().splitlines()
assert int(xyz[0]) == len(xyz) - 2
mol = gto.M(atom="\n".join(xyz[2:]), basis="6-31g**", unit="Angstrom",
            charge=0, spin=0)
job = dft.RKS(mol)
job.xc = "b3lyp"
energy = job.kernel()
if not job.converged:
    raise RuntimeError("SCF incomplete")
print("Single point (Eh)", energy)
```

从 PowerShell 输入 `& $py point.py`，或在 Bash 输入 `"$py" point.py`。这里未调用 D3BJ，B3LYP 实现也需另查。请勿把单点能填入 `levels.csv`。此扩展未实跑。

<a name="cenergy"></a>
## C8　怎样从计算输出得到相对自由能？

拿到一份计算日志，先找到结束和收敛信息。若结构优化没有完成，末行的能量也可能看上去很精确。给每个构象单建一行，记录几何、方法、温度、热修正和总自由能的出处。

### 只拿同一套条件的 G 相减

电子能只描述一部分。吉布斯自由能 G 还与温度、分子热运动和熵有关。若热化学软件已给出含修正的总 G，就不要再加一次校正。下例完全虚构。三个值都是同一分子在相同条件下的总 G，单位为哈特里（Eh）。

```python
g = {"syn": -200.000, "anti": -199.998, "TS": -199.974}
factor = 4.3597447222060e-18 * 6.02214076e23 / 1000
zero = min(g["syn"], g["anti"])
for key, value in g.items():
    print(key, round((value - zero) * factor, 3))

print("reverse", round((g["TS"] - g["anti"]) * factor, 3))
```

第一行应为 syn 0.0。另两行为 anti 5.251、TS 68.263，均为 kJ/mol。反向能垒为 63.012 kJ/mol。先相减再舍入。`factor` 结合了每哈特里对应的焦耳数和每摩尔的分子数，再把焦耳换算成千焦。

作者另用 Shermo 做热化学处理。公开坐标本身没有这些自由能。核对版本、频率、低频处理和标准态。参阅 [Shermo 原始论文](https://www.sciencedirect.com/science/article/pii/S2210271X21001080)和 [NIST 能量常数](https://physics.nist.gov/cgi-bin/cuu/Value?hr)。

<a name="cspectrum"></a>
## C9　用荧光信号反推构象比例

读取[图 4](https://www.nature.com/articles/s41467-026-69109-5/figures/4)。作者在乙腈中测量 11-NB-2DMe。syn 与 anti 的特征发射波长分别为 342 nm 与 365 nm。先用已知组成的混合物做校准，再读未知样品。好比用已知浓度的蛋白标准品画标准曲线。图 4d 报告的 R² 为 0.9808，表示这条直线能解释本组标定数据中约 98% 的信号比变动。预测未知样品的误差还得另测。

[补充材料第 46 页](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-69109-5/MediaObjects/41467_2026_69109_MOESM1_ESM.pdf#page=46)给出作者在特定体系的校准式。令 R 为 I₃₆₅ 除以 I₃₄₂，x 为 syn 的百分数。R = 1.49628 − 0.01045 × x。移项得到 x = (1.49628 − R) / 0.01045。这里的 x 范围是 0 到 100。

![图解 C9　按作者的校准式绘线。用假设读数 0.97378 水平找到直线，再向下读出 syn 占比。](figures/c9.zh-CN.png)

*图解 C9　按作者的校准式绘线。用假设读数 0.97378 水平找到直线，再向下读出 syn 占比。*

**Python**

```python
def syn_percent(ratio):
    value = (1.49628 - ratio) / 0.01045
    if not 0 <= value <= 100:
        raise ValueError("Outside the calibration range")
    return value

print(round(syn_percent(0.97378), 2))
```

0.97378 是课堂假设值，输出应为 50.0。若读者选做论文对照，可在补表 4a 任选一行，把信号比代入，并与同一时刻的 syn 比例对照。超出范围就记录异常。不得把 103% 直接截成 100%。

信号比解答组成问题。要讨论两种构象各有多少质量，还要用浓度和体积。换溶剂、化合物或仪器条件，应重新检查标准曲线和适用范围。

<a name="cpredict"></a>
## C10　留出三瓶样品检验预测

一把尺子画得很直，能说明它量得准吗？若起点印歪了，所有读数都偏高。标定曲线也一样。除了看拟合优度 R²，还要试着预测一批未参与拟合的样品。下面用另一套完全自造的直线演练。

### 先固定公式，再看样品瓶上的答案

假设上一批给出的关系是 R = 1.50 − 0.01 × x，x 为 syn 百分数。本次先录入未知样品的信号比，运行到第一次 `print`。存好预测后再打开标签，输入余下代码。

```python
ratios = [1.28, 1.03, 0.67]
predicted = [round((1.50 - r) / 0.01, 4) for r in ratios]
print(predicted)
known = [20, 50, 80]
errors = [p - x for p, x in zip(predicted, known, strict=True)]
print(errors)
print(round(sum(abs(e) for e in errors) / len(errors), 2))
```

![图解 C10　另设的课堂样品。向左表示低估，向右表示高估。先看每一瓶，再算平均误差。](figures/c10.zh-CN.png)

*图解 C10　另设的课堂样品。向左表示低估，向右表示高估。先看每一瓶，再算平均误差。*

预测为 22%、47%、83%。逐瓶做“预测减已知”，得到 +2、−3、+3 个百分点。正负相抵后，平均偏差约 +0.67。把误差都换成绝对值再平均，得到 2.67 个百分点。这一行更能反映一瓶样品通常偏离多少。

三瓶样品只够练算法。正式稿要交代标定范围、独立批次、重复测量和未能判读的样品。用同一瓶反复读三次，不能表示三个独立批次。

<a name="cwrite"></a>
## C11　把计算和实验写成同一个论证

### 从一段错误的推论开始

“能垒高，所以样品一定更亮。”这句话跨过了两步。高互变能垒只能帮助解释两种构象为什么可能在测量期间保持分离。亮度还取决于有多少分子吸收了光、激发后有多少能量以发光方式释放。

| 拟放进正文的图 | 需要什么证据 | 哪一种异常值得追查 |
| --- | --- | --- |
| 图 1　分离可行性 | 两个端点、过渡态和方向能垒 | 极小值有明显虚频，或过渡态振动方向不对 |
| 图 2　光谱归属 | 分开的构象、吸收和发射光谱 | 峰重叠、浓度依赖或杂质 |
| 图 3　组成随时间改变 | 独立标定系列和留出的已知混合物 | 相同比例在另一批次发生系统偏移 |

重新做计算时，极小值应检查有无实质性虚频。候选过渡态需确认有一个符合目标运动的虚频，并检查反应路径是否连到预期两端。仅有 XYZ 坐标无法完成这些验证。

### 结果段课堂示例

在 298 K 的课堂单向模型中，M1 的两个方向分别约为 18.4 和 3.67 毫秒。该差异来自不同的起点自由能。要把构象互变与发光变化联系起来，还需同条件下的光谱和独立标定。

写作时分别标注作者报告、本人复算和独立测量。先完成[讨论练习](submission.md#cms)，再[起草原创研究](submission.md#original)。

[从选题到初稿](manuscript.md)　[A　小分子发现](application-screening.md)　[B　对接与动力学](application-docking-md.md)　[写作与投稿](submission.md)
