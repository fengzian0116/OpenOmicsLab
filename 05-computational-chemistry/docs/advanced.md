# 进阶实验 · 改一个条件，结论还成立吗？

[English](advanced.en.md) · [入门与安装](../README.md) · [结课研究](capstone.md) · [教学来源](teaching-sources.md)

先在纸上写下三个预测。换初态会不会改变步长效应的方向？缩短指纹一定会改变名次吗？两个基组在粗网格上找到相同的最低点，能说明基组无关紧要吗？

## 运行与重绘

使用入门课的专用环境，从仓库根目录执行。只选一个终端。若此前更改过虚拟环境名，请把 `venv` 同步改为你的目录。主实验在普通 CPU 上运行，不需要下载新数据。

**PowerShell**

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
```

**PowerShell**

```powershell
& $py "$c/scripts/study.py" all
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" all
```

要分开跑，可只执行下面任意一节的命令。总命令与单课命令共用 `05-computational-chemistry/results/study/` 下的 `md`、`similarity`、`h2`，重跑会覆盖同名结果。加 `--out 05-computational-chemistry/results/repeat` 可改用另一父目录。每课的 `summary.json` 记录状态、参数、版本及输入、脚本和数据的 SHA-256 摘要。先确认 `status` 为 `complete`，再解读 `plot.csv` 和 `figure.png`。

下面的命令重新计算文件摘要，通过后从绘图表重画三张图。它不重跑模拟。只做了一课时将 `all` 换成对应名称。若出现 `checksum mismatch`，先确认是否换了脚本、编辑过 CSV 或切换了输出目录。保留原文件，在新目录重跑，不要修改摘要来绕过检查。

**PowerShell**

```powershell
& $py "$c/scripts/study.py" all --redraw
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" all --redraw
```

## 1 · 轨迹中的 51 帧能算 51 个独立重复吗？

阅读[先写下的比较方案](study-plan.md)。[计算程序](../scripts/replicates.py)从五个新初态分别出发，各跑 1、2、4 fs 三条轨迹。一个初态内共用位置和速度。时长固定为 1 ps，所以三组分别积分 1,000、500 和 250 步。采样都从 0 开始，相隔 20 fs。

**PowerShell**

```powershell
& $py "$c/scripts/study.py" md
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" md
```

在 `md/101/dt4.csv` 中逐行取 `total_kJ_mol` 与首行之差的绝对值，取最大值并除以第一行 `kinetic_kJ_mol`，记作 R₄。对 `dt1.csv` 重复得到 R₁。`md/plot.csv` 的 D = R₄ − R₁。乘以一百万得到图上的 ppm。种子 101 在 Windows 上约为 50.48 − 3.21 = 47.27 ppm。

![五个初态下步长和能量偏差的关系，以及采样间隔对配对差的影响](study-md.png)

*图 4 · 左侧每条线对应一个初态，右侧每对柱子用同一轨迹分别每 20 和 40 fs 取样。*

`lag1`、`lag2`、`lag4` 的数字代表积分步长。各列都把温度序列的前 50 帧和后 50 帧配对，计算相邻 20 fs 的 Pearson 相关。实测约 0.92–0.97，说明相邻观测很相似。短时趋势也会推高相关，不能用这个数直接换算独立样本量。独立比较单位为 5 个初态。每个初态只贡献一个主差值。

**迁移题。** 采样变疏后，R 和 D 都只能减小吗？

<details><summary>答案与反例</summary>

保留首帧并隔一帧取样，最大值来自原集合的子集，R 只能减小或相等。D 是两个最大相对偏差之差，两者减小的量可能不同。例如 R₄ 从 50 降到 49，R₁ 从 5 降到 2，D 反而从 45 升到 47 ppm。采样变疏也可能漏掉峰值。核对 `D_thin`，并查看[结课报告](capstone.md)的实际对照。

</details>

## 2 · 并列、换位和位碰撞是一回事吗？

[程序](../scripts/representations.py)保持丙醇查询和去重政策不变，交叉比较半径 1、2 和位数 128、2048。将每种设置都与半径 2、2048 位对照。想单独研究位数时，应在相同半径下比较两行。

**PowerShell**

```powershell
& $py "$c/scripts/study.py" similarity
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" similarity
```

- **折叠。** 把 12 种结构的稀疏 Morgan 编号取并集。对每个编号取除以位数的余数，得到位下标。程序还会逐分子核对它与 RDKit 的实际置位集合。`lost` 等于不同编号数减去占用位数。三个编号落到同一位时损失两个区分。这个量不统计重复出现的相同编号，也无法检测稀疏编号生成阶段的碰撞。
- **排序。** 排除查询后 11 种结构共有 11 × 10 / 2 = 55 个无序对。`tied_pairs` 统计同分对，`strict_flips` 仅统计前后都不同分且顺序相反的对。`moved` 数的是按字母处理并列后名次有变化的分子。分母分别为 55、55 和 11。

![四种指纹的折叠损失、同分对、换位数与严格翻转对数](study-similarity.png)

*图 5 · 左图描述当前表示，右图相对同一个基准计数。柱子的单位不同，不能把数量相加。*

在 `similarity/ranks.csv` 找到 `acetone`。半径 2 下缩短指纹时，它的分数从约 0.167 升至 0.273，名次从第 10 到第 7。三个分子被它超过，共四个分子换位。前三名没变。结构检索的顺序变化不代表实验性质发生变化。

**迁移题。** 如果缩短指纹就一定会改变排序，哪两行能推翻这句话？

<details><summary>答案</summary>

比较半径 1 的两行。两种位数下 11 个分子的顺序相同。图中各有 2 个换位的分子，是因为右图的基准用了半径 2。两行汇总计数相同不足以证明排序相同，必须逐一核对 `ranks.csv` 的 ID 与名次。

</details>

## 3 · 相同的粗网格最低点能排除基组效应吗？

[程序](../scripts/grids.py)保持电荷、自旋与 RHF 不变，在 45–165 pm 的每个整数距离点独立求解。每个基组计算 121 点，合计 242 个。由同一张 `h2/points.csv` 每隔 10、2、1 pm 取子集，每组分别为 13、61、121 点。三个网格共享部分点，不能当作三次独立测量。

**PowerShell**

```powershell
& $py "$c/scripts/study.py" h2
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" h2
```

![两个基组在三个网格上的采样最低点及其相对各自参考点的能量](study-h2.png)

*图 6 · 左图的横轴从粗到细，成对的圆点为避免重叠略作水平错开。右图只比较同一基组内相对于 1 pm 网格最低值的能量差。*

两个基组在 10 pm 网格都选中 75 pm。加密到 2 pm 后，STO-3G 为 71 pm，6-31G 为 73 pm。1 pm 网格重现这两个数值。粗网格掩盖了 2 pm 的差异。STO-3G 粗网格最低能量比其参考点高 3.543 kJ/mol，6-31G 约高 0.742 kJ/mol。即使最后两次结果相同，也没检验亚皮米精度、基组极限或实验键长。

**故意制造一次失败。** 正常上限为 50 次 SCF 迭代。下面限制为 1 次，预期返回非零状态。必须选用新的输出位置，重复时请更换末尾目录名。不要接在要求遇错即停的批处理里。

**PowerShell**

```powershell
& $py "$c/scripts/study.py" h2 --max-cycle 1 --out 05-computational-chemistry/results/scf-trial
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/study.py" h2 --max-cycle 1 --out 05-computational-chemistry/results/scf-trial
```

本机在第一个基组发现未收敛点，`results/scf-trial/study/h2/points.csv` 中可见 `False`，`summary.json` 标为 `failed`，不生成图。即使能量数值看起来与成功运行很接近，也应先看收敛状态。回到正常命令复算。

**迁移题。** 把每个粗网格各自的最低点强行归零，会损失什么信息？

<details><summary>答案</summary>

两根非零柱都会消失，无法看出粗网格错过了多少能量。每个基组内固定一个参考，才能量化网格误差。要比较基组在同一几何下的总能量，应回到 `points.csv` 对齐 `pm`，读取 `total_Eh`。

</details>

## 自检

下面的[进阶测试](../tests/test_study.py)在临时目录重算，检查五对初态、排名、能量网格、异常输入、未收敛和改动数据后的重绘拦截。预期为 6 项通过。另见[双平台记录](validation.md)。

**PowerShell**

```powershell
& $py "$c/tests/test_study.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/tests/test_study.py"
```
