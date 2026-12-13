# 05 · 计算化学论文实战

[English](README.en.md) · **下载图解版 DOCX**　[中文版 100 页](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.zh-CN.docx)　[English](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.en.docx)　[中英对照版 199 页](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.bilingual.docx)　[教材目录](docs/README.md)

[全书首页](../README.md) · [从 R 启动](../docs/setup.md#chemistry) · [用 R 复算](../docs/guide.md#chemistry) · [Word 版勘误](docs/README.md)

![第五章课堂示例。12 张卡筛到 2 张、四条模拟轨迹、两个方向的能垒。](docs/figures/cover.png)

**这门课的作业是一篇研究论文初稿。** 从[三篇应用论文的任务单](docs/manuscript.md)中选一篇。跟着作者找原始数据，自己画一张图、写一段结果，再用[写作与投稿练习](docs/submission.md)说明自己的研究可以新增什么证据。

[A　虚拟筛选找到 KLHL41 配体 EN10](docs/application-screening.md)　·　[B　分子对接与分子动力学解释薄荷醇对 TRPV5 的作用](docs/application-docking-md.md)　·　[C　量子化学解释构象互变与荧光定量](docs/application-quantum.md)

**第一次上机？** 先按[下方说明](#先跑一次)安装，再运行[课堂示例](docs/manuscript.md#orientation)。没学过统计学或量子化学，可先读[一个点代表什么](docs/foundations.md)和[不用安装软件的读图题](docs/first.md)。[进阶实验](docs/advanced.md)和[短报告](docs/capstone.md)供选做。

**翻到这三页看图**　[第 7 页，筛选与验证](docs/application-screening.md#ahit)　·　[第 17 页，对接与模拟的起点](docs/application-docking-md.md#bpose)　·　[第 27 页，双向能垒](docs/application-quantum.md#cstory)。这里用的是单语版页码。[图解预览与对照版页码](docs/README.md#illustrations)

## 三个可选基础实验

把每张图对应到原始表、生成脚本和软件版本。从图上的一个点追到一行数字，再只改一个条件，看看原结论还站不站得住。以下三个基础实验都能用普通 CPU 完成，任选一课即可。

| 你要回答的问题 | 只改一件事 | 可自行核对的证据 |
|---|---|---|
| [粒子盒](scripts/md.py)的总能量稳吗？ | 积分步长 | 同一时间的能量差和温度 |
| [二维检索](scripts/similarity.py)的第二名稳吗？ | 分子指纹半径 | 去重后的分数、名次和并列 |
| [氢分子](scripts/h2.py)的最低点在哪？ | 键长网格间距 | 两个网格共用零点的能量曲线 |

基础实验使用自建粒子、常见小分子和 H₂。论文课只用自造数据演示，原文复算留给读者选做。[验证记录](docs/validation.md)　[参考资料与许可](REFERENCES.md)

## 先跑一次

若已下载并解压[完整 ZIP](https://github.com/fengzian0116/OpenOmicsLab/archive/refs/heads/main.zip)，跳过克隆，在能看到 `05-computational-chemistry` 目录的**仓库根目录**打开终端。也可用 Git 执行下面两行。两种方式都需要 [uv](https://docs.astral.sh/uv/getting-started/installation/) 来创建环境。

```text
git clone https://github.com/fengzian0116/OpenOmicsLab.git
cd OpenOmicsLab
```

**A · Windows 11 / PowerShell 7**。大多数 Windows 读者只需要这一条路线。下面创建专用 Python 环境，`$py` 是它的解释器路径，开头的 `&` 用来运行它。逐行执行，遇到错误先停下。

Windows 建议将虚拟环境放在纯英文路径。项目路径含中文时，若本机用户数据路径全为英文，把下方 `$venv` 那行换为 `$venv = "$env:LOCALAPPDATA/OpenOmicsLab/venvs/ch05-311"`，否则另选一个英文空目录。后续课程重设 `$py` 时也要用这个位置。[原因和示例](../docs/setup.md#chemistry)。

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
uv venv --python 3.11.18 "$venv"
uv pip sync --python "$py" --only-binary :all: "$c/requirements.txt"
uv pip check --python "$py"
& $py --version
& $py "$c/scripts/check_env.py"
```

**B · WSL2 / Ubuntu 26.04 x86-64**。如果只跑 Windows，请直接跳到下一小节。本机 WSL 访问 PyPI 超时，以下是实测的离线安装办法。两边打开同一个仓库目录。先在 Windows PowerShell 用现有 Python 和 pip 下载 Linux 安装包，不会装进 Windows Python。

```powershell
$c = "05-computational-chemistry"
python -m pip download --dest "$c/.local/linux" --only-binary=:all: --no-deps --python-version 3.11 --implementation cp --abi cp311 --platform manylinux_2_34_x86_64 --platform manylinux_2_28_x86_64 --platform manylinux2014_x86_64 -r "$c/requirements.txt"
```

再在 WSL 的 Bash 中执行。先确认 `uv` 和 Python 3.11.18 可用，下载的安装包不含解释器。WSL 环境放在 Linux 主目录。

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
uv venv --python 3.11.18 "$venv"
uv pip sync --python "$py" --no-index --find-links "$c/.local/linux" --only-binary :all: "$c/requirements.txt"
uv pip check --python "$py"
"$py" --version
"$py" "$c/scripts/check_env.py"
```

本章实测 `Python 3.11.18`。检查器接受 3.11.x，会检查 18 个包的锁定版本、两张教学表和原生库。看到 `READY` 再继续。[主要依赖](requirements.in)已拆出，实际安装用[完整版本锁](requirements.txt)。干净重建时先把 `venv` 变量改成一个新的空目录名，再从设置该变量的那一行开始执行。不要把 `uv pip sync` 指向已有的工作环境。重新打开终端只需重设环境块的前三行变量。

### 一条命令跑三课，再用第二条命令验算

**PowerShell**

```powershell
& $py "$c/scripts/run_all.py"
& $py "$c/tests/test_quick.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/run_all.py"
"$py" "$c/tests/test_quick.py"
```

第一行运行[总脚本](scripts/run_all.py)，不加参数即为快速模式。打开 `05-computational-chemistry/results/`，三个子目录都有 `summary.json` 和 PNG。第二行在临时目录重新计算并[核对结果](tests/test_quick.py)，应看到 `Ran 6 tests` 和 `OK`。首次运行可能花时间建字体缓存。如果提示找不到脚本，先用 `pwd` 检查所在文件夹，再确认本窗口已定义 `c` 和 `py`。

同名输出会被覆盖。每课的练习用 `--out` 指定新目录，保留默认结果。下文路径均相对本章目录，命令仍从仓库根目录执行。

## 1 · 分子动力学怎样发现不稳定？

拍同一颗小球，为什么两本相册一样厚，记录的运动却不一样？先读[从液氩到速度 Verlet](docs/foundations.md#md)，分清程序算一步和相机存一帧。再用[配对和相关](docs/foundations.md#stats)判断独立重复有几个。

**输入与环境。** 用上面环境中的 NumPy 和 OpenMM CPU。脚本在边长 1.80 nm 的立方体里放入 4 × 4 × 4 个中性粒子，每个质量 39.95 Da。每个方向给晶格点最多 0.02 nm 的随机扰动。相对的面彼此相接，隔着盒面的两粒子可能比看起来近。脚本按最近镜像检查所有粒子对，距离不大于 0.9σ 就停止。

粒子间使用 Lennard–Jones 势 `4ε[(σ/r)¹² − (σ/r)⁶]`。σ = 0.34 nm 是势能过零的距离，ε = 1.0 kJ/mol 是势阱深度，r 是粒子间距。相互作用从截断距离的 80% 开始平滑减到零。截断小于半盒长，避免在截断范围内同时遇到同一粒子的多个镜像。

**PowerShell**

```powershell
& $py "$c/scripts/md.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/md.py"
```

| 参数 | 默认值 | 允许值与影响 |
|---|---|---|
| `--box-nm` | 1.80 | 1.70–2.00 nm，粒子数固定，盒越大密度越低 |
| `--cutoff-nm` | 0.84 | ≥ 0.72 nm 且严格小于半盒长 |
| `--dt-fs` | 4 | 2、4、5、10 fs 中选一个，与固定 1 fs 对照 |

先最小化势能以缓解局部挤压。位置与恒温器种子为 731，初速度种子为 732。用 110 K 的 Langevin 中点算法预平衡 1,000 步，每步 1 fs，摩擦系数 5 ps⁻¹。扣除整体平移，把坐标和速度存入 `results/md/start.npz`。两次生产段都从这份初态开始，用速度 Verlet 积分，关掉恒温器，保持粒子数、体积和名义总能量不变（NVE）。这样更容易看出积分造成的能量偏差。

**核对。** 1 ps = 1,000 fs。每 20 fs 写一帧，所以 1 fs 组每 20 步、4 fs 组每 5 步采样。计入起点，`results/md/dt1.csv` 和 `dt4.csv` 应各有 51 行数据。`dt1_nm.npy` 和 `dt4_nm.npy` 是本地轨迹，形状为 51 帧 × 64 粒子 × 3 坐标。CSV 记录时间、平台、步长、间隔、势能、动能、总能量和温度。温度由动能 K 按 `2K/[(3N−3)R]` 计算，R 为摩尔气体常数。

![两条温度曲线几乎重合，4 fs 的总能量波动更大](docs/md.png)

*图 1 · 对应 `results/md/md.png`。左图每个点是当时总能量减去初值，右图是同一时间的动能温度。注意左图纵轴的数量级。*

**读图。** 两组平均温度都约 114.31 K。Windows 上，最大绝对能量偏差除以初始动能分别约为 3.21 × 10⁻⁶ 和 5.29 × 10⁻⁵。能量上下摆动与持续单向漂移要分开看。相邻帧彼此相关，51 帧不能当成 51 次独立实验。1 ps 也不足以判定平衡或长期收敛。坐标跨边界时会折回盒内，不能从这个跳变直接推断粒子瞬移。

**排错与替换。** 如果出现 NaN、无穷大或温度突跳，先查 nm 与 Å 是否混用、最近距离和步长。默认盒长下输入 0.90 nm 的截断会被拒绝。可以在范围内换盒长构造另一种密度，每次只动一个量。

**练习。** 把对照步长改成 2 fs，能量偏差如何变化？

**PowerShell**

```powershell
& $py "$c/scripts/md.py" --dt-fs 2 --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/md.py" --dt-fs 2 --out 05-computational-chemistry/results/extra
```

<details><summary>查看答案</summary>

看 `results/extra/md/summary.json` 中的 `dt2.max_dE_over_K0`。本次约 1.3 × 10⁻⁵，介于 1 fs 和 4 fs 之间。比较的是同一段物理时间内的最大偏差。只看最后一帧可能恰好接近零。

</details>

## 2 · 虚拟筛选基础中，谁和查询分子最像？

两份物种清单共有两种，合起来四种，相似度就是一半。[从物种清单到分子指纹](docs/foundations.md#bits)解释怎样把这个算法用到结构上，以及为什么不同结构会挤到同一个位置。

**想学虚拟筛选？** 做完本课进入[虚拟筛选实习](docs/virtual-screening.md)。用 11 张卡片练习代码、平局处理和共识排名，再读 DockM8 和 G-screen。

**输入与环境。** 这里只学习无靶点的二维相似性检索。用同一环境的 RDKit 打开[手写 CSV](inputs/molecules.csv)。第一列是唯一标识 `id`，第二列是用文本表示连接关系的 `smiles`。查询行 `propanol,CCCO` 表示 1-丙醇。可以先猜猜 1-丁醇和乙醇哪个得分更高。

**PowerShell**

```powershell
& $py "$c/scripts/similarity.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/similarity.py"
```

| 参数 | 默认值 | 允许值与影响 |
|---|---|---|
| `--input` | `inputs/molecules.csv` | 默认随脚本定位。自定义路径从当前目录起算，UTF-8，表头 `id,smiles`，最多 50 行数据 |
| `--query` | `propanol` | 去重后保留的一个 ID，另需至少一种结构 |
| `--radius` | 2 | 1、2 或 3 个键。对照半径为 1，主半径已为 1 时用 2 |
| `--bits` | 2048 | 128、512 或 2048 位。越短越容易让不同特征落在同一位 |

**从 14 行到 11 个分数。** 在 `results/similarity/` 里逐步核对。

1. `all.csv` 保留全部 14 行。`broken` 的 `C1CC` 环没有闭合，进入 `rejected.csv`。把有效结构重新写成规范 SMILES，`CCO` 与 `OCC` 都得到 `CCO`。相同规范字符串只保留首次出现的 `ethanol`，后者标记为 `duplicate`。这里没有合并互变异构体或做脱盐处理。
2. 剩余 12 种结构。平均分子质量（Da）和非氢原子数是用来核对解析的描述符。丙醇一行约为 60.096 Da 和 4 个重原子。这两列不参与打分。
3. Morgan 指纹把原子周围指定键数以内的局部环境编码成位向量。记两者置 1 的位集合为 A、B，Tanimoto 相似度为 `|A∩B| / |A∪B|`，无量纲。查询和自身应为 1，保留这项做阳性检查。再按身份排除自身，防止它占据榜首。不同结构也可能同分，不能删掉所有满分行。
4. `ranking.csv` 中剩 11 行。按原始分数从高到低、同分时按 ID 字母序排列。`butanol` 排第一，7 个共有位除以 12 个并集位，得到 0.58333。`alt_score` 和 `alt_rank` 给出改半径后的对照。

![左侧是去掉查询后的分数分布，右侧乙醇与戊醇交换排名](docs/similarity.png)

*图 2 · 对应 `results/similarity/similarity.png`。左侧柱高之和为 11。右侧交叉线连接同一分子在两种半径下的名次。*

**读图。** 半径从 2 变到 1，乙醇从第 2 到第 3，戊醇从第 3 到第 2。此时丁醇和戊醇都得 0.875，字母顺序决定谁写在前面。二维相似性不考虑受体和空间姿态，无法由此推断对接结果、结合自由能或实验效力。

**排错与替换。** 查询若指向 `ethanol_copy` 会报错，请改用 `first_id`。可另存一份表，替换为自己手写的普通小分子。ID 以小写字母开头，随后仅用小写字母、数字和下划线，总长至多 32。每个 SMILES 不超过 80 字符，不含空白，不能以 `=`、`+`、`-` 或 `@` 开头。解析失败的行会留在日志里。不要导入药物库或真实筛选项目。

**练习。** 保持两个半径不变，只把指纹缩到 128 位。两种半径之间有几个分子换了名次？

**PowerShell**

```powershell
& $py "$c/scripts/similarity.py" --bits 128 --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/similarity.py" --bits 128 --out 05-computational-chemistry/results/extra
```

<details><summary>查看答案</summary>

在 `results/extra/similarity/summary.json` 中，`changed` 从 2 变为 6。榜首仍是丁醇。只核对第一名会漏掉其余变化。短指纹更容易发生位碰撞。

</details>

## 3 · H₂ 的最低能量对应多长的键？

调焦时，多拍几个焦距和换一个物镜解决的是两个问题。[从显微镜调焦到电子结构](docs/foundations.md#qm)先解释轨道、基组和自洽，再教你看两个负数中哪个能量更低。

**输入与环境。** 用同一环境的 PySCF 在 CPU 上把两个氢核放在 `(0,0,0)` 和 `(0,0,r)`，坐标单位 Å，1 Å = 100 pm。电荷为 0，`spin = Nα − Nβ = 0`。两个电子以相反自旋占据同一空间轨道，这就是本例的限制性 Hartree–Fock（RHF）。基组是一组用来展开轨道的函数。先用很小的 STO-3G，在固定核坐标上求一次能量，再改变 r 逐点重复。

**PowerShell**

```powershell
& $py "$c/scripts/h2.py"
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/h2.py"
```

| 参数 | 默认值 | 允许值与影响 |
|---|---|---|
| `--single` | 0.74 | 0.45–1.65 Å，仅改变单点坐标 |
| `--unit` | `Angstrom` | 只接受此拼写。切勿把 nm 数值直接传入 |
| `--step-pm` | 10 | 5、10 或 15 pm，细网格间隔为它的 1/5，扫描范围固定为 45–165 pm |
| `--basis` | `sto-3g` | `sto-3g` 或 `6-31g`，整次计算使用同一基组 |

**核对。** 打开 `results/h2/single.csv`，先看 `converged` 是否为 `True`。自洽场（SCF）迭代更新电子密度直到满足收敛判据，能量阈值设为 10⁻¹⁰ Hartree（Eₕ），最多 50 轮。在 0.74 Å 处，电子能约 −1.831864 Eₕ，核间排斥约 +0.715104 Eₕ。两者相加得到总能量 −1.1167593 Eₕ，不要重复加核排斥。

`coarse.csv` 和 `fine.csv` 各有 13、61 个点，均应收敛。为了在同一纵轴上对比，把细网格最低总能量（约 −1.11750078 Eₕ）当作两个网格共同的零点。每行按 `(E − E最低) × 2625.49964` 得到相对能量（kJ/mol）。[换算因子](REFERENCES.md)来自每 Hartree 的焦耳数和阿伏伽德罗常数。

![氢分子能量曲线及最低点放大图，粗细网格最低点不同](docs/h2.png)

*图 3 · 对应 `results/h2/h2.png`。左图展示完整扫描，右图放大曲线底部。方块是粗网格，圆点是细网格。连线只帮助读图。*

**读图。** 距离很短时核排斥迅速增大。粗网格最低点在 0.75 Å，仍高于共同零点约 3.54 kJ/mol。网格加密后才采到 0.71 Å。程序检查最低点位于区间内部。加密可减少离散误差，但无法消除基组误差。拉到很远时，单个受限行列式难以正确描述两个分离氢原子。这些数值只代表模型的采样点，不能当作实验键长。

**排错与替换。** 若 SCF 失败，先在相应 CSV 中找 `False` 并核对距离和单位。若最低点落在边界，不能据此宣布找到了势阱。可将 `--single` 换成范围内另一个 H₂ 距离，并保持扫描不变。

**练习。** 网格不变，只把基组换成 6-31G。细网格最低点会移动吗？

**PowerShell**

```powershell
& $py "$c/scripts/h2.py" --basis 6-31g --out 05-computational-chemistry/results/extra
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/h2.py" --basis 6-31g --out 05-computational-chemistry/results/extra
```

<details><summary>查看答案</summary>

`results/extra/h2/summary.json` 显示细网格最低点变为 0.73 Å，0.74 Å 的单点总能量约为 −1.1267553 Eₕ。两个基组分别重设了相对能量零点，不能用两条曲线的零点高度判断总能量是否相同。

</details>

## 复盘时留三句话

写下改了哪个参数、在什么文件的哪一列看到了多大变化、这次计算回答不了什么。例如，“把步长从 1 fs 增到 4 fs，`total_kJ_mol` 相对首帧的最大偏差约增到 16 倍。1 ps 的对照还不足以说明长期稳定性。” [实测记录](docs/validation.md)列出了精度、资源和测试边界。

## 章末选做 · 另五篇 2026 年 JCR Q1 期刊论文

[五篇论文的操作手册](docs/papers-2026.md)列出 DOI、分区页码、原始文件、命令、注意事项和误差判读。按 2026 年 6 月发布的 2025 JIF 及所列学科选刊。这里提供局部复现方案，已检查输入并用自造数据测试代码，未运行论文分析。

| 论文与工具 | 读者可以独立核查的部分 |
|---|---|
| [Zhou 等 · Nature Communications](docs/papers-2026.md#liquid) · OpenMM 数据 | 用图 6 的源表拟合四组扩散数据，对照插图斜率参数，识别一行缺失值 |
| [Li 等 · Journal of Cheminformatics](docs/papers-2026.md#bits) · RDKit | 用图 1E 对应的三种长度重建 FreeSolv 词表，逐位核查差异 |
| [Lacour 等 · Journal of Cheminformatics](docs/virtual-screening.md#dockm8) · DockM8 | 核对图 2 的三个文献对照，按表 4 匹配 79 组数据，检查富集倍数和相对富集 |
| [Jung 等 · Journal of Cheminformatics](docs/virtual-screening.md#gscreen) · G-screen | 从表 3 比较三个数据集的整体排序与前 0.1%、1%、5% 表现 |
| [Tancara 等 · Journal of Chemical Theory and Computation](docs/papers-2026.md#lih) · PySCF | 核查图 2 相关工作簿的十个 LiH 参考能。该刊在原子、分子与化学物理类为 Q1，物理化学类为 Q2 |
