# 章末选做 · 把 五篇 2026 年论文拆成能核查的问题

[English](papers-2026.en.md) · [第五章](../README.md) · [先修课](foundations.md) · [输入脚本](../scripts/paper_inputs.py) · [计算脚本](../scripts/papers_2026.py) · [自造数据测试](../tests/test_papers_2026.py)

第一次读论文，先把范围缩到“一张图里的一条线”。下面是五份**局部复现方案**。编写时核对了原文、上游文件、哈希和输入结构，仅用自造数据测试计算逻辑。没有用论文数据拟合、生成指纹或求能量。文中引自作者文件的数值是待核对的参照。

## 选哪一篇？

| 起点 | 正式在线日期与目标 | 期刊及 JIF 分区，链接指向分区表页码 |
|---|---|---|
| [能看懂折线图](#liquid) | 2026-04-09 · Zhou 等，[图 6 的斜率](https://doi.org/10.1038/s41467-026-71210-8) | Nature Communications · [Multidisciplinary Sciences，Q1，第 655 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655) |
| [做过指纹课](#bits) | 2026-03-02 · Li 等，[图 1E 对应的 FreeSolv 词表](https://doi.org/10.1186/s13321-026-01170-0) | Journal of Cheminformatics · [Chemistry, Multidisciplinary，Q1，第 118 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [想复核虚拟筛选](virtual-screening.md#dockm8) | 2026-09-18 · Lacour 等，[DockM8 图 2 文献基线](https://doi.org/10.1186/s13321-026-01287-2) | Journal of Cheminformatics · [Chemistry, Multidisciplinary，Q1，第 118 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [想比较榜首表现](virtual-screening.md#gscreen) | 2026-09-16 · Jung 等，[G-screen 表 3](https://doi.org/10.1186/s13321-026-01297-0) | Journal of Cheminformatics · [Chemistry, Multidisciplinary，Q1，第 118 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=118) |
| [做过 H₂ 扫描](#lih) | 2026-06-15 · Tancara 等，[图 2 的 LiH 参考能](https://doi.org/10.1021/acs.jctc.6c00197) | Journal of Chemical Theory and Computation · [Physics, Atomic, Molecular & Chemical，Q1，第 757 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=757)，另见 [Chemistry, Physical，Q2，第 125 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=125) |

**怎样自己查分区？** 论文按出版商首次正式在线日期选。期刊按 [Clarivate 2026 年发布的 JCR](https://clarivate.com/news/clarivate-releases-journal-citation-reports-2026/) 查，指标年为 **2025**。2026-12-13 核对了 [UEFISCDI 公布的分学科表](https://uefiscdi.gov.ro/scientometrie-reviste)。若浏览器没有跳到指定页，搜索期刊全名和学科，读 `JIF Quartile` 一列。旁边的 `AIS Quartile` 是另一个指标。Q1 在这里指该期刊在所列学科的分区，JCTC 在物理化学类为 Q2，选读 LiH 时请注意学科。

**虚拟筛选的两篇论文放在[独立实习课](virtual-screening.md)。** 先做不需要论文数据的 11 张卡片练习，文末两节给出 `dockm8` 和 `gscreen` 的输入、代码和判读方法。下方三节是液体、分子指纹与 LiH。

## 先完成不需要论文数据的自测

按[安装步骤](../README.md)准备 Python 环境。在仓库根目录执行对应的一组命令。这里只需要原有依赖，选做题不用登录、API 密钥、Excel、GPU 或量子计算机。

**Windows · PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_papers_2026.py" -v
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_papers_2026.py" -v
```

预期五项测试显示 `OK`。测试包括损坏文件、对数拟合和缺失行、位数相同但集合不同、两组人造能级、模拟能量表的误差核算。Windows 和 WSL2 均通过。下面每节的命令分两个阶段。

1. **准备。** `--fetch` 只获取该题的固定版本数据到本章 `.local/papers-2026/`，核对 SHA-256 和表结构。`--check` 完全离线重查。只想读方法或检查文件，到这里就停。折叠框里的计算命令可以留到以后。
2. **计算。** 读者自己选做 `--run first`，结果写到本章 `results/papers-2026/任务名/first/`，任务名取命令里的 `liquid`、`bits` 或 `lih`。重做请换成 `--run second`。读 `summary.json` 的 `status`、软件版本和输入摘要。`complete` 只表示流程结束，结论取决于对照表。

网络受限时，可从下面的原始链接下载同名文件放入缓存，保持原始字节不变，再执行 `--check`。不要把 GitHub 网页另存成 CSV。摘要不符时保留原件，核对是否下载了登录页、改过换行或换了版本。脚本只读取数据，不运行上游代码。仓库不附作者数据、论文插图或第三方脚本。引用与再使用遵循各原始来源的条款。

<a name="liquid"></a>
## A · 温度变化时，扩散为什么慢了？

Zhou 等，[*Configurational entropy and Adam-Gibbs relation for quantum liquids*](https://doi.org/10.1038/s41467-026-71210-8) · [图 6](https://www.nature.com/articles/s41467-026-71210-8/figures/6) · [出版商 Source Data 压缩包](https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-026-71210-8/MediaObjects/41467_2026_71210_MOESM3_ESM.zip)

**能做到哪一步？** 论文用 OpenMM 研究由两类粒子组成的液体。我们从作者已经汇总的扩散系数出发，按公式 35 拟合图 6 主图并与插图里的参数 A 对照。教材的 64 粒子盒没有这份液体的组成和状态点。这一步不能检验作者怎样生成轨迹、估计熵或处理原子核的量子效应。

**来历和用途。** [Adam 和 Gibbs 在 1965 年](https://doi.org/10.1063/1.1696442)研究玻璃形成液体中分子集体重排与温度的关系。扩散系数 D 描述粒子长时间分散的快慢。构型熵描述有多少可访问的不同排布。论文考察两者能否用一个指数关系联系起来。输入表已给出 `x = N/(T S_conf)`，采用作者的约化单位，不要再除一次温度或粒子数。

**给初学者。** 想象一群人挤在教室里换座位。空位越难找，换座往往越需要多人一起挪。这个比喻帮助理解“可供重排的选择”和“移动快慢”可能有关。作者给出四组不同量子参数的模拟。先在同一组内比较，别把四个班混成一个班。散点沿线排列只能说明这个模型能描述一部分规律，无法单凭线条认定原因。

**为什么取对数？** 假设每向右一步，D 从 100 降到 10 再降到 1。原值先少 90、再少 9，但每一步都缩小十倍。取自然对数 ln 后，每步都减少约 2.303。于是可以写成 `ln(D) = b − A x`。直线的斜率是 `−A`。采用[最小二乘法](https://www.york.ac.uk/depts/maths/histstat/legendre.pdf)，也就是选择让所有竖直偏差平方和最小的直线。这里在对数空间给每个有效温度点相同权重。一个残差就是这个点的观测对数值减去线给出的值。

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" liquid --fetch
& $py "$c/scripts/papers_2026.py" liquid --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" liquid --fetch
"$py" "$c/scripts/papers_2026.py" liquid --check
```

**先看表。** 打开压缩包内 `SourceData_Fig6.csv`。第一行以 `#` 开头，第二行才是列名。`panel=main` 的 `D_A` 是 A 类粒子的扩散系数。`panel=inset` 的 `A` 是拟合参数。两者含义不同。`h_c` 组 `T=0.498869` 的 `D_A` 为 `nan`。零值无法取对数，作者的 `ln_D_fit` 又属于模型输出。把拟合值填回去相当于拿答案改考卷。脚本只记录并排除这一个缺失观测，其他异常会让程序停止。

<details><summary>以后实际拟合时再展开 · 计算和判读</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" liquid --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" liquid --run first
```

1. 进 `liquid/first/` 检查 `points.csv`。按 `classical、h_a、h_b、h_c` 顺序应有 10、14、12、7 个有效点，共 43 个。先对照温度和分组，确认没有用插图行拟合。
2. `fits.csv` 给出 `A`、`A_inset` 和两者之差 `delta_A`。作者插图表中经典组参照值为 1.942662。用 `A − A_inset` 核对符号，报告四组差值和最大绝对差，不要把参照抄成自己的结果。
3. `figure.png` 左边是自然对数尺度的直线，右边是残差。若残差随 x 呈弧形，直线可能漏掉系统变化。若斜率差约 2.303 倍，检查是否误用了十进对数。再查输入精度、点的范围和权重。论文未提供的拟合细节应标为未知，不能为贴合结果事后删点。
4. 延伸题可以单独标记“去掉每组最左一点”的敏感性分析。先保存主分析。若结论随单点改变，就报告依赖性。不同温度的点不能当作同温度的独立重复。

</details>

<a name="bits"></a>
## B · 分子词表里究竟亮了哪些位？

Li 等，[*Collision-free morgan fingerprints: a principled approach to enhance machine learning performance and interpretability in chemistry*](https://doi.org/10.1186/s13321-026-01170-0) · [作者词表与输入，固定提交 dea2dbb](https://github.com/Shifa-Zhong/CF-MF-project/tree/dea2dbb6c18fd3f3898fb80897b97245d3dc96d6/vocab) · [生成逻辑](https://github.com/Shifa-Zhong/CF-MF-project/blob/dea2dbb6c18fd3f3898fb80897b97245d3dc96d6/vocab/vocab.ipynb)

**来历和用途。** [Morgan 邻域指纹](foundations.md#bits)把局部结构映射到有限个下标。作者让长度随数据集和半径变化。图 1E 报告的长度可以当作输入，重建其中一个数据集的折叠词表。我们核查的是该长度下**哪些下标被占用**。没有重新寻找最小长度、复绘全图、计算图 1B 碰撞率或训练论文模型。

**给初学者。** 两份野外样方记录都说有三种植物。第一份写松、杉、蕨，第二份写松、杉、苔。只比较“3 对 3”，就漏掉了旧物种消失和新物种出现。这里也要逐个比较下标。还有一个细节，两个名字贴在同一个抽屉外面，抽屉只亮一次。因此下标集合与作者相同，也无法单凭这一点证明所有结构都没有碰撞。

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" bits --fetch
& $py "$c/scripts/papers_2026.py" bits --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" bits --fetch
"$py" "$c/scripts/papers_2026.py" bits --check
```

**先看文件。** `vocab/freesolv.csv` 有 642 行分子记录。仅使用 `smiles`，保留原行，不对实验值建模。另三个文件是 `vocab/vocabularies/freesolv_CF-MF_r{1,2,3}_vocab.json`。作者文件的 `metadata` 提供下表中的参照。

| 半径，按键计 | 作者设定位数 | 作者文件中不同的折叠下标数 |
|---|---:|---:|
| 1 | 1,030 | 472 |
| 2 | 5,380 | 1,582 |
| 3 | 10,840 | 2,758 |

<details><summary>以后实际重建时再展开 · 计算和判读</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" bits --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" bits --run first
```

1. 脚本用 [RDKit Morgan 生成器](https://www.rdkit.org/docs/cppapi/namespaceRDKit_1_1MorganFingerprint.html)，关闭手性编码，按各半径对应的位数取每行亮位，再求全集的并集。作者保存的 `fragments` 的键是本题参照。不要拿后续重排的 `bit_position` 或未折叠的长整数来比。
2. 在 `bits/first/vocabulary.csv` 读 `missing` 和 `extra`。前者是作者有而自己没有的下标数，后者方向相反。两者都为 0 才是同一集合。`indices_r1.txt` 等保存从 0 起算的实际下标。`utilization` 是占用下标数除以总位数。
3. 对不上时先查数据集版本、SMILES 是否被表格软件改写、半径和位数是否搭错，再查手性、氢处理和 RDKit 版本。遇到解析失败，按报错行号核对原文，避免静默丢行。输入顺序改变不会改变集合并集。
4. 想看碰撞机制，回到[进阶课的自造分子](advanced.md)，对比折叠前后不同编号数。这个统计量的分母与位利用率不同。仅凭词表对齐也无法判断模型预测是否改善。

</details>

<a name="lih"></a>
## C · 两条都叫“精确能量”的曲线一定相同吗？

Tancara 等，[*Counterdiabatic ADAPT-VQE for Molecular Simulation*](https://doi.org/10.1021/acs.jctc.6c00197) · [开放全文及图 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13374034/#fig2) · [作者 LiH 工作簿，固定提交 2ec51e4](https://github.com/jervaal/cd-adapt-vqe/tree/2ec51e49e0c430626b0e037dd4b5ea64346f6709/cd_adapt_vqe/data/LiH) · [参考求解器](https://github.com/jervaal/cd-adapt-vqe/blob/2ec51e49e0c430626b0e037dd4b5ea64346f6709/cd_adapt_vqe/cd_adapt_vqe/solver.py)

**来历和用途。** 论文把引导量子态变化的反绝热思路用于逐步选取算符的变分算法，用精确对角化作比较基准。这里延续[第三课的轨道和组态](foundations.md#qm)，只用 PySCF 检查图 2 相关的 `l=1` 公开表中十个距离的参考能和误差列。这里只读作者已有的近似能量，不生成量子线路，也不重做算法性能比较。

**给初学者。** 在五间双人宿舍里给四个人安排房间。最便宜的四人方案和“从零人到十人都允许时”的最低总费用，回答两个不同问题。指定四人相当于固定中性 LiH 的四个电子。只指定五个空间轨道会给出十个自旋轨道，仍需说明允许几名电子。即使两个最低值恰好相等，也不能据此认定两种约束等价。

**为什么做两列？** 论文描述四电子、五空间轨道。作者仓库 `exact_energy()` 取映射后矩阵的最低本征值，该函数没有显式筛选四电子。这里并列核查中性子空间及同一轨道空间各电子数的最低值，避免预先断定它们一致或不同。各电子数都用中性体系同一套轨道和核排斥常数，不能把这些行解读为分别优化过的离子曲线。

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" lih --fetch
& $py "$c/scripts/papers_2026.py" lih --check
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" lih --fetch
"$py" "$c/scripts/papers_2026.py" lih --check
```

**先看表。** `LiH_CD_ADAPT_Curva_Disociacion_l1.xlsx` 首张表 A 至 E 列依次为距离 Å、量子位数、参考总能量、近似总能量和绝对误差。后三列用 Hartree，写作 Ha 或 Eₕ。保留表中 0.8–1.8 Å 的十个原始距离，不用图上目测的整数刻度。下载时选择上面的文件，留意目录里另有二阶文件。

<details><summary>以后实际计算时再展开 · 计算和判读</summary>

**Windows · PowerShell**

```powershell
& $py "$c/scripts/papers_2026.py" lih --run first
```

**WSL2 · Bash**

```bash
"$py" "$c/scripts/papers_2026.py" lih --run first
```

1. 在每个距离放置 Li 和 H，使用中性、`spin=0`、STO-3G 的 RHF 轨道，取前五个空间轨道，不冻结占据轨道。用 [CASCI 接口](https://pyscf.org/user/mcscf.html)得到单电子项、双电子项与常数。常数已经含核排斥能，不能重复加。
2. 对固定电子数 N，按最小绝对自旋投影分配 α、β 数目。自旋无关的哈密顿量允许这样覆盖各自旋多重态的代表分量。用 [PySCF FCI](https://pyscf.org/pyscf_api_docs/pyscf.fci.html)求各子空间最低能量。只要某点不收敛就停止。这里的“全”只相对于选定轨道空间成立。
3. 读 `lih/first/energy.csv`。先核对 `error_check_Eh = |D − C| − E` 是否仅有舍入差。此处 C、D、E 是 Excel 列名。再分别对 `delta_neutral_Eh` 和 `delta_lowest_Eh` 取绝对值、找最大值并记下对应距离。`lowest_N` 记录达到最低值的一个电子数。
4. `figure.png` 左图曲线可能重叠，右图放大与参考值的差。若只有跨电子数的结果更接近，先记录差异并检查粒子数限制。若两列都偏离，核查 Å 与 bohr、核排斥项、活性轨道顺序和收敛。不能用精确列自洽证明近似算法正确。

</details>

## 交一页复核笔记

每题只写四行。没有运行就写“未计算”。

- 我核查了哪篇论文、哪个图或表、哪些行，数据版本是什么？
- 我用什么方法、单位和纳入规则？什么情况会让比较失败？
- 我的计算值、作者参照、差值分别是多少？最明显的偏离在哪里？
- 哪部分还没验证？另一位读者要重做这一小步，需要哪条命令、哪份输入和哪个版本？

[返回第五章](../README.md) · [原有三课的验证记录](validation.md)
