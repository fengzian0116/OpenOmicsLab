# 验证记录 · Validation record

[中文教程](../README.md) · [English guide](../README.en.md) · [依赖锁 / Lock](../requirements.txt) · [许可 / Licenses](../REFERENCES.md)

## 2026-12-13 · 全书整合 / Book integration

在图解版 `12acccc` 基础上用第二台 Windows 电脑核验。R 4.4.1 通过 [lab.R](../../lab.R) 启动独立的 Python 3.11.18，uv 0.13.13 安装 18 个锁定包。全新测试副本的项目目录含中文和空格。这里是独立复跑，原作者工作站记录保留在下方。

On a second Windows machine, R 4.4.1 launched Python 3.11.18 via [lab.R](../../lab.R) with 18 packages installed by uv 0.13.13. A fresh export of the illustrated chapter at `12acccc` plus the integration changes ran in a path with Chinese characters and spaces. The original workstation record follows below.

| 复核 / Check | 本机结果 / Local result |
|---|---|
| [环境与三课 / Setup and labs](../../docs/setup.md#chemistry) | Windows 中文虚拟环境路径下插件未加载。项目保留中文路径，虚拟环境改用 ASCII 路径后通过。The CPU plugin was missing in a Chinese venv path. An ASCII venv worked with the project path unchanged. |
| [R 独立核对 / R cross-check](../../tests/chemistry.R) | 1 和 4 fs 两组均为 51 个时间点，按 10⁻¹⁰ ps 容差核对。11 条排名中 2 条变动。H₂ 最低点为 0.75 和 0.71 Å。Both time grids matched, two ranks changed and both minima agreed. |
| [进阶 / Advanced](advanced.en.md) | 5 个初态下 4 fs 的最大相对能量偏差均大于 1 fs。两基组 242 个点收敛。三组表格通过校验后重绘。All five paired differences were positive, all 242 points converged and all three redraws passed. |
| [离线测试 / Offline tests](../tests) | 35/35，含同一时间格重复占用、空运行名和 Windows 保留名反例。Covers duplicate frame mapping, empty run names and reserved Windows names. |
| [应用示例 / Workshops](manuscript.en.md) | A、B、C 的 `--demo` 和 11 张卡的 `classroom` 练习均完成。Synthetic examples only. No author-data calculations or external GROMACS run. |
| [网页与 Word / Publishing checks](../../tests/chemistry_docs.py) | 29 个 Markdown 文件，三份 Word 的书签分别为 99、99、198，内嵌图片分别为 20、20、29。核对本地链接、命令、书签目标和图片摘要。Checked local links, commands, bookmark targets and image hashes. External site availability and page rendering were outside this check. |

从根目录按[贡献指南](../../CONTRIBUTING.md)复跑。自动检查与本机使用相同的依赖锁，不取论文附件。Follow the [contributor instructions](../../CONTRIBUTING.md) at the root. The hosted job uses the same dependency lock and skips paper downloads.

## 2026-12-13 · CPU

同一台 AMD Ryzen 9 9950X3D 工作站，16 核、32 线程，物理内存约 125 GiB，WSL 可见约 94 GiB。分别从空虚拟环境安装 18 个锁定发行包并通过 `uv pip check`。Windows 用在线源与本地缓存，WSL 用 PowerShell 下载的 Linux wheel 离线安装。两侧均已具备 Python 3.11.18 与 uv 0.13.13。OpenMM CPU 与 PySCF 各设 1 个计算线程，三课串行。

One AMD Ryzen 9 9950X3D host, 16 cores, 32 threads, about 125 GiB usable RAM and 94 GiB visible in WSL. Each fresh virtual environment passed `uv pip check` with 18 pinned packages. Windows used the index and local cache. WSL used Linux wheels downloaded in PowerShell. Python 3.11.18 and uv 0.13.13 were already available on both systems. OpenMM CPU and PySCF were each set to one compute thread. Labs ran sequentially.

| 平台 / Platform | MD / s | 2D / s | H₂ / s | 总命令 / All labs (s) | 两轮测试 / Test runs (s) | 测试结果 / Passed |
|---|---:|---:|---:|---:|---:|---|
| Windows 11 Pro 10.0.26300 · PowerShell 7.6.9 | 3.22 | 1.14 | 8.94 | 13.39 | 7.44, 6.99 | 6/6, 6/6 |
| WSL2 · Ubuntu 26.04.1 LTS x86-64 · Bash | 1.76 | 0.58 | 2.42 | 4.86 | 5.63, 5.60 | 6/6, 6/6 |

| 资源 / Resources | Windows | WSL2 |
|---|---:|---:|
| 环境文件大小 / Environment files (MiB) | 518 | 628 |
| 默认输出 / Output (KiB) | 443 | 461 |
| 运行三课峰值 / All labs, sampled peak RSS (MiB) | 164 | 193 |
| 测试峰值 / Tests, sampled peak RSS (MiB) | 275 | 307 |

从仓库根目录按教程安装并设置变量后执行下列命令。首行计算，第二行独立验算，重复第二行即可复查。测试在独立临时目录生成输出。计时含 Python 启动，不含安装。用 psutil 约每 25 ms 累加父子进程常驻内存，可能重复计算共享页或漏掉瞬时峰值。两个环境的测试有时间重叠，缓存和磁盘不同，请勿用此表评判平台速度。

After following the guide to set up the environment and variables, run these commands from the repository root. Repeat the second command for another independent check in a new temporary directory. Wall time includes Python startup and excludes installation. Summing process-tree RSS with psutil roughly every 25 ms can count shared pages twice or miss short peaks. Runs overlapped across environments with different caches and storage. Avoid using these timings to rank platforms.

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

## 结果追溯 · Trace a result

| 图 / Figure | 原始数据与计算 / Data and calculation | Windows | WSL2 |
|---|---|---:|---:|
| [1](md.png) · [MD](../scripts/md.py) | `md/dt1.csv` · max abs(E − E₀) / K₀ | 3.2127 × 10⁻⁶ | 3.1960 × 10⁻⁶ |
| 1 | `md/dt4.csv` · max abs(E − E₀) / K₀ | 5.2898 × 10⁻⁵ | 5.2814 × 10⁻⁵ |
| 1 | 平均温度 / Mean temperature (K), 1 fs / 4 fs | 114.3073 / 114.3066 | 114.3073 / 114.3066 |
| [2](similarity.png) · [RDKit](../scripts/similarity.py) | `similarity/ranking.csv` · butanol, radius 2 / 1 | 0.583333 / 0.875 | 0.583333 / 0.875 |
| [3](h2.png) · [RHF](../scripts/h2.py) | `h2/single.csv` · E(0.74 Å), Eₕ | −1.1167593074 | −1.1167593074 |
| 3 | `h2/coarse.csv`, `h2/fine.csv` · minimum (Å) | 0.75 / 0.71 | 0.75 / 0.71 |

以上路径从 `results/` 起算。展示图取自 Windows 默认参数输出。额外对照在两个平台都跑过，2 fs 最大相对偏差约 1.3 × 10⁻⁵，128 位时两种半径间 6 项变位，6-31G 细网格最低点为 0.73 Å。

Paths start at `results/`. Figures come from the Windows default parameters. Both systems also gave a peak fractional change near 1.3 × 10⁻⁵ at 2 fs, six rank changes between radii at 128 bits, and a 6-31G fine minimum at 0.73 Å.

## 为什么这样验算 · Why these checks

- **MD** · 同初态比较用 10⁻⁶ nm 和 10⁻⁴ kJ/mol 容纳 CPU 精度与加和顺序差异。以初始动能归一化，防止总能量接近零时放大噪声。1% 偏差上限和 0.25–3 倍目标温度仅用于发现严重异常，远宽于这里观测到的波动。它们不能证明收敛。

  Initial-state tolerances of 10⁻⁶ nm and 10⁻⁴ kJ/mol allow for CPU precision and summation order. Scaling by initial kinetic energy avoids division by a near-zero total energy. The 1% excursion limit and 0.25–3 times the target temperature are broad failure alarms well outside the observed fluctuations. They cannot establish convergence.

- **2D** · 行数、身份、排序和自匹配可精确核对。相似度是小整数之比，10⁻¹² 足以容纳双精度舍入。

  Counts, identities, order and self-match are exact checks. A tolerance of 10⁻¹² accommodates double-precision rounding of small integer ratios.

- **H₂** · 以 10⁻⁷ Eₕ 比对单点，留出大于 10⁻¹⁰ Eₕ SCF 阈值的跨平台余量。相对能量允许 0.001 kJ/mol，涵盖参考能量和换算因子的舍入，远小于粗网格最低点与共同零点的差值。

  The 10⁻⁷ Eₕ single-point tolerance leaves margin beyond the 10⁻¹⁰ Eₕ SCF threshold. The 0.001 kJ/mol relative-energy tolerance covers rounding of the reference and conversion factor and stays far below the coarse minimum's offset from zero.

[测试](../tests/test_quick.py)同时确认 8 条错误命令以非零状态退出，包括截断等于半盒长、NaN 盒长、步长为零、查询重复项、表头损坏、指纹位数为零、错误单位和负键长。另用构造值验证跨边界重叠、过大能量偏差、边界最低点和 SCF 失败。未验证 macOS、独立 Linux、GPU、WSL 在线安装或长时模拟。

[Tests](../tests/test_quick.py) require nonzero exits for eight cases covering a cutoff at half the box, NaN box length, zero step, duplicate query, broken header, zero bits, wrong units and negative bond length. Synthetic cases exercise cross-boundary overlap, excessive energy change, a boundary minimum and failed SCF. macOS, standalone Linux, GPU, online dependency installation in WSL and long trajectories remain untested.

## 进阶复核 · Advanced replication

2026-12-13 · [入门自检 / First plot](first.md) · [进阶 / Advanced](advanced.en.md) · [预先方案 / Plan](study-plan.md) · [结课 / Capstone](capstone.en.md)

同一台机器上再建两套空环境并同步相同版本锁。下面是测试程序自身报告的秒数，不含启动外层解释器的时间。每轮先运行原有六项快速测试，再运行六项进阶测试。与上表相比计时范围不同。已用两种终端分别运行自检、单课、总命令与重绘。示例图 4–6 来自 Windows 输出。

Two more fresh environments used the same lock on the same machine. Below are seconds reported by the test runner itself, excluding outer interpreter startup. Each round ran six quick tests then six advanced tests. These timings have a different scope from the earlier table. Both shells ran preflight, individual studies, the combined command and redraw. Figures 4–6 come from Windows.

| 平台 / Platform | 第一轮 / Round 1 (s) | 第二轮 / Round 2 (s) | 通过 / Passed | Median D (ppm) | Range (ppm) |
|---|---:|---:|---|---:|---:|
| Windows 11 | 6.562 + 15.446 | 6.627 + 15.005 | 12/12 × 2 | 47.27 | 30.61–74.47 |
| WSL2 Ubuntu 26.04 | 4.966 + 11.349 | 5.034 + 11.388 | 12/12 × 2 | 47.16 | 30.66–74.54 |

- **MD** · 两边均有 5/5 个正差值，隔帧后符号改变数为 0。从相同 CSV 复算 R、D 和相邻温度相关时用绝对容差 10⁻¹²，允许浮点加和顺序不同。没有用正差值作为测试通过条件。跨平台比较报告每边实测值，不要求轨迹逐帧相等。

  Both systems gave 5/5 positive differences and zero sign changes after thinning. Recomputing R, D and adjacent temperature correlation from the same CSV uses an absolute tolerance of 10⁻¹² for floating-point arithmetic. A positive effect is not required to pass. Compare observed values across systems without demanding frame identity.

- **2D** · 4 个设置共 44 条排名记录。逐一复算 55 对的并列和翻转，整数计数要求精确相等。固定半径 2 缩至 128 位时，4 项换位、3 对严格翻转。半径 1 下两种位数的完整排序一致。

  The four settings yield 44 ranked records. Counts over 55 pairs per setting are exact. Shortening to 128 bits at radius 2 moves four molecules with three strict reversals. At radius 1 the entire order agrees across lengths.

- **H₂** · 两个基组共 242 个收敛点。10、2、1 pm 的最低点依次为 STO-3G 的 75、71、71 pm 和 6-31G 的 75、73、73 pm。保留 0.001 kJ/mol 的换算容差。迭代上限设为 1 的故障练习非零退出，保留失败点，不出图。

  All 242 points converged at the normal cap. For 10, 2 and 1 pm spacing the minima were 75, 71, 71 pm for STO-3G and 75, 73, 73 pm for 6-31G. The conversion tolerance remains 0.001 kJ/mol. Limiting SCF to one cycle returned nonzero, preserved failed points and produced no plot.

[进阶测试](../tests/test_study.py)还验证在错误目录启动会报错、删去图后能重绘、三份绘图表各被修改时拒绝重绘。摘要用来检测一次运行后文件是否变化。未开展真人学习效果评估，未测平台与时长限制同上。

The [advanced suite](../tests/test_study.py) also checks wrong-directory startup, recreation of missing plots and refusal to redraw after changing any of the three plot tables. Digests detect file changes after a run. No human learning study was conducted. The platform and duration limits above still apply.

## 2026-12-13 · 三篇应用研究课堂演练 / Applied workshops

对[课程代码版本](https://github.com/fengzian0116/OpenOmicsLab/tree/2cd66cd830934ba2ee23ebf881b4e28d21c569fe/05-computational-chemistry)分别从全新目录运行。两端均使用 Python 3.11.18 和本章锁定依赖。从仓库根目录，先按[上机页](manuscript.md#orientation)设定变量。

The [course code revision](https://github.com/fengzian0116/OpenOmicsLab/tree/2cd66cd830934ba2ee23ebf881b4e28d21c569fe/05-computational-chemistry) ran in separate clean directories under Python 3.11.18 with the chapter's locked packages. Set the variables in [your first session](manuscript.en.md#orientation) at the repository root.

**Windows PowerShell**

```powershell
& $py -m unittest discover -s "$c/tests" -p "test_*.py" -v
```

**WSL2 Bash**

```bash
"$py" -m unittest discover -s "$c/tests" -p "test_*.py" -v
```

| 检查 / Check | Windows | WSL2 |
|---|---:|---:|
| 全章离线测试 / All offline tests | 35/35 | 35/35 |
| 其中应用课 / Applied tests included above | 12/12 | 12/12 |
| `--demo first`，各方向 / Tracks A, B and C | 3/3 | 3/3 |

核对两个平台的七份课堂 CSV，最大数值绝对差小于 2 × 10⁻¹⁵。分别解码三组 PNG 后，两端的 RGB 像素一致。文件编码、压缩和摘要可能不同。A 的课堂差值为 28 个百分点，B 的第一次运行在 20 ns 起保留 481 帧，C 的 M1 从 syn 出发约为 0.01844 秒。

Across seven classroom CSV files, the largest absolute numeric difference was below 2 × 10⁻¹⁵. All three pairs of decoded RGB images matched pixel for pixel. Compression and file digests can differ. Cross-checks include a 28 percentage point contrast in A, 481 frames for the first 20 ns cutoff in B and about 0.01844 s for M1 starting from syn in C.

三份作者工作簿只查版本、摘要、列和数据结构。B 另查四份归档文本及其标识。没有运行作者数据的 `--run`、整库筛选、长轨迹分析或论文的电子结构计算。课堂数据不能作为论文结果。

For the three author workbooks we checked versions, digests, columns and data structure. We also inspected identifiers in four small archived text files for B. No paper `--run` analysis, library screen, long trajectory analysis or electronic structure calculation on the paper molecules was executed. Teaching data cannot serve as research findings.
