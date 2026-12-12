# 验证记录 · Validation record

[中文教程](../README.md) · [English guide](../README.en.md) · [依赖锁 / Lock](../requirements.txt) · [许可 / Licenses](../REFERENCES.md)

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
