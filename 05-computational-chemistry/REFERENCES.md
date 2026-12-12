# 资料与许可 · Sources and licenses

[12 个教学仓库与本章练习的对应关系 / 12 teaching repositories mapped to exercises](docs/teaching-sources.md)

方法史与初学者讲解 / Method history and foundations · [中文](docs/foundations.md) · [English](docs/foundations.en.md)

2026 年论文、JCR 分区与作者数据版本 / Papers, JCR categories and data revisions · [中文](docs/papers-2026.md) · [English](docs/papers-2026.en.md) · [URL 与 SHA-256 / Source manifest](scripts/paper_inputs.py)

虚拟筛选的排名指标与论文复核 / Virtual screening, ranking metrics and paper checks · [中文](docs/virtual-screening.md) · [English](docs/virtual-screening.en.md)

[中文教程](README.md) · [English guide](README.en.md) · [验证记录 / Validation](docs/validation.md)

查阅日期 / Accessed 2026-12-13. 版本以[依赖锁](requirements.txt)和已安装发行包的元数据为准。在线手册可能随版本更新。

Versions refer to the [locked distributions](requirements.txt) and their metadata. Online manuals can change.

## 方法与常数 · Methods and constants

| 用途 / Use | 参考 / Source | 对应内容 / What it supports |
|---|---|---|
| 惰性粒子盒 / Inert box | Eastman et al. (2024), [OpenMM 8](https://pubmed.ncbi.nlm.nih.gov/38154096/) (10.1021/acs.jpcb.3c06662) · [Units](https://docs.openmm.org/latest/userguide/theory/01_introduction.html) · [Forces](https://docs.openmm.org/latest/userguide/theory/02_standard_forces.html) · [Integrators](https://docs.openmm.org/latest/userguide/theory/04_integrators.html) | 单位、非键作用、积分 / Units, nonbonded forces, integration |
| 分子指纹 / Fingerprints | Rogers & Hahn (2010), [Extended-Connectivity Fingerprints](https://pubmed.ncbi.nlm.nih.gov/20426451/) (10.1021/ci100050t) · [RDKit in Python](https://www.rdkit.org/docs/GettingStartedInPython.html) · [RDKit Book](https://www.rdkit.org/docs/RDKit_Book.html) | 圆形邻域、相似性、SMILES 解析 / Circular neighborhoods, similarity, SMILES parsing |
| 电子结构 / Electronic structure | Roothaan (1951), [New Developments in Molecular Orbital Theory](https://doi.org/10.1103/RevModPhys.23.69) · Sun et al. (2020), [PySCF](https://pubmed.ncbi.nlm.nih.gov/32668948/) (10.1063/5.0006074) · [Geometry](https://pyscf.org/user/gto.html) · [SCF](https://pyscf.org/user/scf.html) | 基组展开、自旋、RHF 和收敛 / Basis expansion, spin, RHF and convergence |
| 能量换算 / Conversion | NIST [Hartree energy, CODATA 2022](https://physics.nist.gov/cuu/Constants/Table/allascii.txt) · [SI definitions](https://www.nist.gov/pml/special-publication-330/sp-330-section-2) | 4.3597447222060 × 10⁻¹⁸ J × 6.02214076 × 10²³ mol⁻¹ ÷ 1000 ≈ 2625.49964 kJ/mol |

## 软件 · Software

| 组件 / Component | 使用范围及条款 / Scope and terms |
|---|---|
| [Python 3.11.18](https://www.python.org/downloads/release/python-31118/) · [uv 0.13.13](https://github.com/astral-sh/uv) | [PSF](https://docs.python.org/3/license.html) · uv MIT OR Apache-2.0. [Install uv](https://docs.astral.sh/uv/getting-started/installation/) · [Locking](https://docs.astral.sh/uv/pip/compile/) |
| OpenMM 8.6.1 | [API, application layer and CPU platform](https://docs.openmm.org/latest/userguide/library/01_introduction.html) MIT. Python wrapper metadata lists PSF (BSD-like). GPU platforms have separate LGPL terms and are unused here. |
| RDKit 2026.09.3 | [BSD-3-Clause](https://github.com/rdkit/rdkit/blob/master/license.txt) |
| PySCF 2.15.1 | [Apache-2.0](https://github.com/pyscf/pyscf/blob/master/LICENSE) · [Supported builds](https://pyscf.org/user/install.html) |
| NumPy 2.3.5 · Matplotlib 3.11.2 | [NumPy BSD-3-Clause](https://numpy.org/doc/stable/license.html) · [Matplotlib PSF-based license](https://matplotlib.org/stable/project/license.html) |

其余锁定发行包按安装元数据与许可文件分组。以下清单只列顶层发行包条款，二进制依赖可能附带额外声明。

The remaining pinned packages are grouped by distribution metadata and license files. Bundled libraries may carry additional notices.

- BSD-3-Clause — contourpy, cycler, h5py, kiwisolver, psutil, python-dateutil, SciPy.
- MIT — fonttools, pyparsing, setuptools.
- MIT-CMU — Pillow.
- Apache-2.0 OR BSD-2-Clause — packaging.
- Apache-2.0 — tzdata. Time-zone data has its own notices.

本章文字、代码、自编练习表、十幅原有图表、九幅教学图解和封面图适用[仓库 MIT 许可](../LICENSE)。仅链接第三方资料。未收录论文插图、第三方教程、研究数据或软件包。使用或再分发依赖时请另查其条款。

The chapter text, scripts, original exercises, ten plots, nine explanatory figures and the cover graphic follow the [repository MIT license](../LICENSE). External materials are linked only. No paper figures, third-party tutorials, research datasets or software distributions are included. Third-party terms remain separate.

## 三篇应用论文与复核材料 · Three applied studies and their data

[中文任务单](docs/manuscript.md) · [English assignments](docs/manuscript.en.md) · [Word editions](docs/README.md) · [Workbook URLs and SHA-256](scripts/application_inputs.py) · [Topology checks](scripts/check_labels.py)

三篇论文均发表于 2026 年。按 2026 年 6 月发布、基于 2025 JIF 的[分区表第 655 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655)，Nature Communications 属于 Multidisciplinary Sciences，SCIE，JIF Q1。分区是特定年度和学科的期刊信息。

All three papers appeared in 2026. [Page 655 of the June 2026 release](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655) lists Nature Communications as SCIE, JIF Q1 in Multidisciplinary Sciences for the 2025 JIF. The quartile describes a journal in a category and year.

| 论文 / Paper | 对照位置 / Evidence | 教材与工具 / Lessons and tools |
|---|---|---|
| Yim et al. [Discovery of a KLHL41 Ligand for Muscle Specific Protein Degradation](https://doi.org/10.1038/s41467-026-73252-4) | 图 1、图 2，候选与验证 / Figures 1–2, shortlist and target engagement | [中文](docs/application-screening.md) · [English](docs/application-screening.en.md) · [CETSA](https://pubmed.ncbi.nlm.nih.gov/23828940/) · [SciPy](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html) |
| Méndez-Reséndiz et al. [Molecular mechanism of menthol-induced TRPV5 channel inhibition](https://doi.org/10.1038/s41467-026-70759-8) | 图 4d、补图 S9e，结构与时间序列 / Figure 4d and Figure S9e, structure and time series | [中文](docs/application-docking-md.md) · [English](docs/application-docking-md.en.md) · [Zenodo](https://zenodo.org/records/18472580) · [IT9](https://www.rcsb.org/ligand/IT9) · [CID 16666](https://pubchem.ncbi.nlm.nih.gov/compound/16666) · [GROMACS](https://manual.gromacs.org/2024.3/onlinehelp/gmx-rms.html) |
| Xu et al. [Fluorescence mapping of atropisomer populations enabled by through-space conjugation](https://doi.org/10.1038/s41467-026-69109-5) | 补图 38 与图 4d，互变与光谱 / Supplementary Figure 38 and Figure 4d, exchange and spectra | [中文](docs/application-quantum.md) · [English](docs/application-quantum.en.md) · [Transition state theory](https://goldbook.iupac.org/terms/view/T06470) · [PySCF DFT](https://pyscf.org/user/dft.html) · [Shermo](https://www.sciencedirect.com/science/article/pii/S2210271X21001080) |

三篇原文均标注 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。本仓库只提供来源链接、原创课程、练习数据和代码。下载补充材料或归档文件前请查看各自的署名、使用与再发布条款。

Each article carries a [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/) notice. The chapter links to the sources and supplies original instruction, exercises and code. Check individual terms for attribution, use and redistribution of supplementary and archived materials.

<a name="illustrated-edition"></a>
## 图解版插图来源与重绘 / Sources and redraw instructions

[图解版目录 / Illustrated editions](docs/README.md#illustrations) · [绘图代码 / Plotting script](scripts/illustrations.py) · [原图文件 / Image files](docs/figures)

| 页内编号 / Figure | 来源与范围 / Basis and scope |
|---|---|
| 封面 / Cover | 从 [12 张教学卡](inputs/teaching-screen.csv)、[四条虚构曲线和模型 M1](scripts/application_models.py)画出的缩略示意。封面 A 的 12 → 2 只用于课堂。 / Miniatures of the twelve teaching cards, four synthetic traces and model M1. The cover counts refer to the exercise. |
| A1 | 按 [Yim 等](https://doi.org/10.1038/s41467-026-73252-4)图 1 的入围数和图 2 的实验类型重新组织。 / A new layout for the reported counts and evidence types in Figures 1 and 2. |
| A4、A8 | [虚构的六个姿势](docs/application-screening.md#aposes)与 [55 °C 课堂读数](docs/application-screening.md#astats)。 / [Six invented scores](docs/application-screening.en.md#aposes) and a [teaching example with two independent groups](docs/application-screening.en.md#astats). |
| B1、B5 | 按 [Méndez-Reséndiz 等](https://doi.org/10.1038/s41467-026-70759-8)的方法绘制起点示意，按补图 S9e 对应工作表标出时间和行号。 / Original schematic of the reported arrangements and a row locator for S9e. No atom-level model or measured trajectory is shown. |
| B10 | [课堂曲线一](docs/application-docking-md.md#bwrite)的三个时间窗口，采样间隔为 1 ns。 / [One synthetic trace](docs/application-docking-md.en.md#bwrite) sampled at 1 ns intervals in three overlapping windows. |
| C1、C10 | [模型 M1](docs/application-quantum.md#cformula)的假设自由能与另设的[三瓶样品](docs/application-quantum.md#cpredict)。 / [Illustrative free energies](docs/application-quantum.en.md#cformula) and [three invented mixtures](docs/application-quantum.en.md#cpredict). |
| C9 | 直线按 [Xu 等](https://doi.org/10.1038/s41467-026-69109-5)补充材料第 46 页的校准式绘制。信号比 0.97378 为课堂假设值。 / Line plotted from the equation on page 46 of the supplement with an invented example reading. |

完成[环境安装](README.md#先跑一次)后，从仓库根目录执行下列命令。默认离线绘制 1 张封面图、9 张中文图和 9 张英文图，保存至 `05-computational-chemistry/results/illustrations/`。相同文件名会覆盖。绘制中文图需要微软雅黑、思源黑体或 Noto Sans CJK 等可用字体。没有中文字体时可加 `--lang en`。

After [setup](README.en.md#first-run), run one command from the repository root. The default offline run writes a cover and nine figures per language to `05-computational-chemistry/results/illustrations/`. Matching filenames are replaced. For English only, append `--lang en`. For Chinese, install a supported font such as Microsoft YaHei or Noto Sans CJK.

**PowerShell**

```powershell
& $py "$c/scripts/illustrations.py"
```

**WSL2 Bash**

```bash
"$py" "$c/scripts/illustrations.py"
```
