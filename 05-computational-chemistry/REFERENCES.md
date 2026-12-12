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

本章文字、代码、手写分子表和由脚本生成的六幅示例图适用[仓库 MIT 许可](../LICENSE)。仅链接第三方资料。未收录论文插图、第三方教程、研究数据或软件包。使用或再分发依赖时请另查其条款。

The chapter text, scripts, hand-written table and six plots generated here follow the [repository MIT license](../LICENSE). External materials are linked only. No paper figures, third-party tutorials, research datasets or software distributions are included. Third-party terms remain separate.
