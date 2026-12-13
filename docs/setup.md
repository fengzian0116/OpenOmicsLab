# 从打开项目到核对结果

[English](setup.en.md) · [首页](../README.md) · [依赖版本](tested-packages.csv)

<a name="chemistry"></a>
## 第五章 · 从 R 或终端启动

只用 Python 可直接照[终端版](../05-computational-chemistry/README.md#先跑一次)操作，含 WSL 离线安装办法。已在 R 里学习的读者先安装 [uv](https://docs.astral.sh/uv/getting-started/installation/)，重启 R，确认 `Sys.which("uv")` 能显示路径。然后在仓库根目录运行。

```r
source("lab.R", encoding = "UTF-8")
lab("install", 5)
lab("check", 5)
out <- lab("run", 5)
```

- 首次安装由 uv 新建 Python 3.11.18 环境，按[版本锁](../05-computational-chemistry/requirements.txt)安装 18 个包。已有解释器只检查，不会改包。若上次安装中断，可能需另选新目录。装好后 `check`、`run`、`advanced` 均可离线运行。`all` 仍限前四章。
- Windows 默认位置为 `05-computational-chemistry/.venv-311`。项目路径含中文等非 ASCII 字符时，R 入口优先用 `%LOCALAPPDATA%/OpenOmicsLab/venvs/ch05-311`，前提是该路径只有 ASCII 字符。本机测试中，中文虚拟环境路径会导致依赖检查通过后 OpenMM 仍无法加载 CPU 插件。带空格的英文路径可用。项目文件夹本身可保留中文名称。
- Linux 和 WSL 默认用 `~/.venvs/openomicslab-05`。若另建了环境，在运行 `lab` 前执行 `Sys.setenv(OPENOMICSLAB_PYTHON = "D:/venvs/ch05/Scripts/python.exe")`，引号中填**自己的解释器完整路径**。Linux 下指向环境里的 `bin/python`。指定的解释器只检查，不装包。用 `Sys.unsetenv("OPENOMICSLAB_PYTHON")` 取消。
- 看到 `READY` 再继续。若提示 CPU 插件不可用，先核对 `OPENMM_PLUGIN_DIR` 和虚拟环境路径。若版本缺失，按终端版另建新环境，再把解释器路径告诉 R。[用 R 核对实验结果](guide.md#chemistry)。

## 第一次打开

下载 ZIP 后先解压。双击 `OpenOmicsLab.Rproj`，在 Console 运行 `getwd()` 和 `file.exists("start.R")`。后者应返回 TRUE。普通 R 用户可在“文件 → 改变工作目录”选择项目文件夹。R 代码块粘贴到 R 控制台，sh 和 powershell 代码块粘贴到终端，不要复制代码框外的提示符。

基准环境为 Windows 64 位、R 4.4.1、Bioconductor 3.20。[Bioconductor 安装说明](https://bioconductor.org/install/)介绍 R 与软件包发行版的对应关系。已有其他版本时，先在独立包库试运行。依赖版本表记录了本次直接依赖的实测环境，不能锁定系统库和所有间接依赖。

Windows 在解压后的根目录打开 PowerShell。若安装路径不同，只改第一行。

```powershell
$R = "D:\R\R-4.4.1\bin\Rscript.exe"
& $R --vanilla start.R
& $R --vanilla lab.R check 1
& $R --vanilla lab.R install 1
& $R --vanilla lab.R run 1
```

也可在 R 控制台按章操作。数字代表章号，`optional = TRUE` 包含第一章 GO 注释或第三章的 Visium 读取依赖。外部软件按[单独说明](../04-post-gwas/external/README.md)获取。安装器只请求缺少的直接依赖，依赖解析仍可能安装其他包。它不会自动降级已安装的包。使用独立用户包库可避免影响其他项目。

```r
source("lab.R", encoding = "UTF-8")
lab("check", 1, optional = TRUE)
lab("install", 1, optional = TRUE)
lab("run", 1)
```

## 一次验证整个项目

在终端按顺序运行。首行只用基础 R 检查代码语法、R 示例块、站内文件链接、首图和模拟关联区域。GitHub Actions 还会运行第 1 至 3 章的基础 R 进阶实验。第三行需要网络，已装好依赖可以跳过。第四行依次启动四个独立 R 会话，并运行每章自测。`gallery.R` 读取四章结果后生成 `results/gallery.png`。

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla lab.R check all
Rscript --vanilla lab.R install all
Rscript --vanilla lab.R run all
Rscript --vanilla gallery.R
```

| 模拟练习 | 在 results 下打开 | 基准结果与观察重点 |
|---|---|---|
| 入门 | `start/effects.csv` | Feature_A 约 2.06 倍，Feature_B 约 0.54 倍。横线是逐项 95% 区间 |
| 01 | `01-bulk/rna_de.csv` | 420 个基因，按预设双阈值各有 24 个上调和下调 |
| 02 | `02-single-cell/qc-by-donor.csv` | 1,200 个条形码保留 1,041 个，推断单位仍是 8 名供者 |
| 03 | `03-spatial/moran.csv` | 245 个保留点，Band1 的 I 约为 0.766，单侧置换 P 为 0.001 |
| 04 | `04-post-gwas/mr/ivw.csv` | 14 个工具，估计约 0.346。异质性检验提示需要检查异常工具 |
| 04 扩展 | `04-post-gwas/external/expected.tsv` | 两个相关预测量的 Z 都约为 8.4。外部工具需单独运行 |

这些数值用于发现明显差错。聚类编号、方向、P 值和保留数量可能随软件版本而变。每章保留 `session.txt`。这里的运行时间不含安装，在参考机器上四章主流程合计约 36 秒。新环境安装依赖通常耗时更长，未在空白包库完整重装。

## 练习答案

![按批次调整的差值和区间](first-result.png)

`start.R` 使用已经取过 log₂ 的连续强度。样本表顺序被故意打乱，脚本先按 ID 匹配，再拟合批次和组别。`shift` 从 1.25 改成 0 后，随机误差和批次都没变，所以 Feature_A 的估计从约 1.046 变为 −0.204。区间整体左移，倍数、P 值和入选状态重算。其他特征的原始估计不变，但 BH 校正会使用整组 P 值，因此其他行的 BH 也可能变化。改回默认值再跑自动检查。

## 换数据前的检查

| 输入 | 从这里开始 | 必须先决定 |
|---|---|---|
| CSV 计数或强度 | [第一章第 0 课](../01-bulk/README.md) | 样本编号、测量尺度、缺失值、独立重复和批次 |
| 10X 文库 | [单细胞自有数据](../02-single-cell/CUSTOM.md) | 每位供者对应哪个文库，线粒体前缀，独立注释和比较单位 |
| 经典 Visium | [单切片分析](../03-spatial/visium.md) | 坐标版本、掩膜、网格、组织结构及阈值 |
| GWAS 汇总数据 | [第四章](../04-post-gwas/README.md) | 许可、祖源、基因组版本、效应方向及样本重叠 |

## 常见故障

- 找不到文件时，在 R 里检查 `list.files()` 是否包含 `lab.R`。只下载单个脚本可能缺少配套文件。
- Windows 启动报告 `C.UTF-8 failed` 或中文乱码时，在当前 PowerShell 窗口先运行 `$env:LC_ALL = ""`，再执行 Rscript。检查 `l10n_info()`。用 UTF-8 打开脚本。
- 安装失败时先找第一条 ERROR。查看 `.libPaths()` 和 `BiocManager::valid()`。缺少对应平台二进制时，可能需要 [Rtools](https://cran.r-project.org/bin/windows/Rtools/) 或系统编译依赖。第四章 GenomicSEM 来自固定 GitHub 提交，需要访问 GitHub。请勿把令牌写入脚本。
- 已安装但包无法加载时，重启 R，再用 `library(包名)` 检查实际报错。参考环境有个别包提示以 R 4.4.3 构建、WGCNA 串行运行及 GenomicSEM 同名导入提醒。仍需单独检查收敛、奇异矩阵和缺失数据警告。
- 重跑前把需要保留的结果复制到新位置。提交问题时附最小模拟示例、完整错误和脱敏的版本信息。不要上传私有矩阵、真实条形码、凭据或含个人路径的日志。
