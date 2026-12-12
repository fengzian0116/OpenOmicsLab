# 第五章　跟着三篇应用研究学写 SCI 论文

[English](manuscript.en.md)　[第五章](../README.md)　[Word 教材](README.md)

[A　小分子发现](application-screening.md)　[B　对接与动力学](application-docking-md.md)　[C　量子化学应用](application-quantum.md)　[写作与投稿](submission.md)

<a name="tracks"></a>
## 先定下你要写的那篇论文

假设你要在下次组会上交一份研究初稿。打开 Word，先写拟题和图 1 的图注。下面三行各是一篇独立论文的起点，先选最接近你手头证据的一行。

| 方向与原文 | 先写在纸上的拟题 | 这篇文章的关键图 |
| --- | --- | --- |
| [A　筛出小分子](application-screening.md#ahit) | 从虚拟筛选到细胞证据，怎样识别肌肉相关蛋白的配体？ | 把逐轮入围数与实验读数放在一起。跟着 Yim 等找到 EN10。 |
| [B　对接与动力学](application-docking-md.md#bpose) | 薄荷醇怎样影响钙通道 TRPV5？ | 对照结构、预测姿势、四次独立模拟和通道电流。 |
| [C　量子化学应用](application-quantum.md#cstory) | 为什么两种构象能分开，怎样用荧光读出它们的比例？ | 把计算能垒、互变时间和光谱标定对应起来。 |

### 第一份交稿长什么样？

拿 A 举例。先写“作者从约 23 万个分子中选出 34 个候选”。给 34 画个圈，在旁边写“送去验证”。再翻到作者的图 2，标出哪一项实验支持 EN10。你已经写出了两段结果的开头，也知道它们需要两种不同的证据。

第一轮交一张带来源的图、一段方法、一段结果和一个尚未排除的解释。第二轮用[立项表](submission.md#original)换成自己的材料。要把初稿变成原创投稿，必须能指出自己补充了哪条证据。

不熟悉命令行可先看[第一次上机](manuscript.md#orientation)。想先补知识，可直接跳到[读图与统计](foundations.md)、[分子指纹](foundations.md#bits)或[量子化学](foundations.md#qm)。

<a name="map5"></a>
## 把原文拆成能动手做的三张任务单

以下三篇均发表于 Nature Communications。按 2026 年发布的 JCR、2025 年 JIF，[分区表第 655 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655)在 Multidisciplinary Sciences 学科将该刊列为 SCIE、Q1。检索时看 JIF Quartile。分区对应期刊、学科与年份。

**A　Yim 等，2026 年 5 月 26 日。** [Discovery of a KLHL41 Ligand for Muscle Specific Protein Degradation](https://doi.org/10.1038/s41467-026-73252-4)

读图 1 和图 2a–d。下载 Source Data，在 `Fig. 2d` 找到两组原始读数。交筛选流程图、温度曲线和 55 °C 的组间差。

**B　Méndez-Reséndiz 等，2026 年 3 月 18 日。** [Molecular mechanism of menthol-induced TRPV5 channel inhibition](https://doi.org/10.1038/s41467-026-70759-8)

读图 4d 和补图 S9。打开 `Figure S9-panel e`。交结构注释、四条曲线和一张改变统计起点的对照表。

**C　Xu 等，2026 年 1 月 31 日。** [Fluorescence mapping of atropisomer populations enabled by through-space conjugation](https://doi.org/10.1038/s41467-026-69109-5)

读图 1d、3a、4d 和补图 38。交两个方向的能垒、单向半衰期及一段解释荧光标定所需证据的文字。

本章核对了三篇原文和工作簿结构。课堂图来自自造数据。真实数据分析留给读者选做。

<a name="orientation"></a>
## 第一次上机，从一张图写出第一句话

从[安装页](../README.md#先跑一次)克隆仓库并建立环境。打开能看到 `05-computational-chemistry` 文件夹的那一层。在装好环境的新窗口里，按系统选一组命令。路径中有空格时保留引号。

**Windows PowerShell**

```powershell
$c = "05-computational-chemistry"
$py = "$c/.venv-311/Scripts/python.exe"
& $py "$c/tests/test_applications.py"
& $py "$c/scripts/applications.py" A --demo first
```

**WSL2 Bash**

```bash
c=05-computational-chemistry
py="$HOME/.venvs/openomicslab-05/bin/python"
"$py" "$c/tests/test_applications.py"
"$py" "$c/scripts/applications.py" A --demo first
```

`$c` 指向本章，`$py` 指向安装好依赖的 Python。看到 12 项[测试](../tests/test_applications.py)通过、`OK` 和 `"status": "complete"` 后，打开本章 `results/applications/A/demo/first/figure.png`。找到右图 55 °C 的两个点，再打开同目录 `contrast55.csv`。

> 写下“在虚构的课堂数据中，55 °C 时 C04 组归一化信号均值比对照高 28 个百分点”。读者现在能找到你的比较对象、单位和来源。

重复练习把 `first` 改成 `second`，并同步更改查看路径。选 B 或 C 时，保留前面三行，改用对应课的演示命令。后面各课沿用本页变量。自定义环境要修改 `$py`。

<a name="boundaries"></a>
## 让读者区分你的数字和作者的数字

| 执行的步骤 | 你实际完成了什么 | 记录中怎样写 |
| --- | --- | --- |
| `--demo` | 自造数据上运行算法并出图 | 课堂演练，不能作为研究发现 |
| `--fetch` | 缺文件时从出版商下载工作簿，校验摘要和表结构 | 已核对输入 |
| `--check` | 在本机重新检查缓存 | 已验表，尚未复算 |
| C 的 `--prepare` | 导出坐标和空能量表 | 已准备输入，尚未做电子结构计算 |
| `--run` | 用作者工作簿或自己抄录的表格做指定分析 | 说明复算了哪个图的哪部分，附差值 |

### 找得到输入才读得懂结果

三份工作簿由[应用课程序](../scripts/applications.py)保存在本章 `.local/applications/`。网页下载失败时，点各课提供的来源链接，把原文件按原名放进去，再运行 `--check`。如果 SHA-256 不一致，保留原件，对照[下载清单](../scripts/application_inputs.py)核查版本。Excel 另存一次也可能改变字节。

输出按 `results/applications/方向/模式/名称/` 存放，模式为 `demo`、`prepare` 或 `paper`。`summary.json` 记录来源、输入与脚本摘要、版本和输出摘要。若状态为 `failed`，先排错并换新名称，再解读新图。

本课自造例题与作者研究分开存放。三篇文章标有 [CC BY-NC-ND 4.0](https://creativecommons.org/licenses/by-nc-nd/4.0/)。使用附加文件前核对各自条款。投稿时引用原文并检查图表许可。

[A　小分子发现](application-screening.md)　[B　对接与动力学](application-docking-md.md)　[C　量子化学应用](application-quantum.md)　[写作与投稿](submission.md)
