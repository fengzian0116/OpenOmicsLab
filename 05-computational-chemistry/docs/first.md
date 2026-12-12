# 第一张图，从两个分数开始

[English](first.en.md) · [回到安装与三课](../README.md)

不需要装软件。先遮住图的右半边，再看下面的四个数。假设你只保留与丙醇最相似的两行，换一个描述分子的方法，名单会变吗？

| 分子 | 看两根键以内的邻域 | 看一根键以内的邻域 |
|---|---:|---:|
| 乙醇 | 0.5556 | 0.625 |
| 戊醇 | 0.5385 | 0.875 |

两列中丁醇的得分依次是 0.5833 和 0.875。分数越大越相似。先在纸上各排一次前三名。相同分数按英文 ID 排序。

![相似度分布和两个半径的排名对照](similarity.png)

<details><summary>我的顺序对吗？</summary>

看两根键时，丁醇、乙醇、戊醇依次排在前三位。只看一根键时，丁醇与戊醇并列第一，乙醇退到第三。右图橙线交叉标出换位。图上仍然分出第一和第二，原因是按 ID 排序。回到分数才能看到并列。

</details>

## 亲自拿到这张图

先按[安装说明](../README.md)选择一种环境。在能看到 `05-computational-chemistry` 的仓库根目录打开终端。复制对应的一整段，逐行执行。前三行只是给路径取名。第四行检查环境，看到 `READY` 才执行第五行。

**PowerShell**

```powershell
$c = "05-computational-chemistry"
$venv = "$c/.venv-311"
$py = "$venv/Scripts/python.exe"
& $py "$c/scripts/check_env.py"
& $py "$c/scripts/similarity.py"
```

**WSL2 · Bash**

```bash
c=05-computational-chemistry
venv="$HOME/.venvs/openomicslab-05"
py="$venv/bin/python"
"$py" "$c/scripts/check_env.py"
"$py" "$c/scripts/similarity.py"
```

检查器会核对工作目录、解释器、18 个依赖版本、CPU 平台、H₂ 电子数和乙醇的写法。最后一行用 [14 条手写记录](../inputs/molecules.csv)算出整张图。打开 `05-computational-chemistry/results/similarity/`。用文本编辑器查看 `ranking.csv` 的前 3 行数据，再和 `similarity.png` 对照。找不到图时先检查终端是否打印了 `"unique": 12` 和 `"changed": 2`。

| 看到了什么 | 下一步 |
|---|---|
| 找不到脚本或 `ROOT` | 用 `pwd` 看位置。若已进入第五章，执行 `cd ..` 回到仓库根目录 |
| `PYTHON` 或解释器不存在 | 确认环境建在对应系统，重设前三行。改过环境名时也要改 `venv` |
| `PACKAGES` 或动态库载入错误 | 在专用环境重新执行对应系统的同步与检查命令，核对 Python 3.11、x86-64 和安装包平台 |
| `OCC -> CCO` | 同一个乙醇可以有两种写法。若误把它们当成两个分子，排行就会多一行 |

## 两个不用计算机的自测题

**粒子盒。** 先猜 [图 1](md.png) 中 4 fs 的第一段线是上升还是下降。前两帧总能量分别为 −70.368253 和 −70.367484 kJ/mol。另有两个粒子沿同一轴位于 0.01 和 1.79 nm，周期盒长 1.80 nm。它们相隔多远？

<details><summary>核对符号与边界</summary>

第二帧减首帧为 +0.000769 kJ/mol，线向上。跨边界最近距离是 1.80 − 1.78 = 0.02 nm。用 1.78 nm 会漏掉一次严重重叠。若第二个坐标换成 1.69 nm，答案为 0.12 nm。运行主教程第 1 课，在 `dt4.csv` 验算前两行。

</details>

**氢分子。** [图 3](h2.png) 的纵轴最低值是零。0.74 Å 时电子能约 −1.831864 Eₕ，核排斥约 +0.715104 Eₕ。总能量也该是零吗？如果把总能量再加一次核排斥呢？

<details><summary>核对零点</summary>

总能量约 −1.116760 Eₕ。再加一次会误得 −0.401656 Eₕ。图中取细网格最低点为相对零点。按表中未舍入的数，0.74 Å 比它高约 1.95 kJ/mol。用主教程第 3 课的 `single.csv` 和 `fine.csv` 复核。把所有总能量同时平移 1 Eₕ，相对曲线保持不变。

</details>

## 计时条件

2026-12-13 在[验证记录](validation.md)所列机器上使用两个新环境。已有 Python 3.11.18、uv 和包缓存，WSL 的 Linux 安装包已在 Windows 下载。从创建环境到 `READY`，Windows / WSL2 分别用时 8.57 / 1.71 秒，到相似性图写出累计 10.46 / 2.71 秒。未计入下载、阅读、手动输入或首次学习时间。
