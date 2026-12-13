# 第五章　计算化学论文实战 / Writing a computational chemistry paper

[全书首页](../../README.md) · [Book home](../../README.en.md) · [第五章](../README.md) · [Chapter 5](../README.en.md)

**读者勘误 / Reader note**　Word 版 B8 切换到 WSL2 后需重新设置 `c`、`py` 和 `d`，再核对 B5 工作簿。请使用[更新后的命令](application-docking-md.md#bgmx)。For B8 in the Word editions, reset all three variables after switching to WSL2 and verify the B5 workbook. Use the [updated commands](application-docking-md.en.md#bgmx).

## 下载可编辑 Word 图解版 / Download the illustrated Word textbook

| 版本 / Edition | 直接下载 / Download | GitHub 文件 / File |
|---|---|---|
| 中文，100 页 | [下载中文版 DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.zh-CN.docx) | [中文文件](05-computational-chemistry.zh-CN.docx) |
| English, 100 pages | [Download English DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.en.docx) | [English file](05-computational-chemistry.en.docx) |
| 中英对照，199 页 / Facing pages | [下载中英对照版 DOCX / Download bilingual DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.bilingual.docx) | [中英对照文件 / Bilingual file](05-computational-chemistry.bilingual.docx) |

![课堂例题 / Classroom examples, screening cards, trajectories and energy barriers](figures/cover.png)

[预览正文图解 / Preview the figures](#illustrations)　·　[中文入门](manuscript.md)　·　[Start in English](manuscript.en.md)

对照版保留封面，双面打印后左页为中文，右页为同一课的英文。目录、页首语言和返回目录均可点击。下列页码以本版排版为准，不同字体或阅读器可能改变分页。

Keep the cover for double-sided printing. Chinese appears on the left and English on the right. Use the table of contents, language links and return links to navigate. Fonts and readers can change pagination.

## 按论文选课 / Choose a paper

| 方向与原文 / Study | 中文网页 | English lesson | 单语起页 / Single | 对照起页 / Pair |
|---|---|---|---:|---:|
| 选题与第一次上机 / Planning and first session | [从选题到初稿](manuscript.md) | [Plan your paper](manuscript.en.md) | 3 | 4–5 |
| A · [Yim et al.](https://doi.org/10.1038/s41467-026-73252-4) | [从虚拟筛选到 KLHL41 配体 EN10](application-screening.md) | [Screening and evidence for EN10](application-screening.en.md) | 7 | 12–13 |
| B · [Méndez-Reséndiz et al.](https://doi.org/10.1038/s41467-026-70759-8) | [薄荷醇与 TRPV5 的对接、动力学和电流](application-docking-md.md) | [Docking, dynamics and TRPV5 currents](application-docking-md.en.md) | 17 | 32–33 |
| C · [Xu et al.](https://doi.org/10.1038/s41467-026-69109-5) | [从量子化学能垒到荧光测量](application-quantum.md) | [Quantum chemistry and fluorescence](application-quantum.en.md) | 27 | 52–53 |
| 立项与投稿 / Manuscript preparation | [三种稿件的写作练习](submission.md) | [Drafting and submission](submission.en.md) | 38 | 74–75 |
| 基础课 / Foundations | [读图、统计与基础计算](foundations.md) | [Read plots and learn the basics](foundations.en.md) | 47 | 92–93 |
| 选读 / Further reading | [另五篇论文](papers-2026.md) | [Five further studies](papers-2026.en.md) | 81 | 160–161 |

<a name="illustrations"></a>
## 图解预览 / Illustrated lessons

三种 Word 教材都内嵌了封面图、九幅新图解和十幅原有图表。下载后可以离线读图。图注标明哪些数字来自论文，哪些是课堂例题。下列页码依次对应单语版与中英对照版。

All three Word editions include the cover graphic, nine new illustrations and ten existing plots. Images are embedded for offline reading. Each caption distinguishes reported evidence from teaching examples. Page numbers below refer to the single-language and facing editions respectively.

### A　34 个候选怎样走到实验验证？ / Which evidence supports EN10?

![从图 1 的五个入围数到图 2 的三项实验。](figures/a1.zh-CN.png)

**7 · 12–13**　[筛选与验证](application-screening.md#ahit) / [Selection and validation](application-screening.en.md#ahit)　·　[按分子去重](application-screening.md#aposes) / [One pose per ID](application-screening.en.md#aposes)　·　[从六个读数到均值差](application-screening.md#astats) / [From six readings to one contrast](application-screening.en.md#astats)

### B　对接和模拟各从哪里开始？ / Where does the simulation start?

![左图的预测姿势和右图的模拟初态是两个不同的模型，圆点只作示意。](figures/b1.zh-CN.png)

**17 · 32–33**　[对接与模拟](application-docking-md.md#bpose) / [Docking and dynamics](application-docking-md.en.md#bpose)　·　[核对工作表行号](application-docking-md.md#bfile) / [Find the rows](application-docking-md.en.md#bfile)　·　[比较时间窗](application-docking-md.md#bwrite) / [Time windows](application-docking-md.en.md#bwrite)

### C　同一座山为什么有两种高度？ / Why are there two barriers?

![课堂模型 M1 中，从 syn 出发的能垒为 64 kJ/mol，从 anti 出发为 60 kJ/mol。](figures/c1.zh-CN.png)

**27 · 52–53**　[读双向能垒](application-quantum.md#cstory) / [Directional barriers](application-quantum.en.md#cstory)　·　[由信号反推比例](application-quantum.md#cspectrum) / [Read the calibration](application-quantum.en.md#cspectrum)　·　[检查预测误差](application-quantum.md#cpredict) / [Prediction errors](application-quantum.en.md#cpredict)

[全部插图 / All new illustrations](figures)　·　[绘图代码 / Plotting code](../scripts/illustrations.py)　·　[数据出处和重绘方法 / Sources and redraw instructions](../REFERENCES.md#illustrated-edition)

## 第一次上机 / First session

1. 先按[安装页](../README.md#先跑一次)建环境，再复制[演示命令](manuscript.md#orientation)。A 从入围表走到组间差，B 比较四条曲线，C 把自由能换成时间。
2. 选一份写作作业。A 写[发现论文摘要](submission.md#ams)，B 写[三个结果小标题和图注](submission.md#bms)，C 写[计算与光谱的讨论](submission.md#cms)。
3. 在[研究方案](submission.md#prewrite)中填入自己的材料、预先指定的比较和新增证据。课堂复核与原创研究分开报告。

1. Follow [setup](../README.en.md#first-run) and copy the [demo commands](manuscript.en.md#orientation). Track a shortlist and group difference in A, compare four traces in B or convert free energies to times in C.
2. Write a [discovery abstract](submission.en.md#ams), [Results headings and caption](submission.en.md#bms) or [Discussion linking computation and spectra](submission.en.md#cms).
3. Fill in the [study plan](submission.en.md#prewrite) with your own material, planned comparison and new evidence. Distinguish a classroom check from original research.

三篇原文均发表于 *Nature Communications*。分区见[2026 年发布的 2025 JIF 表第 655 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655)，Multidisciplinary Sciences，SCIE，Q1。课堂计算使用自造数据。原文导读图按已发表的计数、方法和校准关系绘制。原文部分提供局部复算步骤和代码，编写时只核对了来源和输入，未重跑原研究。

All three studies appeared in *Nature Communications*, listed as SCIE Q1 in Multidisciplinary Sciences in the [2025 JIF table released in 2026, page 655](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655). Classroom computations use invented data. The paper guides illustrate reported counts, methods and calibration equations. The guides include code for selected paper checks. The original analyses were not run during preparation.

[源代码 / Code](../scripts/applications.py) · [测试 / Tests](../tests/test_applications.py) · [验证记录 / Validation](validation.md) · [资料与许可 / References](../REFERENCES.md) · [参考的公开教程 / Teaching repositories](teaching-sources.md)
