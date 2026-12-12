# 第五章　计算化学论文实战 / Writing a computational chemistry paper

跟着三篇发表于 2026 年的应用研究，选择一个方向，交一份可以逐图核查的研究论文初稿。全书为生物学初学者编写，提供从命令行、统计量到量子化学的基础练习。

Choose one of three applied studies published in 2026 and write a research manuscript whose figures a reader can check. The course starts from a biology background and includes introductory practice in the terminal, statistics and quantum chemistry.

## 下载可编辑 Word 教材 / Download editable Word editions

| 版本 / Edition | 直接下载 / Download | GitHub 文件 / File |
|---|---|---|
| 中文，100 页 | [下载中文版 DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.zh-CN.docx) | [中文文件](05-computational-chemistry.zh-CN.docx) |
| English, 100 pages | [Download English DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.en.docx) | [English file](05-computational-chemistry.en.docx) |
| 中英对照，199 页 / Facing pages | [下载中英对照版 DOCX / Download bilingual DOCX](https://raw.githubusercontent.com/fengzian0116/OpenOmicsLab/main/05-computational-chemistry/docs/05-computational-chemistry.bilingual.docx) | [中英对照文件 / Bilingual file](05-computational-chemistry.bilingual.docx) |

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

## 第一次上机 / First session

1. 先按[安装页](../README.md#先跑一次)建环境，再复制[演示命令](manuscript.md#orientation)。A 从入围表走到组间差，B 比较四条曲线，C 把自由能换成时间。
2. 选一份写作作业。A 写[发现论文摘要](submission.md#ams)，B 写[三个结果小标题和图注](submission.md#bms)，C 写[计算与光谱的讨论](submission.md#cms)。
3. 在[研究方案](submission.md#prewrite)中填入自己的材料、预先指定的比较和新增证据。课堂复核与原创研究分开报告。

1. Follow [setup](../README.en.md#first-run) and copy the [demo commands](manuscript.en.md#orientation). Track a shortlist and group difference in A, compare four traces in B or convert free energies to times in C.
2. Write a [discovery abstract](submission.en.md#ams), [Results headings and caption](submission.en.md#bms) or [Discussion linking computation and spectra](submission.en.md#cms).
3. Fill in the [study plan](submission.en.md#prewrite) with your own material, planned comparison and new evidence. Distinguish a classroom check from original research.

三篇原文均发表于 *Nature Communications*。分区见[2026 年发布的 2025 JIF 表第 655 页](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655)，Multidisciplinary Sciences，SCIE，Q1。课堂图使用自造数据。原文部分提供局部复算步骤和代码，编写时只核对了来源和输入，未重跑原研究。

All three studies appeared in *Nature Communications*, listed as SCIE Q1 in Multidisciplinary Sciences in the [2025 JIF table released in 2026, page 655](https://uefiscdi.gov.ro/resource-832709-JCR-2025.iunie-2026.site.pdf#page=655). Workshop plots use invented data. The guides include code for selected paper checks. The original analyses were not run during preparation.

[源代码 / Code](../scripts/applications.py) · [测试 / Tests](../tests/test_applications.py) · [验证记录 / Validation](validation.md) · [资料与许可 / References](../REFERENCES.md) · [参考的公开教程 / Teaching repositories](teaching-sources.md)
