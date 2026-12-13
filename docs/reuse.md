# 复用、引用与数据许可

[English](reuse.en.md) · [首页](../README.md)

本项目原创建模脚本、配套文档与自制教学图使用 [MIT](../LICENSE)。复用项目的全部或实质性部分时，保留版权及许可声明。欢迎改写教学示例。许可证不改变外部软件、论文、数据库和模型的权利归属。无法保证所有后续用途都没有版权或合规风险。

| 资源 | 本仓库如何处理 | 复用前查什么 |
|---|---|---|
| 第五章 | 原创示例、插图和 [Word 教材](../05-computational-chemistry/docs/README.md)，Python 包由读者另装 | 见[计算化学来源与许可](../05-computational-chemistry/REFERENCES.md)，逐项核对软件、论文、归档和图件条款。下载缓存留在本机 |
| R 软件包 | 通过公开接口调用，不随项目分发包源码 | [实测版本和许可字段](tested-packages.csv)、`packageDescription("包名")$License`、包内 LICENSE 和 `citation("包名")` |
| 模拟输入 | 脚本生成，预览来自这些模拟结果 | 报告种子、参数和模拟假定，与真实研究结果区分 |
| GO | 可选示例读取用户本机注释包，不附数据快照 | [GO 许可与引用](https://geneontology.org/docs/go-citation-policy/)。公开使用其数据时按 CC BY 4.0 说明来源、版本、许可与改动 |
| KEGG | 联网调用默认关闭，不附缓存、注释表或通路图片 | [使用条款](https://www.kegg.jp/kegg/legal.html)和 [REST 限制](https://www.kegg.jp/kegg/rest/)。公共 API 限学术用户的学术用途，每秒最多 3 次。非学术使用和提供服务需核实相应许可 |
| 外部程序 | [SMR](https://yanglab.westlake.edu.cn/software/smr/index.html)、[FINEMAP](https://christianbenner.com/)、[FUSION](https://github.com/gusevlab/fusion_twas)、[FOCUS](https://github.com/mancusolab/ma-focus) 均独立获取 | 阅读下载页和版本许可。各模型、权重、LD 参考及 GWAS 数据另查授权。FUSION 获取器将原许可同时保存到本机 |
| 论文、图片、临床与人群资料 | 链接方法出处，不镜像第三方教程、图件和真实队列 | 确认许可、伦理审批、同意范围及发布权限。可下载本身不代表允许再次分发 |

## 如何记录

保存本项目 URL、提交号、脚本名、参数、数据版本和 `sessionInfo()`。论文请同时引用所用分析方法、软件与原始数据。许可证字段是检索线索，完整条款以上游原文为准。若发现来源或权利问题，请通过仓库 Issue 提供相关路径和公开出处，不要附受限内容。

```r
citation("DESeq2")
packageDescription("DESeq2")$License
sessionInfo()
```

`data/`、`private/`、`local/` 和 `results/` 默认被 Git 忽略。忽略规则无法加密数据，也无法撤销已经发生的提交。请在提交前核查文件清单和实际内容。
