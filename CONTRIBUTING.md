# 参与编写 · Contributing

[中文首页](README.md) · [English home](README.en.md)

1. 从最新 main 建分支。每次只改一个主题，同步更新中英文，代码共用一份。第五章见[环境安装](docs/setup.md#chemistry)和[实测记录](05-computational-chemistry/docs/validation.md)。
2. 写出问题、输入单位、假设、默认参数、复制命令、输出检查和一个失败用例。用自建模拟数据，标注实测与未测环境。
3. 请阅读[许可说明](docs/reuse.md)。只提交有权以 MIT 发布的原创内容。排除个人数据、凭据、上游软件、数据库、模型及大文件。
4. 从根目录执行下方检查。前四章把 1 换为相关章节号。提交前查看 `git diff --cached`，PR 写明验证命令和限制。

1. Branch from the latest main. Keep changes focused, update both languages and share a single implementation. For chapter 5 see [setup](docs/setup.en.md#chemistry) and [verification](05-computational-chemistry/docs/validation.md).
2. Explain the question, input units, assumptions, defaults, commands, output checks and a failure case. Use original simulations. Label tested and untested environments.
3. See [reuse terms](docs/reuse.en.md). Contribute only original material you may release under MIT. Exclude personal data, secrets, external software, databases, models and large files.
4. Run these checks from the root. For chapters 1–4 replace 1 with the affected chapter number. Review `git diff --cached` before committing and give test commands and limitations in your PR.

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla tests/paper-index.R
Rscript --vanilla lab.R run 1
```

## 第五章 · Chapter 5

在仓库根目录使用[安装页](05-computational-chemistry/README.md)定义的 `py` 和 `c`。检查双语网页和三份 Word 版。改动插图时同步更新 Word 内嵌图，命令修订若尚未同步印刷版，在[下载页](05-computational-chemistry/docs/README.md)列勘误。不要提交环境、下载缓存、课堂运行输出或论文输入。

From the root use `py` and `c` from [setup](05-computational-chemistry/README.en.md). Check bilingual pages and the three Word editions. Keep embedded figures in sync. Record command corrections pending a Word refresh on the [download page](05-computational-chemistry/docs/README.md). Exclude environments, caches, generated results and paper inputs.

```powershell
& $py tests/chemistry_docs.py
& $py -m unittest discover -s "$c/tests" -p "test_*.py" -v
Rscript --vanilla tests/chemistry.R
```

```bash
"$py" tests/chemistry_docs.py
"$py" -m unittest discover -s "$c/tests" -p "test_*.py" -v
Rscript --vanilla tests/chemistry.R
```
