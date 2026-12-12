# 参与编写 · Contributing

[中文首页](README.md) · [English home](README.en.md)

1. 从最新 main 建分支。每次只改一个主题，同步更新中英文，代码共用一份。第五部分请遵循[协作说明](handoff/05-prompt.zh-CN.md)。
2. 写出问题、输入单位、假设、默认参数、复制命令、输出检查和一个失败用例。用自建模拟数据，标注实测与未测环境。
3. 请阅读[许可说明](docs/reuse.md)。只提交有权以 MIT 发布的原创内容。排除个人数据、凭据、上游软件、数据库、模型及大文件。
4. 从根目录执行下方检查。把 1 换为相关章节号。提交前查看 `git diff --cached`，PR 写明验证命令和限制。

1. Branch from the latest main. Keep changes focused, update both languages and share a single implementation. For part 5 follow the [handoff](handoff/05-prompt.en.md).
2. Explain the question, input units, assumptions, defaults, commands, output checks and a failure case. Use original simulations. Label tested and untested environments.
3. See [reuse terms](docs/reuse.en.md). Contribute only original material you may release under MIT. Exclude personal data, secrets, external software, databases, models and large files.
4. Run these checks from the root. Replace 1 with the affected chapter number. Review `git diff --cached` before committing and give test commands and limitations in your PR.

```sh
Rscript --vanilla tests/smoke.R
Rscript --vanilla lab.R run 1
```
