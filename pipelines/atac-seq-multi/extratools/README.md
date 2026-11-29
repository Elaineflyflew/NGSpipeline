# extratools/ —— 非 conda 安装的外部工具

放那些 conda 装不了、或者你想钉死版本的工具。目录里的可执行文件会被自动加进
`PATH`（`20_context.sh` 初始化时做的），不需要手工 `export`。

```
extratools/
└── bin/            自己编译或下载的单文件工具
```

平时是空的。这个流程用到的 HOMER 通常已经装在系统或 conda 里，
`find_tool` 会自动扫下面这些位置，找到就直接用，找不到才由 `deploy/deploy.sh` 补装：

- `PATH` 本身
- `extratools/bin`（就是这里）
- `$CONDA_PREFIX/bin`
- `/bioapps/bin`（课程镜像的公共工具目录）
- `/home/biotools/miniforge3/envs/*/bin`
- `~/miniforge3|mambaforge|miniconda3|anaconda3/envs/*/bin`

## 多样本流程额外要注意的两件事

**R 与 DiffBind。** `pick_rscript DiffBind` 会去找一个装了 DiffBind 的 R，
找不到就退回普通 `Rscript` 并只警告。它扫的位置和 `find_tool` 一样，
所以如果你把 DiffBind 装在某个独立环境里（比如
`/home/biotools/miniforge3/envs/diffbind/bin/Rscript`），
不需要改代码 —— 那个路径会被自动扫到。要强制指定就设环境变量：

```bash
export RSCRIPT=/path/to/Rscript
```

**IDR。** `idr` 是 python 包，装在独立环境里最省事。找不到时
`--no-idr` 可以跳过（DiffBind 仍然能做），不会让整条链失败。
