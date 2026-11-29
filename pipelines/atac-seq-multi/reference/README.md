# reference/ —— 参考数据

**这个流程默认不下载任何数据。** 参考基因组、bowtie2 索引、blacklist、GTF、
motif 库都会自动探测；服务器上已有的直接复用，不用拷一份进来。

所以这个目录平时是空的。只有在两种情况下才往里放东西：

1. 服务器上的数据不在探测路径里，你又不想每次都用命令行参数指 ——
   把文件放进来，按下面的约定命名即可被认出来。
2. 想给这个流程做一份自包含的数据快照（比如拷到另一台机器）。

## 约定的目录结构

```
reference/
├── genome/
│   ├── hg38.fa                     参考 fasta
│   ├── hg38.fa.fai                 samtools faidx 生成
│   ├── hg38.{1..4}.bt2             bowtie2-build 生成
│   └── hg38.rev.{1,2}.bt2
├── annotation/
│   └── gencode.v43.annotation.gtf  基因注释（TSS 富集 + HOMER 注释都要）
├── blacklist/
│   └── hg38-blacklist.v2.bed       ENCODE 黑名单（⑨ 去假信号）
└── motif/
    └── known.motifs                HOMER 已知 motif 库
```

## 探测顺序

`20_context.sh` 的 `discover_genome` / `discover_bt2` / `discover_one` 按这个顺序找：

1. 命令行参数（`-g` / `--bt2` / `--gtf` / `--blacklist` / `--homer-motifs`）
2. 配置文件 `config/atac-multi.conf` 里的值
3. 环境变量（`GENOME` / `BT2` / `GTF` / `BLACKLIST` / `HOMER_MOTIFS`）
4. 本目录的约定名（上表）
5. `deploy/` 脚本装过的公共位置

前三个都没给、第 4 个也没有时，`--check` 会报"缺什么"，
而不是跑到第 ⑨ 步才失败。

## 多样本流程为什么更在意参考数据一致性

单样本跑一遍，参考数据选错最多是"结果不好看"。多样本下，**所有样本必须用同一套
参考**：DiffBind 是在 consensus 区域上跨样本数 reads 的，如果某个样本用了不同的
基因组版本，它在那批区域上的计数会系统性偏低，最后全会变成"差异 peak"。

所以：

- 别在同一个 `results/` 里换参考重跑 —— 换参考就换 `-o` 目录
- `results/00_logs/samples.used.tsv` 记着这次用的样本表，
  `--check` 的输出记着这次用的参考路径，出了问题先对这两份
