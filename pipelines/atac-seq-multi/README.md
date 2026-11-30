# ATAC-seq 多样本 / 多组别流程：从样本表走到差异 peak 与差异 motif

一张样本表进去，出来的是「哪两组之间哪里差异开放、差多少、有多显著、那里富集什么 motif」。

| | |
|---|---|
| 输入 | 一张 `samples.tsv`：`sample / r1 / r2 / group / replicate` |
| 数据形态 | 每组 ≥2 个重复（有重复才能做 IDR），≥2 个分组（有分组才能做 DiffBind） |
| 参考 | hg38 / GENCODE v43 / ENCODE blacklist v2 / HOMER known.motifs |
| 可选依赖 | `idr`（没有就跳过 IDR）、装了 DiffBind 的 R（没有就跳过 DiffBind）、`multiqc` —— 都不影响主链 |
| 形态 | 和单样本流程同构：`bin/` 入口 + `src/` 模块 + `config/` 配置 + `deploy/` 装依赖 |
| 两套实现 | **bash**：`bin/atac-multi`　**Snakemake**：`workflow/Snakefile` |
| 入口 | `bin/atac-multi -i config/samples.tsv -t 20`　或　`bash run_workflow.sh -j 20` |

![ATAC-seq 多样本流程结构](docs/pipeline.svg)

---

## 一、这个项目和单样本流程的分工

仓库里现在是两条独立的流程，不是一条流程的两种模式：

| | `atac-seq-single` | `atac-seq-multi`（本目录） |
|---|---|---|
| 输入 | `-1 R1 -2 R2` | `-i samples.tsv`（带 group / replicate） |
| 能回答 | 「这个样本哪里开放」 | 「**两组之间**哪里差异开放」 |
| 核心产物 | peak、motif、bigWig、IGV 图 | 上游产物一样（不含 IGV 截图），**外加** consensus / IDR / DiffBind / 差异 motif / PCA |
| 典型用途 | 摸一个样本的染色质状态 | 找处理 vs 对照的差异调控位点 |

**为什么不是「单样本流程跑 N 遍」：**

1. **peak 集不可比。** 每个样本各用自己的 peak，跨样本就没有共同区间 —— A 有 peak 的地方 B 可能只是没到阈值。必须先合并出一套 consensus 集，再回头数每个样本在那批区域上的 reads。
2. **重复一致性没法看。** 单样本流程只能说「这个样本 peak 质量还行」，说不出「两个重复在信号排序上一致到什么程度」。那是 IDR 的事。
3. **差异分析需要分组。** DiffBind 的 `Condition` 就是 group，没有它无从谈起「差异」。
4. **批次效应会伪装成生物学差异。** 样本按建库批次聚类而不是按分组聚类时，差异 peak 里一大半是假的。PCA / 相关性热图是唯一能在做差异之前发现这件事的手段。

所以本流程在单样本的 ⑪ 之后接了 5 段 ★：consensus → IDR → DiffBind → 差异 motif → PCA。

---

## 二、快速开始

### 1. 写样本表

```bash
cp config/samples.example.tsv config/samples.tsv
vi config/samples.tsv
```

```tsv
sample      r1                          r2                          group   replicate
HCV_rep1    /data/HCV_rep1_R1.fq.gz     /data/HCV_rep1_R2.fq.gz     HCV     1
HCV_rep2    /data/HCV_rep2_R1.fq.gz     /data/HCV_rep2_R2.fq.gz     HCV     2
Mock_rep1   /data/Mock_rep1_R1.fq.gz    /data/Mock_rep1_R2.fq.gz    Mock    1
Mock_rep2   /data/Mock_rep2_R1.fq.gz    /data/Mock_rep2_R2.fq.gz    Mock    2
```

规则很少，但每条都有原因：

- `sample` 会进所有文件名 → 只允许字母数字和 `. _ + -`，不能有空格和斜杠
- `group` 是 DiffBind 的 `Condition`，也是 IDR 的配对依据 → 不能为空
- `replicate` 必须是正整数 → IDR 配对和 DiffBind 的 `Replicate` 列都用它
- 分隔符可以是制表符或逗号，自动嗅探；表头必须有
- 可选列 `control`（MACS2 的 `-c`），ATAC 一般留空

### 2. bash 版

```bash
# 体检：工具 + 参考数据 + 样本表（30 秒，避免跑到第 ⑨ 步才发现路径错）
bin/atac-multi -i config/samples.tsv --check

# 先看要跑什么
bin/atac-multi -i config/samples.tsv --dry-run

# 开跑（建议挂 tmux）
bin/atac-multi -i config/samples.tsv -t 20

# 只重跑差异分析
bin/atac-multi -i config/samples.tsv --stages diffbind,diffmotif,report --force
```

### 3. Snakemake 版

```bash
# 把 config/config.yaml 里的 sample_sheet 指到你的表
bash run_workflow.sh -n                      # 只看 DAG
bash run_workflow.sh -j 20                   # 开跑
bash run_workflow.sh --use-conda -j 20       # 每个 rule 用 envs/*.yaml 的独立环境
bash run_workflow.sh --dag | dot -Tpdf > dag.pdf
```

两套实现产出**同一套目录结构**（编号一致），所以报告脚本、排查习惯、`--stages` 的粒度都能对得上。

### 4. 只跑上游、不做差异

```bash
# 没有重复 / 只有一组时，这两段本来就会自动跳过；也可以显式关掉
bin/atac-multi -i config/samples.tsv --no-idr --no-diffbind
```

---

## 三、16 个阶段：产物 · 指标 · 判读

| 阶段 | 内容 | 产物 | 关键指标（合格线） |
|---|---|---|---|
| ① `qc` | FastQC 原始质检 | `01_fastqc/<sample>/` | Q30、GC（38–42%） |
| ② `trim` | fastp + 清洗后复检 | `02_fastp/<sample>/` | 保留率（>0.95） |
| ③ `align` | bowtie2 | `03_map/<sample>/*.raw.bam` | 比对率（>95%）、chrM（<5%） |
| ④⑤⑥ `bam` | 过滤 + Tn5 偏移 + 重排 | `04_bam/<sample>/*.srt2.bam` | proper pair（>80%）、插入长度（150–500） |
| ⑦ `frag` | TLEN 分档 + 片段分布图 | `05_fragbin/<sample>/` | NFR 占比（>0.30）、mono（0.20–0.40） |
| ⑧⑨ `peaks` | MACS2（默认只 `all`）+ 去黑名单 | `06_peaks/<sample>/` | peak 数（20k–120k）、黑名单剔除（<1%） |
| ⑩ `frip` | FRiP 双算法 + plotFingerprint | `07_frip/<sample>/`、`07_frip/all_samples.*` | FRiP（>0.20） |
| ⑪ `coverage` | bigWig + TSS 富集 | `08_bigwig/`、`09_tss/` | TSS 富集（>6×） |
| ★ `consensus` | 合并所有样本 peak | `10_consensus/consensus.bed`、`membership.tsv` | consensus 数、被 N 个样本覆盖的分布 |
| ★ `idr` | 组内重复两两 IDR | `11_idr/<group>/*.idr.txt`、`idr_summary.tsv` | 可复现比例（>0.5） |
| ★ `diffbind` | DiffBind（DESeq2/edgeR） | `12_diffbind/*.report.tsv`、`*.volcano.png` | UP / DOWN peak 数 |
| ⑫ `annot` | consensus peak 注释 | `13_annot/all/` | promoter 20–35%、distal+intron 50–70% |
| ⑬ `motif` | consensus peak motif | `14_motif/consensus/` | 最强 motif 及其 q 值 |
| ★ `diffmotif` | UP / DOWN 各自 motif | `15_diffmotif/<contrast>/{UP,DOWN}/` | 两侧各自的最强 motif |
| ★ `pca` | PCA + 相关性 | `16_pca/` | 组内相关（>0.9）、组内 vs 组间差 |
| ★ `report` | 汇总 + HTML | `99_report/summary.tsv`、`multi_qc.tsv`、`report.html` | PASS / WARN 计数 |

---

## 四、目录结构

```
atac-seq-multi/
├── bin/atac-multi              入口（bash 版）
├── src/
│   ├── 00_common.sh            公共函数（含 need / metric / sample sheet 查询）
│   ├── 10_cli.sh               参数解析（-i 样本表 + 多样本专属参数）
│   ├── 20_context.sh           上下文：加载样本表、探测参考、建目录
│   ├── 30..42_stage_*.sh       每样本阶段 ①–⑪
│   ├── 50..56_stage_*.sh       ★ 跨样本阶段 consensus / idr / diffbind / …
│   ├── 60_stage_report.sh      汇总与报告
│   ├── 70_preflight.sh         体检
│   └── py/                     解析与计算（sample_sheet / consensus / diff_peaks / …）
├── workflow/
│   ├── Snakefile               Snakemake 入口
│   └── rules/00..10_*.smk      33 条规则，和 bash 的 16 个阶段一一对应
├── config/
│   ├── atac-multi.conf         bash 版默认值
│   ├── config.yaml             Snakemake 版默认值
│   ├── samples.example.tsv     样本表模板
│   └── organisms/hg38.yaml     基因组路径
├── envs/                       conda 环境（atac / homer / diffbind / idr）
├── deploy/                     软件体检 + 参考数据下载
├── reference/                  参考数据（不进 git）
├── extratools/                 外部工具（不进 git）
├── tests/                      smoke_test / run_tests / smk_dryrun
└── docs/pipeline.svg           流程图
```

跑完的 `results/`：

```
results/
├── 01_fastqc/<sample>/         原始 + clean/ 下的清洗后复检
├── 02_fastp/<sample>/
├── 03_map/<sample>/            raw.bam（未过滤，chrM 占比靠它算）
├── 04_bam/<sample>/            srt / shift / srt2 / nfr / mono / poly
├── 05_fragbin/<sample>/        片段分布图 + 分档统计
├── 06_peaks/<sample>/          <sample>.<frac>_peaks.narrowPeak（+ filtered）
├── 07_frip/<sample>/           <frac>.frip.tsv；all_samples.plotFingerprint.png
├── 08_bigwig/<sample>/         *.bamCoverage.bw
├── 09_tss/<sample>/            TSS 矩阵 + 曲线 + 富集分数
├── 10_consensus/               consensus.bed · membership.tsv · consensus_stats.tsv
├── 11_idr/<group>/             每对重复的 idr.txt + 散点图；idr_summary.tsv
├── 12_diffbind/                *.report.tsv · *.diff.tsv · *.UP/DOWN.narrowPeak · 火山图
├── 13_annot/all/               HOMER 注释 + 分布表
├── 14_motif/consensus/         knownResults.txt + top_motifs.tsv
├── 15_diffmotif/<contrast>/    UP/ · DOWN/ 各自的 motif
├── 16_pca/                     pca.png · correlation_pearson.png · correlation_summary.tsv
├── metrics/                    <step>.<sample>.tsv（机器可读）
└── 99_report/                  summary.tsv · multi_qc.tsv · report.html
```

---

## 五、几个关键设计决策

### 1. 默认只跑 `all` 一条 peak 路线

单样本流程跑 `all / NFR / mono` 三条，因为要看片段子集对 peak 的影响。多样本下默认只留 `all`：

- IDR 和 DiffBind 用的都是全部片段的 peak
- NFR / mono 在多样本下只是 N 倍耗时，且不参与差异分析

要对比就 `--fracs all,nfr,mono`（Snakemake 版改 `config.yaml` 的 `fracs`），产物按 `<sample>.<frac>` 分开。

### 2. consensus 只在「覆盖样本集合相同」时合并

`consensus.py` 读 `bedtools multiinter` 的输出，先按 `--min-samples` 过滤，再**只在覆盖样本集合完全相同时** merge 相邻区间。

如果只按「有重叠就合并」，一个被 4 个样本覆盖的区域会把旁边那个只被 1 个样本覆盖的区域并进来 —— consensus 就退化成并集了，`membership.tsv` 里的「被几个样本覆盖」也就失去意义。这个用例在 `tests/run_tests.sh` 里有专门断言。

`--min-samples` 怎么选：

- `1`（默认）= 并集。peak 最多。DiffBind 的 DESeq2 会用所有区域做归一化，并集不会引入太多噪声，反而避免「真差异区域被漏掉」
- `2` = 至少两个样本共享。去掉单样本假阳性，代价是「只在一个组里出现的差异 peak」会被削掉

### 3. DiffBind 用固定的 consensus 集，不让自己合并

`dba.count(dba_obj, peaks = cons_gr, summits = FALSE)`。不固定的话，每个样本只在自己有 peak 的区域有计数，其他是 NA；DiffBind 会用 summits 模式补，但那会把区域边界重新定义一遍，**两次运行结果不一样**。固定一套区域，所有样本在同一批区间上数 reads，才可复现、也才能和 ⑩ 的 consensus 统计对上。

`dba.report(th = 1)` 输出全量，阈值留给 `diff_peaks.py` 按 `--diff-fdr` / `--diff-lfc` 切 —— 换阈值是秒级的事，不用重跑 `dba.analyze`。

归一化方案不是写死的：`dba.normalize()` 按「默认 → 全库大小 → 全库大小 + RLE → edgeR」自动降级，第一套能出结果的就停，用了哪套写在 `diffbind_method.txt`。并集 consensus 的零膨胀会让 DESeq2 的 size factor 估不出来（见下面 FAQ），所以必须有这一层兜底，否则换个数据集就报错退出。

### 4. 差异 motif 的 UP 和 DOWN 必须分开跑

「差异开放」的方向本身就是结论：上调区域富集到的 motif 是「这组条件下被激活的调控因子」，下调的是「被关闭的」。混在一起跑，两套 motif 互相稀释，最强的那个往往只是数量多的那一侧的。

HOMER 在 <10 个区域上给出的富集没有统计意义，所以 `diffmotif.min_regions`（默认 10）以下的直接跳过并写进日志 —— 比硬跑出一个「3 个区域、p=1e-2 的显著 motif」安全得多。

### 5. IDR 和 consensus 不是一回事

| | 回答的问题 | 看什么 |
|---|---|---|
| consensus | 哪些区域在多个样本里都被 call 到 | 有 / 没有 |
| IDR | 两个重复在信号**排序**上一致到什么程度 | rank 一致性 |

所以两者不能互相替代：consensus 用并集/交集，IDR 用 rank。IDR 只在**组内**配对 —— 跨组配对算出来的「一致性」没有解释意义。

### 6. Snakemake 版把 DiffBind 的三步合成一条 rule

差异对比的名字由 DiffBind 自己生成（`dba.show` 的 rownames，形如 `HCV vs Mock`，再 slug 成 `hcv_vs_mock`），构建 DAG 时无法预知最终文件名。与其用 checkpoint 让 DAG 在运行中才长出来（`--dag` / `--dry-run` 都看不全），不如以**目录**为产物粒度：一条 rule 跑完 R + 切 UP/DOWN + 火山图。

代价是这条 rule 内部不再细分 job；对一次跑几分钟的步骤，这个代价可以接受，换来的是 DAG 始终完整、可预览。

---

## 六、结果先看哪三样

1. **`99_report/multi_qc.tsv`** —— 所有样本的关键指标并排。哪一行明显离群，后面它贡献的差异就要打折看。
2. **`16_pca/pca.png` + `correlation_summary.tsv`** —— 样本按分组聚类还是按批次聚类。组内相关只有 0.7 而组间也是 0.7，这批数据做差异分析基本只能拿到噪声。
3. **`12_diffbind/*.volcano.png` + `*.stats.tsv`** —— UP / DOWN 各多少。UP 和 DOWN 数量悬殊到 10:1 时，先怀疑归一化或某个样本的深度异常，再去看生物学。

报告 `99_report/report.html` 把上面这些和图串成了八节，开头先给结论：「这批数据能不能做差异分析、结论可不可信」。

---

## 七、常见问题

**Q：`--check` 报「缺 HOMER known.motifs」，但 HOMER 装了？**
HOMER 的 motif 库要单独装：`configureHomer.pl -install hg38`。或者把已有的 `known.motifs` 路径给 `--homer-motifs` / `config/organisms/hg38.yaml` 的 `homer_known_motifs`。找不到时 ⑫⑬⑮ 会被跳过，主链不受影响。

**Q：DiffBind 报错退出，但上游都跑完了？**
DiffBind 依赖 R + Bioconductor，装不上的机器不少。bash 版会警告后跳过（`12_diffbind/` 为空），Snakemake 版这条 rule 会失败 —— 想跳过就把 `config.yaml` 的 `run_diffbind` 设 `false`。上游 QC、consensus、motif 结果仍然有效。

**Q：日志里出现 `every gene contains at least one zero`？**
这是 DESeq2 估 size factor 时的老毛病：size factor 用对数几何均值，要求每个区域都至少在部分样本里有计数；ATAC 的 consensus 是并集，零膨胀很常见（实测 4 个样本、14 万个区域时，29% 的区域至少有一个样本是 0），于是**归一化阶段**就直接报错，跟 FDR / LFC 阈值无关。

流程不会因此中断，而是按下面的顺序自动降级，第一套能出结果的方案就停：

1. 默认归一化（峰内 reads 的 RLE）
2. **全库大小归一化**（`library = DBA_LIBSIZE_FULL`）—— 直接用 BAM 里的总 reads，不再从稀疏矩阵估 size factor，对零计数免疫
3. 全库大小 + RLE
4. 换成 edgeR（`--diff-method edgeR` 时第 1 条就是它，不会重复试）

实际用的是哪套写在 `12_diffbind/diffbind_method.txt`，同时记进 `diffbind_contrasts.tsv` 的 `method` 列，报告里也显示。全部失败才真的报错，并提示把 consensus 收窄（`--min-samples 2`）。

之所以把「全库大小」排在「换 edgeR」前面：稀疏矩阵上 TMM/RLE 的因子本身也可能估成 `NA`（实测 edgeR 5.0.0 + DiffBind 3.24 会这样，随后在 `qr.default(contrast)` 报 NA/NaN/Inf），而全库大小完全不依赖估计，是最稳的一档。

**Q：IDR 全部跳过？**
三种原因，日志里会直说：① 每组只有 1 个样本（IDR 需要两个独立重复）；② 机器上没装 `idr`（`mamba install -c bioconda idr`，装好后重跑同一条命令就会自动补上，不会因为跳过而留下 `.done` 标记）；③ 用了 `--no-idr`。IDR 在 peak 数很少或两个重复差异悬殊时也会返回非零，这时用已有输出做汇总，不会中断主链。

**Q：`--min-samples 2` 之后 consensus 只剩几千个？**
正常。并集（1）通常是几万到十几万，交集（2）会掉一个量级。看 `consensus_stats.tsv` 里「被 N 个样本覆盖」的分布：如果大部分区域只被 1 个样本覆盖，说明样本间一致性差，先回去看 ⑦ 的 NFR 占比和 ⑩ 的 FRiP。

**Q：能只跑某几个样本吗？**
把样本表里不需要的行删掉（或另存一份），`-i` 指过去即可。不要在原 `results/` 上换表重跑 —— 换 `-o` 目录。

**Q：bash 版和 Snakemake 版能混用同一个 `results/` 吗？**
目录结构一致，但完成标记机制不同（`.status/*.done` vs `.snakemake/`）。可以混着跑，只是断点续跑会互相不认，建议一个 `results/` 只由一套实现负责。

---

## 八、测试

```bash
make test          # 冒烟 + 单测 + Snakemake DAG 校验
make test-bash     # 只跑前两项（不需要 snakemake）
make lint          # 所有脚本语法检查
```

- `tests/smoke_test.sh` —— 参数解析、样本表校验、`--stages`、`--no-idr` / `--no-diffbind`、dry-run 无副作用
- `tests/run_tests.sh` —— `sample_sheet` / `consensus` / `idr_summary` / `diff_peaks` / `multi_qc` / `collect_metrics` / `make_report_multi` 的离线单测
- `tests/smk_dryrun.sh` —— 造 4 样本 2 分组的假数据，只构建 DAG，检查 33 条 rule 全在、IDR 不跨组配对、无规则歧义

三项都不需要任何生信工具。

---

## 九、参考

- DiffBind：<https://bioconductor.org/packages/DiffBind/>
- IDR（ENCODE 口径）：<https://github.com/nboley/idr>
- ENCODE ATAC-seq pipeline：<https://github.com/ENCODE-DCC/atac-seq-pipeline>
- snakePipes（本项目结构参考）：<https://snakepipes.readthedocs.io/en/stable/>
- HOMER：<http://homer.ucsd.edu/homer/>
