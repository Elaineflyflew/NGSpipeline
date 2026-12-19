# ATAC-seq → 差异可及性 → motif → TF footprint 流程

一套可直接跑的纯 Snakemake 流程，覆盖从双末端 FASTQ 到 `report.html` 的全链路。
相比同仓库的 [`atac-seq-multi`](../atac-seq-multi/)，本流程**多了 TF footprint 层**
（TOBIAS），回答的不只是「哪里差异开放、富集什么 motif」，还有「哪些 TF 的结合
足迹在两组间发生了可检验的变化」。

判断这套流程有没有跑对的唯一标准写在这里：**打开 `results/report/report.html`，
三层判断（数据可用性 / 差异分析 / footprint）各自给结论**，而不是翻日志。

---

## 0. 和 `atac-seq-multi` 的分工

仓库里两条多样本 ATAC 流程，别混用：

| | `atac-seq-multi` | `atac-seq-myeloid-liver`（本目录） |
|---|---|---|
| 实现形态 | bash + Snakemake 双实现 | 纯 Snakemake |
| 差异分析 | DiffBind（DESeq2/edgeR） | DiffBind（DESeq2）+ 正交 DESeq2 复核 |
| motif | HOMER known | HOMER + MEME AME 双路互验 |
| **footprint** | ✗ 无 | ✓ TOBIAS（ATACorrect → ScoreBigwig → BINDetect → PlotAggregate） |
| 报告 | 指标罗列 + 末尾合看 | **先给三层判断，再给表** |
| 典型用途 | 快速摸「处理 vs 对照」差异位点 | 需要落到「哪个 TF 驱动差异」的机制课题 |

一句话：**要 footprint / 要双路 motif 互验，用本流程；只想快跑 DiffBind 差异 peak，用 `atac-seq-multi`。**

---

## 1. 目录结构

```
atac-seq-myeloid-liver/
├── config/
│   ├── config.yaml               # 唯一参数源：样本、阈值、开关
│   ├── organisms/{hg19,hg38}.yaml# 参考数据路径（换物种只改 genome 一行）
│   └── samples.example.tsv       # 用 TSV 管样本时的列名样例
├── workflow/
│   ├── Snakefile                 # 只做装配（含 rule all）
│   ├── rules/
│   │   ├── 00_common.smk         # 样本表解析、目录约定、目标清单
│   │   ├── 01_preprocess.smk     # FastQC / fastp
│   │   ├── 02_align.smk          # bowtie2 / markdup / 过滤 / shift / 片段四档 / bigWig
│   │   ├── 03_peaks.smk          # MACS3（all / nfr / mono）+ 去黑名单
│   │   ├── 04_qc.smk             # FRiP / TSS / fingerprint / PCA / 相关性
│   │   ├── 05_consensus.smk      # multiinter → consensus + membership + 固定窗
│   │   ├── 06_diffbind.smk       # DiffBind + 正交 DESeq2 + IDR（可选）
│   │   ├── 07_motif.smk          # HOMER / AME（consensus、UP、DOWN 分开）
│   │   ├── 08_footprint.smk      # TOBIAS ATACorrect / ScoreBigwig / BINDetect
│   │   └── 09_report.smk         # metrics.tsv + report.html + MultiQC
│   └── scripts/                  # 16 个 py/R/sh，一脚本一职责
├── envs/atac.yaml                # 单一 conda 环境
├── deploy/doctor.sh              # 环境体检（工具 + 版本 + 参考数据）
├── resources/                    # 参考数据下载 / fastq 改名
├── docs/technical_route.{dot,png,svg}
└── tests/                        # dry-run 假配置（不需要真数据就能验证 DAG）
```

`bash run.sh` 是唯一入口：`dry` / `run` / `dag` / `unlock` / `report`。

---

## 2. 关键设计决策

### 2.1 MACS3 一律 `-f BAMPE`，不传 `--shift/--extsize`

双末端下 fragment 由两条 mate 的外侧坐标定义，`--nomodel` 不再外推。MACS3 在 BAMPE
模式会把 `--shift/--extsize` 归零，传了是静默无效——流程里不传，注释里写明原因，
防止有人"好心"加回来。

### 2.2 shift.bam 只用来画信号，不用来 call peak / 做 footprint

同一个样本有 4 套 BAM，用途写死在 `02_align.smk` 的注释里：

| BAM | 用途 | 为什么不能混用 |
|---|---|---|
| `{s}.filt.bam` | **peak / DiffBind / TOBIAS** | 未偏移，坐标即真实 fragment |
| `{s}.shift.bam` | bigWig（10 bp）、cut site 可视化 | 只把 5′ 端挪到 Tn5 切口 |
| `{s}.nf.bam` (≤100) | footprint 敏感性分析 | 最严的 NFR 档 |
| `{s}.nfr/mono/poly.bam` | nfr 峰、mono 对照峰 | 分档只差输入 BAM |

两个理由：MACS3 BAMPE 不吃 5′ 起点，平移 9 bp 只是把边界缩窄；TOBIAS `ATACorrect`
自带 `--read_shift 4 -5`，喂 shift 过的 BAM 等于平移两次，footprint 中心整体偏 9 bp——
而 TF 的 footprint 只有 10–15 bp，偏 9 bp 基本等于把信号打平。

### 2.3 两套 peak 口径，回答两个不同问题

- `all`（全片段）：**这个区域开不开放** → 差异分析、注释、浏览器
- `nfr`（≤147 bp）：**这里有没有 TF 占位** → footprint 的峰集、TF-centric 敏感性分析
- `mono`（148–294）：**这个峰是不是被核小体排布撑出来的** → 只做对照

三条路线只差输入 BAM，其余参数完全一致，否则三套峰不可比。

### 2.4 黑名单四道

1. `filter_bam` 里 `bedtools intersect -v`（reads 级）
2. `clean_narrow` 剔峰（峰级）
3. bigWig 只用过滤后的 BAM（避免着丝粒高信号污染 TSS 曲线）
4. TOBIAS `ATACorrect --blacklist`

只做第 2 道也能发文章，但 FRiP 会被着丝粒/端粒的高信号拉低，解释起来很麻烦。

### 2.5 motif 必须固定窗 + 显式背景 + 方向分开 + 双路互验

- **固定窗**（summit ±150 bp）：可变宽度的峰会让 HOMER 结果混进"谁的峰更宽"
- **显式 `-bg`**：默认背景是基因组随机序列，GC 组成与可及区差很多，GC-box 因子
  （如 SP1、NRF1）会一律假阳性；这里用"全部受检窗"当背景
- **UP / DOWN 分开**：混跑时两套 motif 互相稀释，最强的往往只是数量多那一侧
- **`min_regions=10`**：少于 10 个区域不跑，避免"3 个区域 p=0.01"写进论文
- **HOMER + AME 双路**：两套工具、两套背景模型，都显著才算稳。AME 用 `--text`
  输出（规避 conda MEME 安装里 HTML 模板路径错位的问题，见 `motif_ame.sh` 注释）

### 2.6 FRiP 双算法互验

`qc_bam.py` 用 `samtools view -L` 和 `bedtools intersect` 两套实现各算一遍 FRiP，
差 >0.02 标 WARN 并在日志里点名"查染色体命名"——两套一致才说明峰文件、BAM、
染色体命名三者对齐。

### 2.7 DiffBind 归一化降级链

`diffbind.R` 按「默认 → 全库大小 → 全库大小 + RLE → edgeR」自动降级，第一套能出
结果的就停，实际用哪套写在 `diffbind_method.txt`。并集 consensus 的零膨胀会让
DESeq2 的 size factor 估不出来，所以必须有这一层兜底，否则换个数据集就报错退出。

### 2.8 差异统计必须来自当前对比

`collect_metrics.py` 会把每个对比的 `n_up` / `n_down` 都写进 `metrics.tsv`，换过
数据集后表里会同时躺着旧对比和新对比的记录。`report.py` 按 `--contrast` 精确锁定
当前对比，取不到就按"未统计"处理，绝不回退到别的对比（这是换数据后报告显示
"0 个显著区间"的根因，已修）。

---

## 3. 怎么跑

```bash
# 1) 环境（注意：有些集群 ~/.condarc 的 envs_dirs 指向别人的目录，
#    必须用 -p 显式指定前缀，否则会往别人目录里建环境）
mamba create -p /path/to/envs/atac-tf -f envs/atac.yaml
conda activate /path/to/envs/atac-tf
perl "$CONDA_PREFIX/share/homer/configureHomer.pl" -install hg38   # HOMER 基因组包，必装
bash deploy/doctor.sh                      # 缺什么、版本够不够、参考数据在不在，一次说清

# 2) 参考数据：config/organisms/hg38.yaml 里指向你的绝对路径

# 3) 数据：config/config.yaml 里 samples 或 sample_sheet 指向你的 FASTQ

# 4) 先看 DAG
bash run.sh                                # dry-run

# 5) 实跑（USE_CONDA=1 才会让 snakemake 自己建环境，默认用已激活的）
THREADS=32 bash run.sh run

# 6) 只看结果
open results/report/report.html
```

换新数据只改两处：`config/config.yaml` 的 `samples`（或 `sample_sheet` 指向 TSV）、
`config/organisms/<genome>.yaml` 的参考数据路径。代码一行不用动。

---

## 4. 输出清单

| 路径 | 内容 | 谁会用 |
|---|---|---|
| `results/report/report.html` | 三层判断 + QC 表 + 6 张图 | 组会、投稿补充材料 |
| `results/metrics/metrics.tsv` | 五列指标 + 阈值 + PASS/WARN | 论文 Methods 的数字来源 |
| `results/peaks/all/<s>/<s>.clean.narrowPeak` | 主峰集 | 差异分析、注释、浏览器 |
| `results/peaks/nfr/...` | NFR 峰 | footprint 敏感性分析 |
| `results/consensus/consensus.bed` + `membership.tsv` | 统一区间 + 覆盖矩阵 | DiffBind、HOMER |
| `results/consensus/consensus_summits.bed` | 300 bp 固定窗 | motif |
| `results/diffbind/<G1>_vs_<G2>.report.tsv` | 全量差异（未切阈值） | 换阈值重切 |
| `results/diffbind/<G1>_vs_<G2>.{UP,DOWN}.bed` | 差异窗（方向已分开） | motif |
| `results/tobias/bindetect/bindetect_results.txt` | 每个 motif 的 footprint 差异 | TF 结论 |
| `results/tobias/plots/<TF>_aggregate.pdf` | 聚合 footprint 曲线 | 主图 |
| `results/multiqc/multiqc_report.html` | 原始/裁剪后 QC 汇总 | 数据交接 |

---

## 5. 已知限制

- **TOBIAS BINDetect** 的 p 值基于位点间置换，对低丰度 motif 偏乐观，报告里的
  "TF 数"只能当排序，不能当显著性清单。
- **`ATACorrect`** 需要 genome FASTA 与 `--peaks` 同坐标体系；hg19/hg38 混用会直接报错。
- JASPAR 的 TF 命名是"首字母大写其余小写"（`Nrf1`、`Spi1`），与文献全大写写法
  （`NRF1`、`SPI1`）不一致，查结果按大小写不敏感匹配。
- 没做 allele-specific / 拷贝数分层：肿瘤细胞系的克隆性 CNV 会让"可及性差异"
  混入拷贝数效应，讨论时需主动交代。

---

## 6. 参考

- TOBIAS：<https://github.com/loosolab/TOBIAS>
- DiffBind：<https://bioconductor.org/packages/DiffBind/>
- MEME Suite（AME）：<https://meme-suite.org/meme/>
- ENCODE ATAC-seq pipeline：<https://github.com/ENCODE-DCC/atac-seq-pipeline>
- HOMER：<http://homer.ucsd.edu/homer/>
