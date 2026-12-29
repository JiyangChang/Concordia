# 更新记录

[English](CHANGELOG.md) | 中文（中英文两版内容相同，修改时请同步）

## 未发布（计划为 v0.2.0）

来自 SLURM 集群上一次全基因组测试的修复：3.7 Gb 的海草基因组，重复序列占 71%，只有短读。

### 修复的结果错误

- **5′ 端不完整模型的 CDS phase：** 修正步骤和最终重命名把每个转录本的 CDS phase 都从 0 重新计算，5′ 端不完整的 EVM 模型
  因此读框错位（测试中 493 个蛋白含内部终止）。现在保留起始 phase；报告和日志会对含内部终止的转录本给出警告。
- **LINE / RepeatModeler 库为空：** 只有 Dfam 根分区时缺少家族共识序列，EDTA 内部 RepeatModeler 的分类步骤失败，EDTA 却不报错，
  继续以空的 LINE 和 RepeatModeler 库运行。下载脚本现在会下载共识序列组件文件（`dfam_components` 步骤），FamDB 检查要求能导出
  共识序列，并检查 EDTA 的原始库（`01_Repeat/stats/edta_raw_library.tsv`，报告中警告）。
- **无 RNA-seq：** BRAKER4 的 `*_rnaseq` 支持列（EP 模式下来自蛋白 hints）不再被当作 RNA 证据。

### 结果检查更完善

- **污染：** OMArk 把最终蛋白中超过 `qc.contamination_warn`（2%）判为污染时，报告给出警告并列出疑似污染的序列（长度、GC、
  基因密度；只报告）。
- **只有短读：** 修正规则 R3 / R4 只在 EviAnn 的 CDS 不短于 EVM 的 `refine.sr_replace_min_cds_fraction`（0.9）、且 EVM 模型
  没有全长蛋白支持（`refine.sr_replace_protein_guard`）时才替换 EVM。报告按规则列出修正前后的 BUSCO 变化。
- **链特异性：** 由剪接位点序列推断每个短读样本的链特异性，与样本表不一致时报告中警告。

### 资源与集群

- 所有步骤都从 `config.yaml` 的 `resources` 读取线程 / 内存 / 运行时间（另有 17 个步骤的内置默认值，其余用 `resources.default`）；
  重试时内存和运行时间乘以 `resources.retry_factor`（1.5）。
- 部署指南加入按基因组大小的资源参考表；RepeatMasker 默认 64G。
- GeMoMa 的 JVM 堆为其内存的 `gemoma.jvm_fraction`（0.7）（原来是内存 − 2 GB，mmseqs 几乎没有内存可用）。
- 报告从 SLURM 的 `sacct` 读取峰值内存和内存不足的尝试（每一步都记录作业号），不再根据会低估的 benchmark 建议调低内存。
- StringTie 和 GeMoMa（mmseqs2）检查 CPU 的 AVX2 标志；老节点按步骤排除（`set-resources`）。
- 启动时检查 BRAKER4 子模块；之前各次尝试的日志保存为 `.attempt<N>`；`scripts/watch_snakemake.sh` 在主进程疑似卡住时提醒。

### 第二次集群测试的修复（*Carex*，333 Mb，只有短读）

- 基因组 FASTA 中有超过 1 Mb 的行（每条染色体一行）时，自动写出折行的副本；之前 BUSCO 基因组模式会因 Java 内存不足而失败。
- 失败尝试的日志现在确实会保留（`.attempt<N>`）：Snakemake 在下一次尝试开始前就删除日志，因此改为在失败时保存。
- 使用 SLURM profile 时，`resources.default` 的内存也会生效（之前用的是 profile 的 `mem_mb: 8000`）；profile 的 `set-resources`
  中 `runtime: "20h"` 这样的写法不再被忽略。
- 提高默认内存：merge_bam 32G，fastp、sr_junctions 和 interproscan_merge 16G。
- `scripts/watch_snakemake.sh` 连续三次检查都满足才提醒，并且只统计本流程的步骤作业。
- EVM 或最终注释的 BUSCO 完整度比 EviAnn、BRAKER4 或 GeMoMa 低 1 个百分点以上时，报告给出警告。已知限制：EVM 会剔除 40% 以上
  被重复序列覆盖的外显子，TE 库中混有基因片段时会丢失真基因。
- 部署指南：BUSCO 服务器连不上时如何使用本地数据集。

### 已有分析的更新

- 很多规则有改动，Snakemake 会因代码变化重跑大部分步骤。只重跑这些修复需要的部分：`--rerun-triggers mtime input --forcerun refine`
  （修正、最终结果、功能注释和报告；GeMoMa、EDTA、BRAKER4 等保留）。
- 如果 `01_Repeat/stats/edta_raw_library.tsv`（或报告）显示 LINE / RepeatModeler 库为空：补充 Dfam 组件文件
  （`scripts/download_databases.sh` 的 `dfam_components` 步骤），重跑 EDTA（`--forcerun edta`；大基因组需要几天）。

## v0.1.0（2026-11-20）

首个发布版本。

### 流程

- **输入：** 基因组组装；RNA-seq 可以是短读和 / 或长读（PacBio Iso-Seq / HiFi、ONT cDNA / dRNA），也可以完全没有
  （`rna.allow_none: true`）；同源物种的基因组和注释；OrthoDB 蛋白。
- **00_Data：** 输入检查（序列名、同源注释只保留蛋白编码基因）、组装质量（连续性、BUSCO 基因组模式、LAI、端粒；可选
  Merqury 和 FCS-GX）、reads 质控。
- **01_Repeat：** EDTA 构建 TE 库并注释，RepeatMasker 软屏蔽，重复序列统计。
- **02_RNA：** HISAT2 / minimap2 比对、StringTie 组装、EviAnn 注释（每个样本一行输入，可用 `tissue` / `sample_group`
  列合并重复样本），输出编码基因和 lncRNA。
- **03_Ab_initio：** BRAKER4（git 子模块，嵌套 Snakemake，Apptainer 容器），模式按数据自动选择：dual / ETP / IsoSeq / EP。
- **04_Homology：** 每个同源物种单独运行 GeMoMa（再用 GAF 合并），以及 miniprot 蛋白比对。
- **05_EVM：** EVidenceModeler 整合（可做权重调优，默认关闭）；与 EviAnn 比较修正（R1–R6 规则：UTR、可变剪接、补入 /
  替换 / 拆分 / 融合基因，RNA 支持按长读或短读判断）；TE 与长度过滤（有 RNA 证据的短基因保留）；按染色体命名；导出主结果
  （每个基因一个转录本）和全部异构体。
- **06_Function：** InterProScan（分块运行，合并为一个 TSV / GFF3）和 eggNOG-mapper；GO、KEGG、COG 统计。
- **每个注释来源的质控：** BUSCO、OMArk、AGAT；可选与参考注释比较。
- **07_Report：** 中英文两份独立的 HTML 报告，每一步都有表和图；各注释来源对比（BUSCO 和 OMArk 图）、软件版本，以及每个
  作业的运行时间和资源用量，并给出 `resources` 的调整建议。
- 每一步都把命令写成脚本（`<步骤>/scripts/`），并记录日志、软件版本和 benchmark。
- 下载目录中缺少的 BUSCO 数据集自动下载；按自身中间文件断点续跑的工具（EDTA、EviAnn、EVidenceModeler）只在命令和输入
  都没变时续跑。
- 可在单机或 SLURM 上运行（profile 在 `profiles/`，完整示例见 `docs/example_slurm.zh.md`）；启动时检查 SLURM 的 `cores`
  设置和 `default-resources` 的值。

### 运行要求

- Snakemake 8.18.2 与 snakemake-executor-plugin-slurm 2.6.0（BRAKER4 测试过的版本），`setuptools<81`。
- BRAKER4 子模块固定在 commit 6a5ee16；Apptainer（或 Singularity 3.x）。
- conda 环境按 `workflow/envs/*.yaml` 建立（默认 7 个）。
- 运行节点的 CPU 需支持 AVX2（bioconda 的 StringTie 构建需要）。
- 数据库：见 `scripts/download_databases.sh` 和 `docs/deployment_guide.zh.md`。

### 已测试

- 辣木（*Moringa oleifera*）13 号染色体（13.2 Mb），工作站上从头运行，分别使用四种 RNA 数据：短读 + 长读、仅短读、
  仅长读、无 RNA-seq。
- 辣木全基因组（236 Mb），SLURM 集群：20,394 个蛋白编码基因、772 个 lncRNA，BUSCO 98.3%（eudicotyledons_odb12），
  92.5% 的基因有功能注释。

### 已知限制

- EDTA / EviAnn / EVidenceModeler 的断点续跑检查在只改线程数时也会判定为"已变化"，工具会从头开始。
- `gemoma.ere_long_reads`（用长读作为 GeMoMa 的 RNA 证据）为实验性选项，默认关闭。
- 只有 ONT 数据时以 `bam_isoseq` 交给 EviAnn（暂定方案）；ONT reads 不进入 BRAKER4。
- EviAnn 只输出至少在 2 个 RNA 样本中检测到的 lncRNA。
- "运行时间与资源"一节不统计 BRAKER4 容器内的进程；请以 SLURM 的 `sacct` 为准。
