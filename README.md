# Schema Germline Pipeline

基于 WDL 1.2 的胚系变异检测与注释流程，包含单样本、家系、CNV 基线构建与校正、BAM 预处理以及 VCF 起始注释。运行前按参考版本准备匹配的基因组、索引和注释资源。

## 流程概览

| 流程 | 文件 | 用途 |
|------|------|------|
| SingleWES | `single.wdl` | 单样本全外显子分析 |
| Trio | `trio.wdl` | 家系父母子分析 |
| CNVBaseline | `baseline.wdl` | CNV基线参考构建 |
| CNVBaselineFix | `baseline_fix.wdl` | 使用正常样本校正现有 CNV 基线 |
| PreBam | `preprocess_bam.wdl` | 仅执行 FASTQ 质控、比对与去重（生成 BAM） |
| VCF2Anno | `vcf2anno.wdl` | VCF 起始的 SNP/InDel 注释，支持 GRCh37/GRCh38 |

`BwaAlign` 优先使用 minibwa：参考目录需包含与 FASTA 同名的 `.l2b`、`.mbw` 非空索引，运行节点需支持 AVX2/AVX512、具备 minibwa 且内存大于 16 GiB。选择不受线程数是否达到 16 限制，任务至少申请 32 GiB 内存。无法使用 minibwa 时，仅在标准 BWA 的 `.amb`、`.ann`、`.bwt`、`.pac`、`.sa` 索引完整且 `bwa` 可用时回退，否则明确报错。比对命令失败会使任务失败，不会被下游排序命令掩盖。

工作流使用 GRCh37 或 GRCh38 参考资源时，输入中的 assembly、FASTA、索引和注释资源必须保持一致。示例输入中的路径需要替换为部署环境中的实际路径。VCF2Anno 的参考版本与参数见下文。

离线回归检查：`python -m unittest discover -s tests`（需要 Bash）。

家系流程直接使用 GLNexus 联合分型结果，沿用 1.4.1 的 DeepVariantWES 完整配置，仅将单成员等位基因阈值 min_AQ1 从 35 调为 20；min_AQ2=20、min_GQ=20 及其余参数保持不变。ProbandFamilyVCF 任务定义和测试保留，但不在 trio.wdl 中调用。

## 快速开始

### 1. 环境要求

- Docker
- miniwdl (`pip install miniwdl`)
- 参考基因组数据库

拉取流程
```bash
git clone https://github.com/schemabio/schema-germline.git
```

#### HPC 集群
- Slurm (`pip install miniwdl-slurm`)
- LSF (`pip install miniwdl-lsf`)


#### **参数调整**

所有任务的镜像版本、CPU 与内存已集中管理在 `conf/runtime.*.json` 中（基于 `tasks/types.wdl` 的 `TaskRuntime` 结构体，工作流默认加载 `conf/runtime.32C.json`）。通常只需按宿主机规格选择或调整对应的 `conf/runtime.*.json` 与 `conf/*.cfg`，无需直接修改 `.wdl` 脚本。

### 2. 拉取镜像

```bash
# 核心镜像
docker pull schemabio/germline:latest
docker pull schemabio/gatk:latest
docker pull schemabio/deepvariant:latest
docker pull schemabio/vep:latest
docker pull schemabio/whatshap:latest
docker pull schemabio/mapping:latest
docker pull schemabio/cnvkit:latest
docker pull schemabio/cnvanno:latest
docker pull schemabio/expansionhunter:latest
docker pull schemabio/stranger:latest
docker pull schemabio/automap:latest
docker pull schemabio/tiea_wes:latest
docker pull schemabio/glnexus:latest
docker pull schemabio/peddy:latest
```

> 各镜像 `latest` 标签当前对应的已验证实际版本号见 [docs/image_versions.md](docs/image_versions.md)。

### 3. 准备配置文件

输入参数配置文件示例位于 `inputs/` 目录：

| 文件 | 用途 |
|------|------|
| `inputs/single.json` | 单样本分析参数 |
| `inputs/baseline.json` | CNV基线构建参数 |
| `inputs/baseline_fix.json` | CNV 基线校正参数 |
| `inputs/trio.json` | 家系父母子构建参数 |

miniwdl 运行配置文件示例位于 `conf/` 目录：

| 文件 | 环境 |
|------|------|
| `conf/local.cfg` | 本地单机 |
| `conf/slurm.cfg` | Slurm 集群 |
| `conf/lsf.cfg` | LSF 集群 |

任务运行时资源与镜像配置文件位于 `conf/` 目录（所有工作流默认通过 `runtime_config = "conf/runtime.32C.json"` 加载）：

| 文件 | 适用规格与说明 |
|------|----------------|
| `conf/runtime.32C.json` | 32 核服务器默认配置（高吞吐，`BwaAlign`/`FastDup` 28C、`DeepVariant` 24C） |
| `conf/runtime.16C.json` | 16 核服务器配置（适配 16C / 32~64 GiB 内存节点） |
| `conf/runtime.local.json` | 本地 PC / WSL2 桌面防卡死配置（面向 8C/16T、32 GiB 宿主机，限制并发线程与内存预约，保留日常交互余量） |

#### 批量修改配置与镜像版本

可使用 `scripts/update_conf.py` 一键查看或批量修改 `conf/` 下所有 `.json` 和 `.cfg` 中的配置（纯 Python 标准库，仅做精确值匹配，保留原格式与注释）：

```bash
# 查看 conf/ 中当前使用的全部镜像及分布
python scripts/update_conf.py --list

# 按旧值 -> 新值一键替换 conf/ 中所有引用（涵盖 runtime.*.json 与 *.cfg）
python scripts/update_conf.py schemabio/germline:v0.3.0 schemabio/germline:v0.3.1

# 按镜像仓库名直接升级到指定 tag（无需先查当前旧版本号）
python scripts/update_conf.py --image schemabio/germline:v0.3.1
# 或分开传参：
python scripts/update_conf.py --image schemabio/germline --tag v0.3.1

# 修改指定任务字段（支持 container / cpu / memory / __comment__，可用 --files 限定文件）
python scripts/update_conf.py --task DeepVariant --field cpu --value 16 --files runtime.32C.json

# 任意修改命令均可加 --dry-run / -n 仅预览变更不落盘
python scripts/update_conf.py schemabio/germline:v0.3.0 schemabio/germline:v0.3.1 --dry-run
```

> **注意**: BWA索引文件需与fasta同目录同前缀，无需单独配置。

### 4. 运行流程

所有工作流默认使用 `conf/runtime.32C.json`；在 16 核服务器或本地 PC 上运行时，可通过命令行参数 `runtime_config=conf/runtime.16C.json` 或 `runtime_config=conf/runtime.local.json`（或在输入 JSON 中配置 `runtime_config`）切换规格。

#### 单样本分析

```bash
miniwdl run single.wdl \
    --cfg conf/local.cfg \
    -i inputs/single.json \
    runtime_config=conf/runtime.32C.json \
    --dir /mnt/data/output \
    -p /path/to/schema-germline
```

#### CNV基线构建

```bash
miniwdl run baseline.wdl \
    --cfg conf/local.cfg \
    -i inputs/baseline.json \
    --dir /mnt/data/output \
    -p /path/to/schema-germline
```

#### 家系父母子分析

```bash
miniwdl run trio.wdl \
    --cfg conf/local.cfg \
    -i inputs/trio.json \
    --dir /mnt/data/output \
    -p /path/to/schema-germline
```

## VCF 起始的 SNP/InDel 注释

`vcf2anno.wdl` 提供 `VCF2Anno` 工作流，输入已有 VCF，复用当前 VEP 116 和 `GERMLINE.SNPInDelReport`。不需要 FASTQ、BAM、BED 或 CNV 基线，不重新检出变异或定相，不执行其他变异类型分析。输入 VCF 中的线粒体 SNP/InDel 可进入同一注释报表。

### 镜像与参数

沿用 `single.wdl` 的镜像内固定路径调用方式，新增两个脚本：

- `/opt/schema-germline/scripts/initialize_vcf.py`：样本提取、VCF 初始化和规范化。
- `/opt/schema-germline/scripts/infer_vcf_sex.py`：根据拆分前 X 染色体变异记录推算性别。

报表继续调用 `/opt/schema-germline/scripts/vep_report.py`。发布的 germline 镜像须封装当前版本的这三个脚本；不通过 WDL `File` 输入传入脚本。当前默认镜像名沿用 `schemabio/germline:v0.3.0`，VEP 镜像沿用 `schemabio/vep:116.0`。

hg19/hg38 使用同一份 WDL，不维护两套 JSON；参考配置由 Octopus 注入：

| 输入 | 说明 |
| --- | --- |
| `prefix` | 输出前缀，字母或数字开头，允许字母、数字、点、下划线、连字符，最多 128 字符 |
| `vcf` | 普通 VCF、gzip 或 BGZF 压缩 VCF，不要求输入索引 |
| `assembly` | hg19 对应 `GRCh37`；hg38 对应 `GRCh38` |
| `fasta` / `ref_dir` | 参考序列名称及其目录，必须存在对应 `.fai`；与 single 一样使用 `basename(fasta)` |
| `cache_dir` / `schema_bundle` | 对应组装的 VEP 116 merged cache 和现有注释库 |
| `sample_name` | 可选；单样本自动选择，多样本必须明确指定，不支持 sites-only VCF |
| `threads` | VEP worker 数，默认 8；VEP 内存沿用 `threads × 3 GiB`（本地 PC 建议设为 4） |
| `clinvar_version` | 默认 `20260415`，资源命名沿用当前 VEP 配置 |
| `runtime_config` | 运行时配置 JSON，默认 `conf/runtime.32C.json`，可切换为 `conf/runtime.16C.json` 或 `conf/runtime.local.json` |

参考库沿用当前流程的 ClinVar、cytoBand、gnomAD v4.1、Pangolin、EVOScore2 和 AlphaMissense v3 及所需索引。输入坐标、FASTA、cache 和资源必须属于同一组装，不执行 liftover；染色体名称统一不代表自动转换参考版本。

### 预处理与报表

初始化按 FASTA `.fai` 处理 `chr1/1`、`chrX/X`、`chrM/M/MT` 等别名，重建 contig 头信息。非标准 contig 必须与参考精确匹配，未知或歧义 contig、长度冲突、REF 不匹配均明确失败。

提取指定样本并去除未使用 ALT，随后使用 bcftools 进行 REF 校验、左对齐、共同碱基裁剪、多等位拆分、排序、BGZF 压缩和 TBI 索引。拆分重映射 GT/AD 等字段，保留源数据中可用的相位信息，不重新定相。原多等位描述记录在 `VCF2ANNO_ORIG` 中。

只保留该样本完整 GT 且实际携带的 SNP/InDel；跳过纯参考、缺失或部分缺失 GT、符号 ALT、`*`、参考区块及等长多碱基替换。一个记录内混合不同类型 ALT 时，只保留实际携带的受支持等位基因。多倍体或非法 GT 明确报错。不会将 MNV 原子化为 SNP，也不自动去重。

默认不按 FILTER 或 QUAL 丢弃记录，保留非 PASS、QUAL `.` 和 `0`。旧 CSQ 在重新注释前移除。VEP 使用自身并行，避免旧的染色体拆分/合并路径。注释发布前比较变异、GT、QUAL、FILTER，并核对报表数量，防止 VEP 或报表静默漏记录。

新流程对现有 `SNPInDelReport` 显式传入推算性别和 `external_vcf=true`，开启不过滤 QUAL、保留实际杂合 X/Y 的规则。原 single/trio 仍从 SRY 计数判断，默认过滤和合子状态行为不变。

### 性别推算口径

统计所选样本、拆分多等位前的有效 X 染色体 SNP/InDel 原始记录；每条输入记录最多计一次，包含 PAR 区域，不按 ALT 或转录本重复计数。

- `x_sum`：GT 完整且携带实际受支持 ALT 的 X 记录数。
- `x_hom`：二倍体纯合非参考记录数，如 `1/1`、`1|1`、`2/2`；`1/2` 不计入。
- `x_haploid_alt`：单倍体 ALT 记录数，如 `1`，单独记录。
- 比例为 `(x_hom + x_haploid_alt) / x_sum`。

默认 `sex_min_sites=100`、`female_max_ratio=0.5`、`male_min_ratio=0.7`。位点足够时，比例 ≤50% 推算女性，≥70% 推算男性，中间为未知；不足 100 个有效 X 位点或没有有效 X 位点也标记未知。三个参数均可配置，要求最小位点数 ≥1 且 `0 <= female_max_ratio < male_min_ratio <= 1`。

**由 VCF 的 X 染色体位点比例推算，可能受 X 染色体变异、检测区域及变异检出方式影响。** 这些经验阈值不等同于核型鉴定。结果保留计数、比例、阈值、推算结果、未知原因和该提示。

推算不修改 GT。实际杂合 X/Y 保留 `Het`；男性纯合 ALT 或显式单倍体 ALT 的 X/Y 可标记 `Hemi`。未知时二倍体纯合仍为 `Hom`，不默认套用女性或男性推断。

### 输出与验证

工作流输出规范化 VCF/TBI、VEP VCF/TBI、兼容现有列结构的 `.snv_indel.txt`、预处理统计 JSON、性别推算 JSON/TXT，以及包含各输出、统计与 `vep_skipped` 的 summary。没有有效变异时跳过 VEP，产生空 VCF、有效索引和仅有表头的报表，摘要明确标记跳过。

```bash
miniwdl check vcf2anno.wdl
python -m unittest discover -s tests
```

回归测试使用小型人工参考、真实 bcftools 和与 WDL 相同的命令验证初始化、推算及报表。非空报表测试使用合成 CSQ，不替代真实 hg19/hg38 注释库的完整 VEP 测试。测试应使用封装当前脚本的 germline 镜像；镜像外运行需安装 bcftools、pandas 和 openpyxl。

## 项目结构

```
schema-germline/
├── single.wdl              # 单样本全外显子流程
├── trio.wdl                # 家系父母子流程
├── baseline.wdl            # CNV 基线构建流程
├── baseline_fix.wdl        # CNV 基线增量校正流程
├── preprocess_bam.wdl      # BAM 预处理子流程
├── vcf2anno.wdl            # VCF 起始注释流程
├── tasks/                  # WDL 1.2 任务模块
│   ├── types.wdl           # TaskRuntime / MetaFasta 结构体定义
│   ├── fastp.wdl           # 质控过滤
│   ├── bwamem.wdl          # BWA / minibwa 比对
│   ├── fastdup.wdl         # 标记重复（FastDup）
│   ├── sambamba.wdl        # 标记重复（Sambamba，备用）
│   ├── samtools.wdl        # SAMtools 工具
│   ├── xamdst.wdl          # 质控统计
│   ├── gatk.wdl            # GATK 工具
│   ├── deepvariant.wdl     # DeepVariant
│   ├── deeptrio.wdl        # DeepTrio（备用）
│   ├── whatshap.wdl        # 定相
│   ├── vep.wdl             # 变异注释
│   ├── vcf2anno.wdl        # VCF 预处理与性别推算
│   ├── cnvkit.wdl          # CNV 分析
│   ├── cnvanno.wdl         # CNV 注释
│   ├── expansionhunter.wdl # STR 检测
│   ├── stranger.wdl        # STR 注释
│   ├── automap.wdl         # ROH / UPD
│   ├── tiea_wes.wdl        # 转座子分析
│   ├── germline.wdl        # 通用工具与报表
│   ├── peddy.wdl           # 家系验证
│   └── glnexus.wdl         # 家系 GVCF 合并
├── conf/                   # 引擎与任务运行时配置
│   ├── local.cfg           # 本地单机 miniwdl 配置
│   ├── slurm.cfg           # Slurm 集群配置
│   ├── lsf.cfg             # LSF 集群配置
│   ├── runtime.32C.json    # 32 核服务器运行时配置（默认）
│   ├── runtime.16C.json    # 16 核服务器运行时配置
│   └── runtime.local.json  # 本地 PC / WSL2 防卡死配置
├── docs/                   # 维护文档
│   └── image_versions.md   # 容器镜像实际版本清单
├── scripts/                # 流程脚本与运维工具
│   ├── update_conf.py      # conf/ 镜像与配置一键批量更新脚本
│   └── ...                 # 报表生成、CNV/VCF/ROH/UPD 处理脚本
├── inputs/                 # 输入示例
│   ├── single.json
│   ├── trio.json
│   ├── baseline.json
│   └── baseline_fix.json
├── tests/                  # 离线回归测试
└── assets/                 # 参考注释与示例资源
    ├── gencc-submissions.xlsx
    ├── mitophen.json
    ├── ped_example.txt
    ├── pengelly_snp.txt
    └── transcripts.json
```

## 参考数据库下载

按需在 [HuggingFace](https://huggingface.co/datasets/pzweuj/SchemaBio_Bundle) 下载对应版本的参考数据库，以 hg38 为例：

```bash
# 使用 huggingface-cli 下载（推荐）
pip install huggingface_hub
huggingface-cli download pzweuj/SchemaBio_Bundle --repo-type dataset --include "hg38/*" --local-dir ./database

# 或使用 git clone
git clone https://huggingface.co/datasets/pzweuj/SchemaBio_Bundle ./database
```

建议储存路径：

```bash
cd database

# 解压参考基因组
gunzip Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz

# Schema Bundle
mkdir -p schema_bundle
mv hg38* schema_bundle/

# Bed
mkdir -p bed
mv Gencode.GRCh38.cnvkit.target.bed bed/

# 解压 VEP cache
mkdir vep
tar -zxvf homo_sapiens_merged_vep_116_GRCh38.tar.gz -C vep
rm homo_sapiens_merged_vep_116_GRCh38.tar.gz

# 可选，建立 bwa-mem2 索引
bwa-mem2 index Homo_sapiens.GRCh38.dna.primary_assembly.fa
```

## CNVGene robustness checks

Run the synthetic CBS and command-line regression suite from this repository:

```bash
python3 -m unittest discover -s tests -p test_gene_level_segment.py -v
python3 -m unittest discover -s tests -p test_cnv_chain.py -v
```

CBS validates both candidate segment lengths before computing sample variance;
segments with exactly `--min-bins` observations on each side are allowed. Empty
in-memory chromosomes produce no segments. The CLI rejects an empty target set,
malformed CNR rows, non-finite values, negative depth/weights, and invalid CBS
parameters with an explicit error instead of emitting a successful empty report.
All-zero weights retain the existing unweighted fallback. Gene-to-segment
membership uses the gene's observed bin indices, so intron-spanning sparse genes
are retained even when each segment covers less than 10% of the genomic span.
The geometric coverage ratio remains a reported metric. Missing bin-to-segment
coverage is an explicit internal contract error. CNV call thresholds and the
existing statistical formulas are unchanged.

The same CNR input validation applies to CNVRegion. It rejects empty or invalid
inputs before averaging, validates positive merge sizes/counts, and rejects
non-finite copy-number results. The initial baseline workflow validates both
FASTQ array lengths before computing thread counts or starting scatter work.
CNVkit command blocks stop immediately if any command fails.

CNVAnno's WDL command normalizes DEL/DUP only for the annotator input and restores
the original columns afterward. It checks record count, ordering and original
column preservation before atomically publishing the annotation output. This
adapter is embedded in WDL; it does not require a new CNVAnno image or alter its
scoring implementation. Germline scripts still require an updated germline image.

The Octopus TSV fallback must be released with the corresponding importer/model
changes. It now stores median, standard deviation, absolute CN, bin/segment counts,
coverage, confidence and p-value in their actual fields. Unknown TSV layouts are
rejected rather than coerced into legacy fields. The backend migration adds the
new nullable metric columns; it does not repair previously imported data. Existing
incorrect historical rows require a separate re-import from their source files.

The WDL CNVGene task executes
`/opt/schema-germline/scripts/gene_level_segment.py` **inside its workflow Docker
image**. Updating a host checkout alone does not update this task. Include the
fixed script when publishing the germline image, then update the image used by
compute nodes before retrying a failed task. The regression suite uses synthetic
data and does not establish clinical validity.

## License

MIT
