# 容器镜像实际版本清单

`conf/` 目录下的运行时配置（`runtime.32C.json`、`runtime.16C.json`、`runtime.local.json`）及引擎配置（`local.cfg`、`lsf.cfg`、`slurm.cfg`）统一使用 `latest`（`DeepTrio` 为 `deeptrio-latest`）以便日常维护。

本文档用于记录当前 `latest` 标签对应的**实际已验证版本号**，便于问题回溯、生产锁定版本以及离线镜像同步。

## 当前版本清单

> 更新日期：2026-12-21

| 镜像仓库 | `conf/` 配置标签 | 当前实际版本（已验证） | 对应任务 / 配置文件 | 备注 |
|---|---|---|---|---|
| `schemabio/germline` | `latest` | `v0.3.0` | `Germline`、`GermlineLight`、`CreateMitoBed`、`FingerPrint`、`SplitVcf`、`UniversalMergeVcfs`、`SNPInDelReport`、`InitializeVcf`、`IndexAnnotatedVcf`；`local.cfg` / `lsf.cfg` / `slurm.cfg` | 封装核心报表与预处理脚本 |
| `schemabio/mapping` | `latest` | `v1.2.0` | `Fastp`、`BwaAlign`、`FastDup`、`Xamdst`、`MtXamdst`、`SamtoolsSexCheck` | 含 `fastp`、`minibwa`、`bwa`、`fastdup`、`xamdst`、`samtools` |
| `schemabio/gatk` | `latest` | `4.6.2.0` | `GATK`、`MitochondrialMutect2`、`LeftAlignAndTrimVariants`、`CollectQCMetrics` | GATK / Picard 工具链 |
| `schemabio/cnvkit` | `latest` | `0.9.13.2` | `CNVKit`、`CNVKitCoverage`、`CNVKitReference` | CNV 覆盖度与基线建模 |
| `schemabio/vep` | `latest` | `116.0` | `VEP`、`VEP_Parallel`、`MtVEP`、`MeiVEP` | Ensembl VEP 116 + 自定义插件 |
| `schemabio/deepvariant` | `latest` | `1.10.0` | `DeepVariant` | 胚系 SNP/InDel 检测 |
| `google/deepvariant` | `deeptrio-latest` | `deeptrio-1.10.0` | `DeepTrio`（备用，未在 `trio.wdl` 中默认调用） | Docker Hub 上 `google/deepvariant:latest` 为 DeepVariant，DeepTrio 须使用 `deeptrio-latest` |
| `schemabio/glnexus` | `latest` | `v1.4.1` | `GLNexus` | 家系 GVCF 联合分型 |
| `schemabio/whatshap` | `latest` | `2.8` | `Whatshap` | 单倍型定相 |
| `schemabio/cnvanno` | `latest` | `v0.0.2` | `CNVAnno` | CNV 临床注释 |
| `schemabio/expansionhunter` | `latest` | `5.0.0` | `ExpansionHunter` | STR 动态突变检测 |
| `schemabio/stranger` | `latest` | `v0.10.0.1` | `Stranger` | STR 结果注释 |
| `schemabio/automap` | `latest` | `1.3` | `AutoMap` | ROH 连续纯合区检测 |
| `schemabio/tiea_wes` | `latest` | `2.0.1` | `TIEA_WES` | 转座子插入（MEI）检测 |
| `schemabio/peddy` | `latest` | `0.4.8` | `Peddy` | 家系亲缘与性别校验 |

## 常用维护操作

### 1. 拉取当前精确版本并重新打标为 `latest`（适合生产/离线固化）

```bash
docker pull schemabio/germline:v0.3.0          && docker tag schemabio/germline:v0.3.0          schemabio/germline:latest
docker pull schemabio/mapping:v1.2.0           && docker tag schemabio/mapping:v1.2.0           schemabio/mapping:latest
docker pull schemabio/gatk:4.6.2.0             && docker tag schemabio/gatk:4.6.2.0             schemabio/gatk:latest
docker pull schemabio/cnvkit:0.9.13.2          && docker tag schemabio/cnvkit:0.9.13.2          schemabio/cnvkit:latest
docker pull schemabio/vep:116.0                && docker tag schemabio/vep:116.0                schemabio/vep:latest
docker pull schemabio/deepvariant:1.10.0       && docker tag schemabio/deepvariant:1.10.0       schemabio/deepvariant:latest
docker pull google/deepvariant:deeptrio-1.10.0 && docker tag google/deepvariant:deeptrio-1.10.0 google/deepvariant:deeptrio-latest
docker pull schemabio/glnexus:v1.4.1           && docker tag schemabio/glnexus:v1.4.1           schemabio/glnexus:latest
docker pull schemabio/whatshap:2.8             && docker tag schemabio/whatshap:2.8             schemabio/whatshap:latest
docker pull schemabio/cnvanno:v0.0.2           && docker tag schemabio/cnvanno:v0.0.2           schemabio/cnvanno:latest
docker pull schemabio/expansionhunter:5.0.0    && docker tag schemabio/expansionhunter:5.0.0    schemabio/expansionhunter:latest
docker pull schemabio/stranger:v0.10.0.1       && docker tag schemabio/stranger:v0.10.0.1       schemabio/stranger:latest
docker pull schemabio/automap:1.3              && docker tag schemabio/automap:1.3              schemabio/automap:latest
docker pull schemabio/tiea_wes:2.0.1           && docker tag schemabio/tiea_wes:2.0.1           schemabio/tiea_wes:latest
docker pull schemabio/peddy:0.4.8              && docker tag schemabio/peddy:0.4.8              schemabio/peddy:latest
```

### 2. 如需将 `conf/` 临时回锁到指定版本

可直接使用 `scripts/update_conf.py` 一键切换，例如：

```bash
# 将单个镜像锁定回具体版本
python scripts/update_conf.py --image schemabio/germline:v0.3.0

# 升级或恢复回 latest
python scripts/update_conf.py --image schemabio/germline:latest

# 查看当前 conf/ 中全部镜像引用
python scripts/update_conf.py --list
```

## 变更记录

| 日期 | 镜像 | 版本变更 | 说明 |
|---|---|---|---|
| 2026-12-21 | 全部 15 个镜像 | 固定版本 → `latest`（`DeepTrio` → `deeptrio-latest`） | 初始化独立版本清单，统一 `conf/` 配置为最新标签 |
