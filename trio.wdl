version 1.2

# 只适用于子父母三人家系
# miniwdl run /home/ubuntu/schema-germline/trio.wdl -p /home/ubuntu/schema-germline --cfg /home/ubuntu/schema-germline/conf/local.cfg -i /home/ubuntu/schema-germline/inputs/trio.json --dir /mnt/data/output
import "tasks/types.wdl"
import "tasks/fastp.wdl" as FASTP
import "tasks/bwamem.wdl" as BWAMEM
import "tasks/gatk.wdl" as GATK
import "tasks/whatshap.wdl" as WHATSHAP
import "tasks/vep.wdl" as VEP
# import "tasks/sambamba.wdl" as SAMBAMBA
import "tasks/fastdup.wdl" as FASTDUP
import "tasks/samtools.wdl" as SAMTOOLS
import "tasks/xamdst.wdl" as XAMDST
import "tasks/deepvariant.wdl" as DEEPVARIANT
import "tasks/germline.wdl" as GERMLINE
import "tasks/tiea_wes.wdl" as TIEAWES
import "tasks/cnvkit.wdl" as CNVKIT
import "tasks/expansionhunter.wdl" as EXPANSIONHUNTER
import "tasks/stranger.wdl" as STRANGER
import "tasks/automap.wdl" as AUTOMAP
import "tasks/cnvanno.wdl" as CNVANNO
import "tasks/glnexus.wdl" as GLNEXUS
import "tasks/peddy.wdl" as PEDDY

struct MetaFasta {
    Array[String] members
    Array[File] read_1
    Array[File] read_2
}

# 输出类型定义
struct PipelineSummary {
    String prefix
    String status
    String pipeline
    String version
    Array[String] members
    Array[File] bam
    Array[File] bai
    File bed
    Array[File] qc_result
    File vcf_raw
    File vcf_raw_tbi
    File mt_vcf
    File mt_vcf_tbi
    File snp_indel
    File mt
    File cnv_region
    File cnv_gene
    File cnv_raw
    File str
    File mei
    File roh
    File upd
    File peddy
}

workflow TrioWES {
    input {
        String prefix
        MetaFasta meta_info
        String fasta
        File bed
        Int flank_size
        String assembly
        File cnvkit_reference
        File ped
        Int sry_sex_cutoff
        Float cnv_del_threshold = 1.5
        Float cnv_dup_threshold = 2.5
        Int cnv_bin_size = 20000
        Directory ref_dir
        Directory cache_dir
        Directory schema_bundle
        File runtime_config = "conf/runtime.local.json"
    }

    # 参数调整
    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)
    String clinvar_version = '20260415'

    # bed 文件调整
    call GERMLINE.FixBed as FixBed {
        bed = bed,
        runtime_cfg = if contains_key(runtime_map, "FixBed") then runtime_map["FixBed"] else runtime_map["Germline"]
    }
    call GERMLINE.CreateMitoBed as CreateMitoBed {
        prefix = prefix,
        runtime_cfg = if contains_key(runtime_map, "CreateMitoBed") then runtime_map["CreateMitoBed"] else runtime_map["Germline"]
    }

    # 批量管线
    scatter (i in range(length(meta_info.members))) {

        # BAM文件生产线
        call FASTP.Fastp as Fastp {
            prefix = meta_info.members[i],
            read_1 = meta_info.read_1[i],
            read_2 = meta_info.read_2[i],
            runtime_cfg = runtime_map["Fastp"]
        }
        call BWAMEM.BwaAlign as BwaAlign {
            prefix = meta_info.members[i],
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            runtime_cfg = runtime_map["BwaAlign"]
        }
        call FASTDUP.FastDup as Markdup {
            prefix = meta_info.members[i],
            bam = BwaAlign.out_bam,
            bai = BwaAlign.out_bai,
            runtime_cfg = runtime_map["FastDup"]
        }

        # 质控线路
        call SAMTOOLS.SamtoolsSexCheck as SamtoolsSexCheck {
            prefix = meta_info.members[i],
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            assembly = assembly,
            runtime_cfg = runtime_map["SamtoolsSexCheck"]
        }
        call XAMDST.Xamdst as Xamdst {
            prefix = meta_info.members[i],
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            bed = FixBed.fixed_bed,
            runtime_cfg = runtime_map["Xamdst"]
        }
        call XAMDST.Xamdst as MtXamdst {
            prefix = meta_info.members[i],
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            bed = CreateMitoBed.mito_bed,
            runtime_cfg = if contains_key(runtime_map, "MtXamdst") then runtime_map["MtXamdst"] else runtime_map["Xamdst"]
        }
        call GATK.CollectQCMetrics as CollectQCMetrics {
            prefix = meta_info.members[i],
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            bed = FixBed.fixed_bed,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["CollectQCMetrics"]
        }
        call GERMLINE.FingerPrint as FingerPrint {
            prefix = meta_info.members[i],
            fasta = ref_fasta_name,
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            assembly = assembly,
            ref_dir = ref_dir,
            runtime_cfg = if contains_key(runtime_map, "FingerPrint") then runtime_map["FingerPrint"] else runtime_map["Germline"]
        }
        call GERMLINE.QCReport as QCReport {
            prefix = meta_info.members[i],
            fastp_stats = Fastp.json_report,
            xamdst_json = Xamdst.xamdst_report,
            mt_xamdst_json = MtXamdst.xamdst_report,
            fingerprint_result = FingerPrint.fingerprint_json,
            gatk_metric = CollectQCMetrics.summary,
            hs_metric = CollectQCMetrics.hs_metric,
            sry_result = SamtoolsSexCheck.SRY_count,
            sry_cutoff = sry_sex_cutoff,
            stat_file = Markdup.fastdup_stats,
            runtime_cfg = if contains_key(runtime_map, "QCReport") then runtime_map["QCReport"] else runtime_map["Germline"]
        }

        # DeepVariant 变异检测
        call DEEPVARIANT.DeepVariant as DeepVariant {
            prefix = meta_info.members[i],
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            fasta = ref_fasta_name,
            bed = FixBed.fixed_bed,
            flank_size = flank_size,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["DeepVariant"]
        }
    }

    # SNP InDel 分析 - GLNexus 合并各样本 GVCF
    call GLNEXUS.GLNexus as GLNexus {
        prefix = prefix,
        gvcf = DeepVariant.gvcf,
        gvcf_tbi = DeepVariant.gvcf_tbi,
        runtime_cfg = runtime_map["GLNexus"]
    }

    # 亲缘关系计算
    call PEDDY.Peddy as Peddy {
        prefix = prefix,
        vcf = GLNexus.out_vcf,
        vcf_idx = GLNexus.out_tbi,
        ped = ped,
        assembly = assembly,
        runtime_cfg = runtime_map["Peddy"]
    }

    # 多线程的whatshap加速处理
    call GERMLINE.SplitVcf as SplitVcfHap {
        vcf = GLNexus.out_vcf,
        runtime_cfg = if contains_key(runtime_map, "SplitVcf") then runtime_map["SplitVcf"] else runtime_map["Germline"]
    }

    scatter (i in range(length(SplitVcfHap.split_vcfs))) {
        call WHATSHAP.Whatshap as Whatshap {
            prefix = "~{prefix}.part~{i}",
            bam = Markdup.markdup_bam[0],
            bai = Markdup.markdup_bai[0],
            vcf = SplitVcfHap.split_vcfs[i],
            vcf_tbi = SplitVcfHap.split_vcf_tbis[i],
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            runtime_cfg = runtime_map["Whatshap"]
        }
    }

    String phase_vcf_prefix = "~{prefix}.phase.merged"
    call GERMLINE.UniversalMergeVcfs as UniversalMergeVcfsHap {
        prefix = phase_vcf_prefix,
        vcfs = Whatshap.out_vcf,
        runtime_cfg = runtime_map["UniversalMergeVcfs"]
    }

    call GATK.LeftAlignAndTrimVariants as LeftAlignAndTrimVariants {
        prefix = prefix,
        vcf = UniversalMergeVcfsHap.merged_vcf,
        vcf_tbi = UniversalMergeVcfsHap.merged_vcf_tbi,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "LeftAlignAndTrimVariants") then runtime_map["LeftAlignAndTrimVariants"] else runtime_map["GATK"]
    }

    # 多线程的VEP加速处理
    call GERMLINE.SplitVcf as SplitVcf {
        vcf = LeftAlignAndTrimVariants.left_vcf,
        runtime_cfg = if contains_key(runtime_map, "SplitVcf") then runtime_map["SplitVcf"] else runtime_map["Germline"]
    }

    scatter (i in range(length(SplitVcf.split_vcfs))) {
        call VEP.VEP as VEP_Parallel {
            prefix = "~{prefix}.part~{i}",
            vcf = SplitVcf.split_vcfs[i],
            cache_dir = cache_dir,
            schema_bundle = schema_bundle,
            assembly = assembly,
            fasta = ref_fasta_name,
            clinvar_version = clinvar_version,
            ref_dir = ref_dir,
            runtime_cfg = if contains_key(runtime_map, "VEP_Parallel") then runtime_map["VEP_Parallel"] else runtime_map["VEP"]
        }
    }

    String merged_vcf_prefix = "~{prefix}.vep.merged"
    call GERMLINE.UniversalMergeVcfs as UniversalMergeVcfs {
        prefix = merged_vcf_prefix,
        vcfs = VEP_Parallel.out_vcf,
        runtime_cfg = runtime_map["UniversalMergeVcfs"]
    }

    call GERMLINE.SNPInDelReport as SNPInDelReport {
        prefix = prefix,
        vep_vcf = UniversalMergeVcfs.merged_vcf,
        sry_file = SamtoolsSexCheck.SRY_count[0],
        sex_cutoff = sry_sex_cutoff,
        sample_names = sep(",", meta_info.members),
        runtime_cfg = if contains_key(runtime_map, "SNPInDelReport") then runtime_map["SNPInDelReport"] else runtime_map["Germline"]
    }

    # 线粒体分析
    call GATK.MitochondrialMutect2 as MitochondrialMutect2 {
        prefix = prefix,
        bam = Markdup.markdup_bam[0],
        bai = Markdup.markdup_bai[0],
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "MitochondrialMutect2") then runtime_map["MitochondrialMutect2"] else runtime_map["GATK"]
    }
    String mt_vep_prefix = "~{prefix}.mt"
    call VEP.VEP as MtVEP {
        prefix = mt_vep_prefix,
        vcf = MitochondrialMutect2.vcf,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        assembly = assembly,
        fasta = ref_fasta_name,
        clinvar_version = clinvar_version,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "MtVEP") then runtime_map["MtVEP"] else runtime_map["VEP"]
    }
    call GERMLINE.MTReport as MTReport {
        prefix = prefix,
        mt_vep_vcf = MtVEP.out_vcf,
        runtime_cfg = if contains_key(runtime_map, "MTReport") then runtime_map["MTReport"] else runtime_map["Germline"]
    }

    # CNV分析
    call GERMLINE.PrepareCNVReference as ReferenceBins {
        reference = cnvkit_reference,
        runtime_cfg = if contains_key(runtime_map, "PrepareCNVReference") then runtime_map["PrepareCNVReference"] else runtime_map["GermlineLight"]
    }
    call CNVKIT.CNVKitCoverage as CNVKitCoverage {
        prefix = prefix,
        target_bed = ReferenceBins.target_bed,
        antitarget_bed = ReferenceBins.antitarget_bed,
        bam = Markdup.markdup_bam[0],
        bai = Markdup.markdup_bai[0],
        runtime_cfg = runtime_map["CNVKitCoverage"]
    }
    call CNVKIT.CNVKitFix as CNVKitFix {
        prefix = prefix,
        target_coverage = CNVKitCoverage.target_coverage,
        antitarget_coverage = CNVKitCoverage.antitarget_coverage,
        reference = cnvkit_reference,
        runtime_cfg = if contains_key(runtime_map, "CNVKitFix") then runtime_map["CNVKitFix"] else runtime_map["CNVKit"]
    }
    call GERMLINE.CNVGene as CNVGene {
        prefix = prefix,
        cnv_cnr = CNVKitFix.cnvkit_cnr,
        cnv_del_threshold = cnv_del_threshold,
        cnv_dup_threshold = cnv_dup_threshold,
        runtime_cfg = if contains_key(runtime_map, "CNVGene") then runtime_map["CNVGene"] else runtime_map["Germline"]
    }
    call GERMLINE.CNVRegion as CNVRegion {
        prefix = prefix,
        cnv_cnr = CNVKitFix.cnvkit_cnr,
        cnv_del_threshold = cnv_del_threshold,
        cnv_dup_threshold = cnv_dup_threshold,
        bin_size = cnv_bin_size,
        runtime_cfg = if contains_key(runtime_map, "CNVRegion") then runtime_map["CNVRegion"] else runtime_map["Germline"]
    }
    String cnv_gene_prefix = "~{prefix}.gene"
    call CNVANNO.CNVAnno as CNVAnnoGene {
        prefix = cnv_gene_prefix,
        cnv_bed = CNVGene.cnv_result,
        assembly = assembly,
        runtime_cfg = runtime_map["CNVAnno"]
    }
    String cnv_region_prefix = "~{prefix}.region"
    call CNVANNO.CNVAnno as CNVAnnoRegion {
        prefix = cnv_region_prefix,
        cnv_bed = CNVRegion.cnv_result,
        assembly = assembly,
        runtime_cfg = runtime_map["CNVAnno"]
    }

    # LOH：杂合性缺失
    # ROH：连续纯合区域，可能提示隐性遗传病位点
    # UPD：单亲二倍体，可能提示隐性遗传病位点或印记基因异常
    # UPD是ROH的极端情况，ROH是UPD的轻度情况
    # ROH可以由父母双方遗传的相同片段组成，也可以由单亲二倍体（UPD）组成。UPD会导致整个染色体或大片段的ROH
    # 而普通ROH通常较短且分布在多个染色体上。ROH和UPD都可能提示隐性遗传病位点
    # 但UPD还可能涉及印记基因异常。ROH分析可以帮助识别潜在的隐性遗传病位点，而UPD分析可以进一步揭示是否存在单亲二倍体现象

    call AUTOMAP.AutoMap as AutoMap {
        prefix = prefix,
        vcf = DeepVariant.vcf[0],
        assembly = assembly,
        runtime_cfg = runtime_map["AutoMap"]
    }
    call GERMLINE.ROHReport as ROHReport {
        prefix = prefix,
        automap_report = AutoMap.combined_tsv,
        assembly = assembly,
        runtime_cfg = if contains_key(runtime_map, "ROHReport") then runtime_map["ROHReport"] else runtime_map["Germline"]
    }
    call AUTOMAP.AutoMap as AutoMapParent1 {
        prefix = meta_info.members[1],
        vcf = DeepVariant.vcf[1],
        assembly = assembly,
        runtime_cfg = runtime_map["AutoMap"]
    }
    call GERMLINE.ROHReport as ROHReportParent1 {
        prefix = meta_info.members[1],
        automap_report = AutoMapParent1.combined_tsv,
        assembly = assembly,
        runtime_cfg = if contains_key(runtime_map, "ROHReport") then runtime_map["ROHReport"] else runtime_map["Germline"]
    }
    call AUTOMAP.AutoMap as AutoMapParent2 {
        prefix = meta_info.members[2],
        vcf = DeepVariant.vcf[2],
        assembly = assembly,
        runtime_cfg = runtime_map["AutoMap"]
    }
    call GERMLINE.ROHReport as ROHReportParent2 {
        prefix = meta_info.members[2],
        automap_report = AutoMapParent2.combined_tsv,
        assembly = assembly,
        runtime_cfg = if contains_key(runtime_map, "ROHReport") then runtime_map["ROHReport"] else runtime_map["Germline"]
    }

    # UPD
    call GERMLINE.UPD as UPD {
        prefix = prefix,
        proband_roh_report = ROHReport.roh_result,
        father_roh_report = ROHReportParent1.roh_result,
        mother_roh_report = ROHReportParent2.roh_result,
        runtime_cfg = if contains_key(runtime_map, "UPD") then runtime_map["UPD"] else runtime_map["Germline"]
    }

    # 转座子分析
    call TIEAWES.TIEA_WES as TIEA_WES {
        prefix = prefix,
        bam = Markdup.markdup_bam[0],
        bai = Markdup.markdup_bai[0],
        runtime_cfg = runtime_map["TIEA_WES"]
    }
    String mei_vep_prefix = "~{prefix}.mei"
    call VEP.VEP as MeiVEP {
        prefix = mei_vep_prefix,
        vcf = TIEA_WES.out_vcf,
        cache_dir = cache_dir,
        schema_bundle = schema_bundle,
        assembly = assembly,
        fasta = ref_fasta_name,
        clinvar_version = clinvar_version,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "MeiVEP") then runtime_map["MeiVEP"] else runtime_map["VEP"]
    }
    call GERMLINE.MEIReport as MEIReport {
        prefix = prefix,
        mei_vcf = MeiVEP.out_vcf,
        runtime_cfg = if contains_key(runtime_map, "MEIReport") then runtime_map["MEIReport"] else runtime_map["Germline"]
    }

    # STR分析
    String str_prefix = "~{prefix}.str"
    call EXPANSIONHUNTER.ExpansionHunter as ExpansionHunter {
        prefix = str_prefix,
        bam = Markdup.markdup_bam[0],
        bai = Markdup.markdup_bai[0],
        fasta = ref_fasta_name,
        sry_file = SamtoolsSexCheck.SRY_count[0],
        ref_dir = ref_dir,
        assembly = assembly,
        sex_cutoff = sry_sex_cutoff,
        runtime_cfg = runtime_map["ExpansionHunter"]
    }
    call STRANGER.Stranger as Stranger {
        prefix = prefix,
        vcf = ExpansionHunter.str_vcf,
        assembly = assembly,
        runtime_cfg = runtime_map["Stranger"]
    }
    call GERMLINE.STRReport as STRReport {
        prefix = prefix,
        str_vcf = Stranger.anno_vcf,
        runtime_cfg = if contains_key(runtime_map, "STRReport") then runtime_map["STRReport"] else runtime_map["Germline"]
    }

    output {
        File summary = write_json(
            PipelineSummary {
                prefix: prefix,
                status: "Success",
                pipeline: "WES_Trio",
                version: "v0.0.1",
                members: meta_info.members,
                bam: Markdup.markdup_bam,
                bai: Markdup.markdup_bai,
                bed: FixBed.fixed_bed,
                qc_result: QCReport.qc_result,
                vcf_raw: LeftAlignAndTrimVariants.left_vcf,
                vcf_raw_tbi: LeftAlignAndTrimVariants.left_vcf_tbi,
                mt_vcf: MitochondrialMutect2.vcf,
                mt_vcf_tbi: MitochondrialMutect2.vcf_tbi,
                snp_indel: SNPInDelReport.snp_indel_result,
                mt: MTReport.mt_result,
                cnv_region: CNVAnnoRegion.cnv_anno_result,
                cnv_gene: CNVAnnoGene.cnv_anno_result,
                cnv_raw: CNVKitFix.cnvkit_cnr,
                str: STRReport.str_result,
                mei: MEIReport.mei_result,
                roh: ROHReport.roh_result,
                upd: UPD.upd_result,
                peddy: Peddy.ped_check
            }
        )
    }
}
