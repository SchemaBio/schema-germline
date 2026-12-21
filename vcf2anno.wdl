version 1.2

import "tasks/types.wdl"
import "tasks/vcf2anno.wdl" as VCF
import "tasks/vep.wdl" as VEP
import "tasks/germline.wdl" as GERMLINE

struct VcfPreprocessingStats {
    Int input_records
    Int eligible_input_records
    Int excluded_reference_gt
    Int excluded_missing_or_partial_gt
    Int excluded_unsupported_type
    Int unsupported_called_alleles
    Int excluded_after_normalization
    Int normalized_variants
    String sample_name
    String assembly
    Map[String, String] chromosome_renames
    Boolean quality_filter_applied
    Boolean filter_status_filter_applied
}

struct SexInferenceResult {
    String method
    String sex
    String reason
    Int x_sum
    Int x_hom
    Int x_haploid_alt
    Int numerator
    Float? ratio
    Int minimum_sites
    Float female_max_ratio
    Float male_min_ratio
    String counting_basis
    String warning
    String sample_name
}

struct VCF2AnnoSummary {
    String pipeline
    String version
    String status
    String prefix
    String assembly
    String sample_name
    String vep_version
    String clinvar_version
    Boolean vep_skipped
    File normalized_vcf
    File normalized_vcf_tbi
    File annotated_vcf
    File annotated_vcf_tbi
    File snp_indel
    VcfPreprocessingStats preprocessing
    SexInferenceResult sex_inference
    File sex_explanation
}

workflow VCF2Anno {
    input {
        String prefix
        File vcf
        String assembly
        String fasta
        Directory ref_dir
        Directory cache_dir
        Directory schema_bundle
        String? sample_name
        Int threads = 8
        String clinvar_version = "20260415"
        Int sex_min_sites = 100
        Float female_max_ratio = 0.5
        Float male_min_ratio = 0.7
        File runtime_config = "conf/runtime.local.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    TaskRuntime init_base_rt = if contains_key(runtime_map, "InitializeVcf") then runtime_map["InitializeVcf"] else runtime_map["Germline"]
    TaskRuntime init_rt = TaskRuntime {
        container: init_base_rt.container,
        cpu: min(threads, 4),
        memory: init_base_rt.memory
    }

    TaskRuntime vep_rt = TaskRuntime {
        container: runtime_map["VEP"].container,
        cpu: threads,
        memory: "~{threads * 3} GiB"
    }

    call VCF.InitializeVcf as InitializeVcf {
        prefix = prefix,
        vcf = vcf,
        assembly = assembly,
        fasta = ref_fasta_name,
        ref_dir = ref_dir,
        sample_name = sample_name,
        runtime_cfg = init_rt
    }

    # Infer from selected original records, before multiallelic splitting.
    call VCF.InferVcfSex as InferSex {
        prefix = prefix,
        vcf = InitializeVcf.selected_vcf,
        sample_name = InitializeVcf.selected_sample,
        minimum_sites = sex_min_sites,
        female_max_ratio = female_max_ratio,
        male_min_ratio = male_min_ratio,
        runtime_cfg = if contains_key(runtime_map, "InferVcfSex") then runtime_map["InferVcfSex"] else runtime_map["GermlineLight"]
    }

    # Fork workers replace the old chromosome split/merge path for this workflow.
    if (InitializeVcf.variant_count > 0) {
        call VEP.VEP as Annotate {
            prefix = prefix,
            vcf = InitializeVcf.normalized_vcf,
            assembly = assembly,
            fasta = ref_fasta_name,
            ref_dir = ref_dir,
            cache_dir = cache_dir,
            schema_bundle = schema_bundle,
            clinvar_version = clinvar_version,
            runtime_cfg = vep_rt
        }
    }

    call VCF.IndexAnnotatedVcf as IndexAnnotatedVcf {
        prefix = prefix,
        normalized_vcf = InitializeVcf.normalized_vcf,
        vep_vcf = select_first([Annotate.out_vcf, InitializeVcf.normalized_vcf]),
        variant_count = InitializeVcf.variant_count,
        runtime_cfg = if contains_key(runtime_map, "IndexAnnotatedVcf") then runtime_map["IndexAnnotatedVcf"] else runtime_map["GermlineLight"]
    }

    call GERMLINE.SNPInDelReport as SNPInDelReport {
        prefix = prefix,
        vep_vcf = IndexAnnotatedVcf.annotated_vcf,
        sex = InferSex.sex,
        external_vcf = true,
        expected_variant_count = InitializeVcf.variant_count,
        runtime_cfg = if contains_key(runtime_map, "SNPInDelReport") then runtime_map["SNPInDelReport"] else runtime_map["Germline"]
    }

    output {
        File normalized_vcf = InitializeVcf.normalized_vcf
        File normalized_vcf_tbi = InitializeVcf.normalized_vcf_tbi
        File annotated_vcf = IndexAnnotatedVcf.annotated_vcf
        File annotated_vcf_tbi = IndexAnnotatedVcf.annotated_vcf_tbi
        File snp_indel = SNPInDelReport.snp_indel_result
        File preprocessing = InitializeVcf.preprocessing
        File sex_inference = InferSex.sex_inference
        File sex_explanation = InferSex.sex_explanation
        File summary = write_json(
            VCF2AnnoSummary {
                pipeline: "VCF2Anno",
                version: "v0.1.0",
                status: "Success",
                prefix: prefix,
                assembly: assembly,
                sample_name: InitializeVcf.selected_sample,
                vep_version: "116.0",
                clinvar_version: clinvar_version,
                vep_skipped: InitializeVcf.variant_count == 0,
                normalized_vcf: InitializeVcf.normalized_vcf,
                normalized_vcf_tbi: InitializeVcf.normalized_vcf_tbi,
                annotated_vcf: IndexAnnotatedVcf.annotated_vcf,
                annotated_vcf_tbi: IndexAnnotatedVcf.annotated_vcf_tbi,
                snp_indel: SNPInDelReport.snp_indel_result,
                preprocessing: read_json(InitializeVcf.preprocessing),
                sex_inference: read_json(InferSex.sex_inference),
                sex_explanation: InferSex.sex_explanation
            }
        )
    }
}
