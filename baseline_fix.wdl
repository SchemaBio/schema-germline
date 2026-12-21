version 1.2

import "tasks/types.wdl"
import "tasks/fastp.wdl" as FASTP
import "tasks/germline.wdl" as GERMLINE
import "tasks/cnvkit.wdl" as CNVKIT
import "tasks/bwamem.wdl" as BWAMEM
# import "tasks/sambamba.wdl" as SAMBAMBA
import "tasks/fastdup.wdl" as FASTDUP

struct PipelineSummary {
    String prefix
    String status
    String pipeline
    String version
    String update_method
    File reference
    File update_report
    Int previous_number_of_samples
    Int added_number_of_samples
    Int total_number_of_samples
    Array[String] added_sample_names
}

workflow CNVBaselineFix {
    input {
        String prefix
        File bed
        String fasta
        String assembly
        File existing_reference
        Int existing_sample_count
        Array[File] read_1
        Array[File] read_2
        Directory ref_dir
        File runtime_config = "conf/runtime.local.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    call GERMLINE.ValidateBaselineFixInputs as ValidateInputs {
        read_1_count = length(read_1),
        read_2_count = length(read_2),
        existing_sample_count = existing_sample_count,
        runtime_cfg = if contains_key(runtime_map, "ValidateBaselineFixInputs") then runtime_map["ValidateBaselineFixInputs"] else runtime_map["GermlineLight"]
    }

    Int added_sample_count = ValidateInputs.added_sample_count

    call GERMLINE.FixBed as FixBed {
        bed = bed,
        runtime_cfg = if contains_key(runtime_map, "FixBed") then runtime_map["FixBed"] else runtime_map["Germline"]
    }

    call GERMLINE.PrepareCNVReference as ReferenceBins {
        reference = existing_reference,
        bed = FixBed.fixed_bed,
        runtime_cfg = if contains_key(runtime_map, "PrepareCNVReference") then runtime_map["PrepareCNVReference"] else runtime_map["GermlineLight"]
    }

    scatter (i in range(added_sample_count)) {
        String raw_filename = basename(read_1[i])
        String clean_name = sub(raw_filename, "\\.fastq\\.gz$|\\.fq\\.gz$", "")
        String sample_prefix = "~{prefix}_new_sample~{i}"

        call FASTP.Fastp as Fastp {
            prefix = sample_prefix,
            read_1 = read_1[i],
            read_2 = read_2[i],
            runtime_cfg = runtime_map["Fastp"]
        }

        call BWAMEM.BwaAlign as BwaAlign {
            prefix = sample_prefix,
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            runtime_cfg = runtime_map["BwaAlign"]
        }

        call FASTDUP.FastDup as Markdup {
            prefix = sample_prefix,
            bam = BwaAlign.out_bam,
            bai = BwaAlign.out_bai,
            runtime_cfg = runtime_map["FastDup"]
        }

        call CNVKIT.CNVKitCoverage as CNVKitCoverage {
            prefix = sample_prefix,
            target_bed = ReferenceBins.target_bed,
            antitarget_bed = ReferenceBins.antitarget_bed,
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            runtime_cfg = runtime_map["CNVKitCoverage"]
        }
    }

    call CNVKIT.CNVKitReference as NewBatchReference {
        prefix = "~{prefix}.new_batch",
        fasta = ref_fasta_name,
        target_coverages = CNVKitCoverage.target_coverage,
        antitarget_coverages = CNVKitCoverage.antitarget_coverage,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "CNVKitReference") then runtime_map["CNVKitReference"] else runtime_map["CNVKit"]
    }

    call GERMLINE.UpdateCNVKitReference as UpdateReference {
        prefix = prefix,
        old_reference = ReferenceBins.selected_reference,
        new_reference = NewBatchReference.reference,
        old_sample_count = existing_sample_count,
        new_sample_count = added_sample_count,
        runtime_cfg = if contains_key(runtime_map, "UpdateCNVKitReference") then runtime_map["UpdateCNVKitReference"] else runtime_map["GermlineLight"]
    }

    Int total_sample_count = existing_sample_count + added_sample_count

    output {
        File reference = UpdateReference.reference
        File update_report = UpdateReference.update_report
        File new_batch_reference = NewBatchReference.reference
        Array[File] new_target_coverages = CNVKitCoverage.target_coverage
        Array[File] new_antitarget_coverages = CNVKitCoverage.antitarget_coverage
        File summary = write_json(
            PipelineSummary {
                prefix: prefix,
                status: "Success",
                pipeline: "CNV_Baseline_Fix",
                version: "v0.0.1",
                update_method: "sample_count_weighted_reference_merge",
                reference: UpdateReference.reference,
                update_report: UpdateReference.update_report,
                previous_number_of_samples: existing_sample_count,
                added_number_of_samples: added_sample_count,
                total_number_of_samples: total_sample_count,
                added_sample_names: clean_name
            }
        )
    }
}
