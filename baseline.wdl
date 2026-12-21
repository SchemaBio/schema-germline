version 1.2

# miniwdl run /home/ubuntu/schema-germline/baseline.wdl -p /home/ubuntu/schema-germline --cfg /home/ubuntu/schema-germline/conf/local.cfg -i /home/ubuntu/schema-germline/inputs/baseline.json --dir /mnt/data/output
import "tasks/types.wdl"
import "tasks/fastp.wdl" as FASTP
import "tasks/germline.wdl" as GERMLINE
import "tasks/cnvkit.wdl" as CNVKIT
import "tasks/bwamem.wdl" as BWAMEM
# import "tasks/sambamba.wdl" as SAMBAMBA
import "tasks/fastdup.wdl" as FASTDUP

# 输出类型定义
struct PipelineSummary {
    String prefix
    String status
    String pipeline
    String version
    File reference
    Int number_of_samples
    Array[String] sample_names
}

workflow CNVBaseline {
    input {
        String prefix
        File bed
        String fasta
        String assembly
        Array[File] read_1
        Array[File] read_2
        Directory ref_dir
        File runtime_config = "conf/runtime.local.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    call GERMLINE.ValidateBaselineInputs as ValidateInputs {
        read_1_count = length(read_1),
        read_2_count = length(read_2),
        runtime_cfg = if contains_key(runtime_map, "ValidateBaselineInputs") then runtime_map["ValidateBaselineInputs"] else runtime_map["GermlineLight"]
    }
    Int num_samples = ValidateInputs.sample_count

    call GERMLINE.FixBed as FixBed {
        bed = bed,
        runtime_cfg = if contains_key(runtime_map, "FixBed") then runtime_map["FixBed"] else runtime_map["Germline"]
    }

    call GERMLINE.TargetBed as TargetBed {
        prefix = prefix,
        bed = FixBed.fixed_bed,
        assembly = assembly,
        runtime_cfg = if contains_key(runtime_map, "TargetBed") then runtime_map["TargetBed"] else runtime_map["Germline"]
    }

    call CNVKIT.CNVKitAntitarget as CNVKitAntitarget {
        prefix = prefix,
        target_bed = TargetBed.target_bed,
        fasta = ref_fasta_name,
        assembly = assembly,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "CNVKitAntitarget") then runtime_map["CNVKitAntitarget"] else runtime_map["CNVKit"]
    }

    scatter (i in range(num_samples)) {

        String raw_filename = basename(read_1[i])
        String clean_name = sub(raw_filename, "\\.fastq\\.gz$|\\.fq\\.gz$", "")

        call FASTP.Fastp as Fastp {
            prefix = "~{prefix}_sample~{i}",
            read_1 = read_1[i],
            read_2 = read_2[i],
            runtime_cfg = runtime_map["Fastp"]
        }

        call BWAMEM.BwaAlign as BwaAlign {
            prefix = "~{prefix}_sample~{i}",
            read_1 = Fastp.clean_read_1,
            read_2 = Fastp.clean_read_2,
            ref_dir = ref_dir,
            ref_fasta_name = ref_fasta_name,
            runtime_cfg = runtime_map["BwaAlign"]
        }

        call FASTDUP.FastDup as Markdup {
            prefix = "~{prefix}_sample~{i}",
            bam = BwaAlign.out_bam,
            bai = BwaAlign.out_bai,
            runtime_cfg = runtime_map["FastDup"]
        }

        call CNVKIT.CNVKitCoverage as CNVKitCoverage {
            prefix = "~{prefix}_sample~{i}",
            target_bed = TargetBed.target_bed,
            antitarget_bed = CNVKitAntitarget.antitarget_bed,
            bam = Markdup.markdup_bam,
            bai = Markdup.markdup_bai,
            runtime_cfg = runtime_map["CNVKitCoverage"]
        }
    }

    call CNVKIT.CNVKitReference as CNVKitReference {
        prefix = prefix,
        fasta = ref_fasta_name,
        target_coverages = CNVKitCoverage.target_coverage,
        antitarget_coverages = CNVKitCoverage.antitarget_coverage,
        ref_dir = ref_dir,
        runtime_cfg = if contains_key(runtime_map, "CNVKitReference") then runtime_map["CNVKitReference"] else runtime_map["CNVKit"]
    }

    output {
        File summary = write_json(
            PipelineSummary {
                prefix: prefix,
                status: "Success",
                pipeline: "CNV_Baseline",
                version: "v0.0.1",
                reference: CNVKitReference.reference,
                number_of_samples: num_samples,
                sample_names: clean_name
            }
        )
    }
}
