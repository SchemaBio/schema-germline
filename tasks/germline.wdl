version 1.2

import "types.wdl"

task FixBed {
    input {
        File bed
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/process_bed.py -i ~{bed} -o fixed.bed
    >>>

    output {
        File fixed_bed = "fixed.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CreateMitoBed {
    input {
        String prefix
        TaskRuntime runtime_cfg
    }

    command <<<
        echo -e "MT\t1\t16569" > ~{prefix}.mito.bed
    >>>

    output {
        File mito_bed = "~{prefix}.mito.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task TargetBed {
    input {
        String prefix
        File bed
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] target_bed_map = {
        "GRCh38": "/opt/schema-germline/assets/Gencode.GRCh38.cnvkit.target.bed",
        "GRCh37": "/opt/schema-germline/assets/Gencode.GRCh37.cnvkit.target.bed"
    }
    String? resolved_target_bed = if contains_key(target_bed_map, assembly) then target_bed_map[assembly] else None

    command <<<
        excludeble_bed="~{select_first([resolved_target_bed, ""])}"
        if [ -z "$excludeble_bed" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        bedtools intersect -b ~{bed} -a ${excludeble_bed} -wa -u > ~{prefix}.target.bed
    >>>

    output {
        File target_bed = "~{prefix}.target.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task FingerPrint {
    input {
        String prefix
        String fasta
        File bam
        File bai
        String assembly
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] assembly_map = {
        "GRCh38": "grch38",
        "GRCh37": "grch37"
    }
    String? resolved_assembly = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None

    command <<<
        fix_assembly="~{select_first([resolved_assembly, ""])}"
        if [ -z "$fix_assembly" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        python3 /opt/schema-germline/scripts/sample_fingerprint.py -b ~{bam} -f ~{ref_fasta} \
            -s /opt/schema-germline/assets/pengelly_snp.txt -a ${fix_assembly} -t ~{runtime_cfg.cpu} \
            --format json -o ~{prefix}.fingerprint.json
    >>>

    output {
        File fingerprint_json = "~{prefix}.fingerprint.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 质量统计
task QCReport {
    input {
        String prefix
        File fastp_stats
        File xamdst_json
        File mt_xamdst_json
        File fingerprint_result
        File gatk_metric
        File hs_metric
        File sry_result
        File stat_file
        Int sry_cutoff
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/generate_qc_report.py \
            --sample ~{prefix} \
            --output ~{prefix}.qc.json \
            --fastp ~{fastp_stats} \
            --xamdst ~{xamdst_json} \
            --mt-xamdst ~{mt_xamdst_json} \
            --fingerprint ~{fingerprint_result} \
            --metrics ~{gatk_metric} \
            --hs ~{hs_metric} \
            --sry ~{sry_result} \
            --sry-cutoff ~{sry_cutoff} \
            --stat-file ~{stat_file}
    >>>

    output {
        File qc_result = "~{prefix}.qc.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 转座子结果整理
task MEIReport {
    input {
        String prefix
        File mei_vcf
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/mei_report.py \
            -i ~{mei_vcf} \
            -o ~{prefix}.mei.txt \
            -t /opt/schema-germline/assets/transcripts.json
    >>>

    output {
        File mei_result = "~{prefix}.mei.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 动态突变结果整理
task STRReport {
    input {
        String prefix
        File str_vcf
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/str_report.py \
            -i ~{str_vcf} \
            -o ~{prefix}.str.txt
    >>>

    output {
        File str_result = "~{prefix}.str.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# ROH突变结果整理
## GenCC版本: 20260425
task ROHReport {
    input {
        String prefix
        File automap_report
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] target_bed_map = {
        "GRCh38": "/opt/schema-germline/assets/Gencode.GRCh38.cnvkit.target.bed",
        "GRCh37": "/opt/schema-germline/assets/Gencode.GRCh37.cnvkit.target.bed"
    }
    String? resolved_bed = if contains_key(target_bed_map, assembly) then target_bed_map[assembly] else None

    command <<<
        bed="~{select_first([resolved_bed, ""])}"
        if [ -z "$bed" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        python3 /opt/schema-germline/scripts/roh_report.py \
            -i ~{automap_report} \
            -o ~{prefix}.roh.anno.txt \
            -g /opt/schema-germline/assets/gencc-submissions.xlsx \
            -b ${bed}
    >>>

    output {
        File roh_result = "~{prefix}.roh.anno.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task SNPInDelReport {
    input {
        String prefix
        File vep_vcf
        File? sry_file
        Int sex_cutoff = 30
        String? sample_names
        String? sex
        Boolean external_vcf = false
        Boolean preserve_calls = false
        Int? expected_variant_count
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        # Existing single/trio calls continue deriving sex from SRY reads.
        sex="~{select_first([sex, ""])}"
        if [ -z "$sex" ]; then
            sry_file="~{if defined(sry_file) then sry_file else ""}"
            if [ -z "$sry_file" ]; then
                echo "SNPInDelReport requires sex or sry_file" >&2
                exit 1
            fi
            number=$(cat "$sry_file")
            sex="female"
            if [ "$number" -gt ~{sex_cutoff} ]; then
                sex="male"
            fi
        fi
        sample_names="~{select_first([sample_names, ""])}"
        if [ -z "$sample_names" ]; then sample_names="~{prefix}"; fi
        extra_args=()
        if ~{if preserve_calls then "true" else "false"}; then
            extra_args=(--no-quality-filter)
        fi
        if ~{if external_vcf then "true" else "false"}; then
            extra_args=(--no-quality-filter --strict-sex-chromosomes)
        fi
        python3 /opt/schema-germline/scripts/vep_report.py \
            -i "~{vep_vcf}" \
            -o "~{prefix}.snv_indel.txt" \
            --gencc /opt/schema-germline/assets/gencc-submissions.xlsx \
            -t /opt/schema-germline/assets/transcripts.json \
            --sex "$sex" \
            --names "$sample_names" \
            "${extra_args[@]}"
        expected_count="~{if defined(expected_variant_count) then "~{expected_variant_count}" else ""}"
        if [ -n "$expected_count" ]; then
            actual_count=$(awk 'END {print NR-1}' "~{prefix}.snv_indel.txt")
            if [ "$actual_count" -ne "$expected_count" ]; then
                echo "Report count differs from normalized variant count" >&2
                exit 1
            fi
        fi
    >>>

    output {
        File snp_indel_result = "~{prefix}.snv_indel.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task MTReport {
    input {
        String prefix
        File mt_vep_vcf
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/mt_report.py \
            -i ~{mt_vep_vcf} \
            -o ~{prefix}.mt_report.txt \
            -m /opt/schema-germline/assets/mitophen.json
    >>>

    output {
        File mt_result = "~{prefix}.mt_report.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVGene {
    input {
        String prefix
        File cnv_cnr
        Float cnv_del_threshold = 1.5
        Float cnv_dup_threshold = 2.5
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 /opt/schema-germline/scripts/gene_level_segment.py \
            -i "~{cnv_cnr}" \
            -o "~{prefix}.cnv.gene.txt" \
            --cn-del-threshold ~{cnv_del_threshold} \
            --cn-dup-threshold ~{cnv_dup_threshold}
    >>>

    output {
        File cnv_result = "~{prefix}.cnv.gene.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVRegion {
    input {
        String prefix
        File cnv_cnr
        Int bin_size
        Float cnv_del_threshold = 1.5
        Float cnv_dup_threshold = 2.5
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        python3 /opt/schema-germline/scripts/merge_bins_for_cnv.py \
            -i "~{cnv_cnr}" \
            -o "~{prefix}.cnv.region.txt" \
            --del-threshold ~{cnv_del_threshold} \
            --dup-threshold ~{cnv_dup_threshold} \
            --bin-size ~{bin_size} \
            --keep-antitarget
    >>>

    output {
        File cnv_result = "~{prefix}.cnv.region.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task UPD {
    input {
        String prefix
        File proband_roh_report
        File father_roh_report
        File mother_roh_report
        TaskRuntime runtime_cfg
    }

    command <<<
        python3 /opt/schema-germline/scripts/upd_detection.py \
            -p ~{proband_roh_report} \
            -f ~{father_roh_report} \
            -m ~{mother_roh_report} \
            -o ~{prefix}.upd_report.txt
    >>>

    output {
        File upd_result = "~{prefix}.upd_report.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 拆分任务
task SplitVcf {
    input {
        File vcf
        TaskRuntime runtime_cfg
    }
    
    command <<<
        set -ex
        # 确保输入 VCF 有索引（如果输入没给，就现场建一个）
        if [ ! -f "~{vcf}.tbi" ]; then
            bcftools index -t ~{vcf}
        fi

        for chrom in $(bcftools view -h ~{vcf} | grep "^##contig" | sed 's/.*ID=\([^,>]*\).*/\1/' | grep -E "^(chr)?([0-9]+|X|Y|M)$"); do
            bcftools view ~{vcf} --regions $chrom -O z -o ${chrom}.split.vcf.gz
            bcftools index -t ${chrom}.split.vcf.gz
        done
    >>>
    
    output {
        Array[File] split_vcfs = glob("*.split.vcf.gz")
        Array[File] split_vcf_tbis = glob("*.split.vcf.gz.tbi")
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# 合并任务
task UniversalMergeVcfs {
    input {
        String prefix
        Array[File] vcfs
        TaskRuntime runtime_cfg
    }

    command <<<
        set -ex

        # 1. 汇聚文件并建立软链接
        # 将分散在不同目录的 VCF 和 TBI 链接到当前目录，确保 bcftools 能找到配对索引
        VCF_ARRAY=(~{sep(" ", vcfs)})

        for f in "${VCF_ARRAY[@]}"; do
            fname=$(basename "$f")
            # 检查是否为压缩格式 (.vcf.gz 或 .vcf.bgz)
            if [[ "$fname" == *.vcf.gz ]] || [[ "$fname" == *.vcf.bgz ]]; then
                ln -sf "$f" "$fname"
            else
                # 未压缩的 VCF，用 bcftools 压缩
                ln -sf "$f" "$fname"
                compressed_name="${fname}.gz"
                bcftools view -O z -o "$compressed_name" "$fname"
                fname="$compressed_name"
            fi
            bcftools index -t "$fname"
            echo "$fname" >> processed_vcfs.txt
        done

        # 2. 生成基于基因组坐标的有序列表
        while read -r f; do
            INFO=$(bcftools view -H "$f" | head -n 1 | awk '{print $1"\t"$2}')
            if [ -n "$INFO" ]; then
                printf "%s\t%s\n" "$f" "$INFO" >> unsorted_list.tmp
            fi
        done < processed_vcfs.txt

        # 排序逻辑：
        sort -k2,2V -k3,3n unsorted_list.tmp | cut -f1 > final_vcf_list.txt

        # 3. 使用文件列表执行合并
        bcftools concat -f final_vcf_list.txt -a -O z -o ~{prefix}.merged.vcf.gz

        # 4. 建立最终索引
        bcftools index -t ~{prefix}.merged.vcf.gz
    >>>

    output {
        File merged_vcf = "~{prefix}.merged.vcf.gz"
        File merged_vcf_tbi = "~{prefix}.merged.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# Validate both FASTQ arrays before thread arithmetic or scatter begins.
task ValidateBaselineInputs {
    input {
        Int read_1_count
        Int read_2_count
        TaskRuntime runtime_cfg
    }
    command <<<
        set -euo pipefail
        if [ ~{read_1_count} -lt 1 ]; then
            echo "At least one new FASTQ pair is required" >&2
            exit 1
        fi
        if [ ~{read_1_count} -ne ~{read_2_count} ]; then
            echo "read_1 and read_2 must contain the same number of files" >&2
            exit 1
        fi
        echo ~{read_1_count} > sample_count.txt
    >>>
    output {
        Int sample_count = read_int("sample_count.txt")
    }
    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# Fail before FASTQ processing if the cohort metadata cannot be updated safely.
task ValidateBaselineFixInputs {
    input {
        Int read_1_count
        Int read_2_count
        Int existing_sample_count
        TaskRuntime runtime_cfg
    }

    command <<<
        set -e

        if [ ~{read_1_count} -lt 1 ]; then
            echo "At least one new FASTQ pair is required" >&2
            exit 1
        fi
        if [ ~{read_1_count} -ne ~{read_2_count} ]; then
            echo "read_1 and read_2 must contain the same number of files" >&2
            exit 1
        fi
        if [ ~{existing_sample_count} -lt 1 ]; then
            echo "existing_sample_count must be greater than zero" >&2
            exit 1
        fi

        echo ~{read_1_count} > added_sample_count.txt
    >>>

    output {
        Int added_sample_count = read_int("added_sample_count.txt")
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# This is an approximate update because a reference .cnn does not retain the
# original per-sample observations used by CNVKit's robust statistics.
task UpdateCNVKitReference {
    input {
        String prefix
        File old_reference
        File new_reference
        Int old_sample_count
        Int new_sample_count
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail

        python3 /opt/schema-germline/scripts/update_cnv_reference.py \
            --old-reference "~{old_reference}" \
            --new-reference "~{new_reference}" \
            --old-sample-count ~{old_sample_count} \
            --new-sample-count ~{new_sample_count} \
            --output "~{prefix}.cnvkit.ref.cnn" \
            --report "~{prefix}.cnvkit.ref.update.json"
    >>>

    output {
        File reference = "~{prefix}.cnvkit.ref.cnn"
        File update_report = "~{prefix}.cnvkit.ref.update.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# Reuse the reference's exact target and antitarget coordinates.
task PrepareCNVReference {
    input {
        File reference
        File? bed
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        if [ "~{defined(bed)}" = true ]; then
            bed_args=(--bed "~{if defined(bed) then bed else ""}")
        else
            bed_args=()
        fi
        python3 /opt/schema-germline/scripts/update_cnv_reference.py \
            --prepare-bins --old-reference "~{reference}" "${bed_args[@]}" \
            --output selected.cnvkit.ref.cnn \
            --target-bed reference.target.bed \
            --antitarget-bed reference.antitarget.bed
    >>>

    output {
        File selected_reference = "selected.cnvkit.ref.cnn"
        File target_bed = "reference.target.bed"
        File antitarget_bed = "reference.antitarget.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
