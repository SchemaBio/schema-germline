version 1.2

import "types.wdl"

task ExpansionHunter {
    input {
        String prefix
        File bam
        File bai
        String fasta
        File sry_file
        Int sex_cutoff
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
        sex="female"
        number=$(cat ~{sry_file})
        if [ $number -gt ~{sex_cutoff} ]; then
            sex="male"
        else
            sex="female"
        fi

        fix_assembly="~{select_first([resolved_assembly, ""])}"
        if [ -z "$fix_assembly" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        ExpansionHunter \
            --reads ~{bam} \
            --reference ~{ref_fasta} \
            --variant-catalog /app/ExpansionHunter-v5.0.0-linux_x86_64/variant_catalog/${fix_assembly}/variant_catalog.json \
            --output-prefix ~{prefix} \
            -n ~{runtime_cfg.cpu} \
            --sex ${sex}
    >>>

    output {
        File str_vcf = "~{prefix}.vcf"
        File str_json = "~{prefix}.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}