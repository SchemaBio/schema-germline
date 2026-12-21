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

    command <<<
        sex="female"
        number=$(cat ~{sry_file})
        if [ $number -gt ~{sex_cutoff} ]; then
            sex="male"
        else
            sex="female"
        fi

        if [ "~{assembly}" == "GRCh38" ]; then
            fix_assembly="grch38"
        elif [ "~{assembly}" == "GRCh37" ]; then
            fix_assembly="grch37"
        else
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        ExpansionHunter \
            --reads ~{bam} \
            --reference ~{ref_dir}/~{fasta} \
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