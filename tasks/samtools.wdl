version 1.2

import "types.wdl"

task SamtoolsSexCheck {
    input {
        String prefix
        File bam
        File bai
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] sry_region_map = {
        "GRCh38": "Y:2786855-2787682",
        "GRCh37": "Y:2654896-2655723"
    }
    String? resolved_sry_region = if contains_key(sry_region_map, assembly) then sry_region_map[assembly] else None

    command <<<
        sry_region="~{select_first([resolved_sry_region, ""])}"
        if [ -z "$sry_region" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        samtools view ~{bam} "${sry_region}" | wc -l > ~{prefix}.SRY.count.txt
    >>>

    output {
        File SRY_count = "~{prefix}.SRY.count.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}