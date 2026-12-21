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

    command <<<
        if [ "~{assembly}" == "GRCh38" ]; then
            samtools view ~{bam} Y:2786855-2787682 | wc -l > ~{prefix}.SRY.count.txt
        elif [ "~{assembly}" == "GRCh37" ]; then
            samtools view ~{bam} Y:2654896-2655723 | wc -l > ~{prefix}.SRY.count.txt
        else
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi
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