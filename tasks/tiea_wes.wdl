version 1.2

import "types.wdl"

task TIEA_WES {
    input {
        String prefix
        File bam
        File bai
        TaskRuntime runtime_cfg
    }

    command <<<
        python /app/TIEA-WES.py -p ~{prefix} -i ~{bam} -o result
        cp result/~{prefix}.te.result.vcf ~{prefix}.mei.vcf
    >>>

    output {
        File out_vcf = "~{prefix}.mei.vcf"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
