version 1.2

task FastDup {
    input {
        String prefix
        File bam
        File bai
        Int threads
    }

    Int memory_gb = threads * 2

    command <<<
        set -euo pipefail

        fastdup \
            --input "~{bam}" \
            --output "~{prefix}.markdup.bam" \
            --metrics "~{prefix}.fastdup.metrics.txt" \
            --compression-level 1 \
            --num-threads ~{threads} \
            --create-index
    >>>

    output {
        File markdup_bam = "~{prefix}.markdup.bam"
        File markdup_bai = "~{prefix}.markdup.bam.bai"
        File fastdup_stats = "~{prefix}.fastdup.metrics.txt"
    }

    runtime {
        cpu: threads
        memory: "~{memory_gb}G"
        docker: "schemabio/mapping:v1.2.0"
    }
}
