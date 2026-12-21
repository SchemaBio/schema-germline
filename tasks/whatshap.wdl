version 1.2

import "types.wdl"

task Whatshap {
    input {
        String prefix
        File bam
        File bai
        File vcf
        File vcf_tbi
        String fasta
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        whatshap phase \
            --reference=~{ref_fasta} \
            -o ~{prefix}.phase.vcf \
            ~{vcf} \
            ~{bam}
        bgzip -f ~{prefix}.phase.vcf
        tabix -f -p vcf ~{prefix}.phase.vcf.gz
    >>>

    output {
        File out_vcf = "~{prefix}.phase.vcf.gz"
        File out_vcf_tbi = "~{prefix}.phase.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}