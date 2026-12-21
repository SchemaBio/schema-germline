version 1.2

import "types.wdl"

task DeepVariant {
    input {
        String prefix
        File bam
        File bai
        String fasta
        File bed
        Int flank_size = 50
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        awk 'BEGIN {OFS="\t"} {start=$2; end=$3; new_start=start-~{flank_size}; new_end=end+~{flank_size}; if(new_start<0) new_start=0; print $1,new_start,new_end}' ~{bed} > extended.bed

        /opt/deepvariant/bin/run_deepvariant \
            --model_type WES \
            --ref ~{ref_fasta} \
            --reads ~{bam} \
            --output_vcf ~{prefix}.vcf.gz \
            --output_gvcf ~{prefix}.g.vcf.gz \
            --num_shards ~{runtime_cfg.cpu} \
            --regions extended.bed
    >>>

    output {
        File vcf = "~{prefix}.vcf.gz"
        File vcf_tbi = "~{prefix}.vcf.gz.tbi"
        File gvcf = "~{prefix}.g.vcf.gz"
        File gvcf_tbi = "~{prefix}.g.vcf.gz.tbi"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}