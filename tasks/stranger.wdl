version 1.2

import "types.wdl"

task Stranger {
    input {
        String prefix
        File vcf
        String assembly
        TaskRuntime runtime_cfg
    }

    # Convert assembly format in WDL, not shell
    String fix_assembly = if assembly == "GRCh38" then "grch38"
                         else if assembly == "GRCh37" then "grch37"
                         else "grch38"  # default fallback

    command {
        stranger ~{vcf} -f /app/stranger/stranger/resources/variant_catalog_~{fix_assembly}.json > ~{prefix}.str.anno.vcf
    }

    output {
        File anno_vcf = "~{prefix}.str.anno.vcf"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
