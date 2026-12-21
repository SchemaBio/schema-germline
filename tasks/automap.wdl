version 1.2

import "types.wdl"

task AutoMap {
    input {
        String prefix
        File vcf
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] assembly_map = {
        "GRCh38": "hg38",
        "GRCh37": "hg19"
    }
    String? resolved_assembly = if contains_key(assembly_map, assembly) then assembly_map[assembly] else None

    command <<<
        fix_assembly="~{select_first([resolved_assembly, ""])}"
        if [ -z "$fix_assembly" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi
        
        echo -e "#Chr\tBegin\tEnd\tSize(Mb)\tNb_variants\tPercentage_homozygosity\n" > ~{prefix}.ROH.txt

        bash /opt/AutoMap/AutoMap_v1.3.sh \
            --vcf ~{vcf} \
            --genome ${fix_assembly} \
            --out result \
            --id ~{prefix}
        
        if [ -f result/~{prefix}.HomRegions.tsv ]; then
            cat result/~{prefix}.HomRegions.tsv | grep -v '##' > ~{prefix}.ROH.txt
        fi
    >>>

    output {
        File combined_tsv = "~{prefix}.ROH.txt"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}