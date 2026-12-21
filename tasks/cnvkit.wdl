version 1.2

import "types.wdl"

task CNVKitFix {
    input {
        String prefix
        File target_coverage
        File antitarget_coverage
        File reference
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        cnvkit.py fix "~{target_coverage}" "~{antitarget_coverage}" "~{reference}" -o "~{prefix}.cnvkit.cnr"
    >>>

    output {
        File cnvkit_cnr = "~{prefix}.cnvkit.cnr"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitAntitarget {
    input {
        String prefix
        String fasta
        String assembly
        File target_bed
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)
    Map[String, String] exclude_bed_map = {
        "GRCh38": "/app/cnvkit/data/hg38_excludeble.bed",
        "GRCh37": "/app/cnvkit/data/hg19_excludeble.bed"
    }
    String? resolved_exclude_bed = if contains_key(exclude_bed_map, assembly) then exclude_bed_map[assembly] else None

    command <<<
        set -euo pipefail
        excludeble_bed="~{select_first([resolved_exclude_bed, ""])}"
        if [ -z "$excludeble_bed" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        cnvkit.py access "~{ref_fasta}" -x "${excludeble_bed}" -o access.bed
        cnvkit.py antitarget "~{target_bed}" -g access.bed -o "~{prefix}.antitarget.bed"
    >>>

    output {
        File antitarget_bed = "~{prefix}.antitarget.bed"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

task CNVKitCoverage {
    input {
        String prefix
        File target_bed
        File antitarget_bed
        File bam
        File bai
        TaskRuntime runtime_cfg
    }

    command <<<
        set -euo pipefail
        cnvkit.py coverage "~{bam}" "~{target_bed}" -o "~{prefix}.targetcoverage.cnn" -p ~{runtime_cfg.cpu}
        cnvkit.py coverage "~{bam}" "~{antitarget_bed}" -o "~{prefix}.antitargetcoverage.cnn" -p ~{runtime_cfg.cpu}
    >>>

    output {
        File target_coverage = "~{prefix}.targetcoverage.cnn"
        File antitarget_coverage = "~{prefix}.antitargetcoverage.cnn"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

# CNVKit的这个步骤要求输入的fai必须是比fasta新的，此处在初始化流程中修改
task CNVKitReference {
    input {
        String prefix
        String fasta
        Array[File] target_coverages
        Array[File] antitarget_coverages
        Directory ref_dir
        TaskRuntime runtime_cfg
    }

    String ref_fasta = join_paths(ref_dir, fasta)

    command <<<
        set -euo pipefail
        cnvkit.py reference -f "~{ref_fasta}" -o ~{prefix}.cnvkit.ref.cnn \
            ~{sep(" ", target_coverages)} \
            ~{sep(" ", antitarget_coverages)}
    >>>

    output {
        File reference = "~{prefix}.cnvkit.ref.cnn"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}

