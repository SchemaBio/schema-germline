version 1.2

task CNVKitFix {
    input {
        String prefix
        File target_coverage
        File antitarget_coverage
        File reference
    }

    command <<<
        set -euo pipefail
        cnvkit.py fix "~{target_coverage}" "~{antitarget_coverage}" "~{reference}" -o "~{prefix}.cnvkit.cnr"
    >>>

    output {
        File cnvkit_cnr = "~{prefix}.cnvkit.cnr"
    }

    runtime {
        docker: "schemabio/cnvkit:0.9.13.2"
    }
}

task CNVKitAntitarget {
    input {
        String prefix
        String fasta
        String assembly
        File target_bed
        Directory ref_dir
    }

    command <<<
        set -euo pipefail
        if [ "~{assembly}" == "GRCh38" ]; then
            excludeble_bed="/app/cnvkit/data/hg38_excludeble.bed"
        elif [ "~{assembly}" == "GRCh37" ]; then
            excludeble_bed="/app/cnvkit/data/hg19_excludeble.bed"
        else
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi

        cnvkit.py access "~{ref_dir}/~{fasta}" -x "${excludeble_bed}" -o access.bed
        cnvkit.py antitarget "~{target_bed}" -g access.bed -o "~{prefix}.antitarget.bed"
    >>>

    output {
        File antitarget_bed = "~{prefix}.antitarget.bed"
    }

    runtime {
        docker: "schemabio/cnvkit:0.9.13.2"
    }
}

task CNVKitCoverage {
    input {
        String prefix
        File target_bed
        File antitarget_bed
        File bam
        File bai
        Int threads
    }

    command <<<
        set -euo pipefail
        cnvkit.py coverage "~{bam}" "~{target_bed}" -o "~{prefix}.targetcoverage.cnn" -p ~{threads}
        cnvkit.py coverage "~{bam}" "~{antitarget_bed}" -o "~{prefix}.antitargetcoverage.cnn" -p ~{threads}
    >>>

    output {
        File target_coverage = "~{prefix}.targetcoverage.cnn"
        File antitarget_coverage = "~{prefix}.antitargetcoverage.cnn"
    }

    runtime {
        cpu: threads
        docker: "schemabio/cnvkit:0.9.13.2"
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
    }

    command <<<
        set -euo pipefail
        cnvkit.py reference -f "~{ref_dir}/~{fasta}" -o ~{prefix}.cnvkit.ref.cnn \
            ~{sep(" ", target_coverages)} \
            ~{sep(" ", antitarget_coverages)}
    >>>

    output {
        File reference = "~{prefix}.cnvkit.ref.cnn"
    }

    runtime {
        docker: "schemabio/cnvkit:0.9.13.2"
    }
}

