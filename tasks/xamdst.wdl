version 1.2

import "types.wdl"

task Xamdst {
    input {
        String prefix
        File bam
        File bai
        File bed
        TaskRuntime runtime_cfg
    }

    command <<<
        xamdst -1 -p ~{bed} -o result --threads ~{runtime_cfg.cpu} --cutoffdepth 1000 ~{bam}
        cp result/coverage.report.json ~{prefix}.xamdst.report.json
    >>>

    output {
        File xamdst_report = "~{prefix}.xamdst.report.json"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}