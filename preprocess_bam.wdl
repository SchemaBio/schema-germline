version 1.2

import "tasks/types.wdl"
import "tasks/fastp.wdl" as FASTP
import "tasks/bwamem.wdl" as BWAMEM
# import "tasks/sambamba.wdl" as SAMBAMBA
import "tasks/fastdup.wdl" as FASTDUP

workflow PreBam {
    input {
        String prefix
        File read_1
        File read_2
        String fasta
        Directory ref_dir
        Int? threads
        File runtime_config = "conf/runtime.local.json"
    }

    Map[String, TaskRuntime] runtime_map = read_json(runtime_config)
    String ref_fasta_name = basename(fasta)

    TaskRuntime fastp_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["Fastp"].container,
        cpu: select_first([threads]),
        memory: runtime_map["Fastp"].memory
    } else runtime_map["Fastp"]

    TaskRuntime bwa_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["BwaAlign"].container,
        cpu: select_first([threads]),
        memory: runtime_map["BwaAlign"].memory
    } else runtime_map["BwaAlign"]

    TaskRuntime fastdup_rt = if defined(threads) then TaskRuntime {
        container: runtime_map["FastDup"].container,
        cpu: select_first([threads]),
        memory: runtime_map["FastDup"].memory
    } else runtime_map["FastDup"]

    # BAM文件生产线
    call FASTP.Fastp as Fastp {
        prefix = prefix,
        read_1 = read_1,
        read_2 = read_2,
        runtime_cfg = fastp_rt
    }
    call BWAMEM.BwaAlign as BwaAlign {
        prefix = prefix,
        read_1 = Fastp.clean_read_1,
        read_2 = Fastp.clean_read_2,
        ref_dir = ref_dir,
        ref_fasta_name = ref_fasta_name,
        runtime_cfg = bwa_rt
    }
    call FASTDUP.FastDup as Markdup {
        prefix = prefix,
        bam = BwaAlign.out_bam,
        bai = BwaAlign.out_bai,
        runtime_cfg = fastdup_rt
    }

    output {
        File out_bam = Markdup.markdup_bam
        File out_bai = Markdup.markdup_bai
        File stat_file = Markdup.fastdup_stats
        File qc_report = Fastp.json_report
    }
}
