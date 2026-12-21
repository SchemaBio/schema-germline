version 1.2

import "types.wdl"

task Peddy {
    input {
        String prefix
        File vcf
        File vcf_idx
        File ped
        String assembly
        TaskRuntime runtime_cfg
    }

    Map[String, String] sites_map = {
        "GRCh38": "/app/peddy/GRCH38.sites",
        "GRCh37": "/app/peddy/GRCH37.sites"
    }
    String? resolved_sites = if contains_key(sites_map, assembly) then sites_map[assembly] else None

    command <<<
        set -e

        fix_assembly="~{select_first([resolved_sites, ""])}"
        if [ -z "$fix_assembly" ]; then
            echo "Unsupported assembly: ~{assembly}" >&2
            exit 1
        fi
        
        # 将 VCF 和索引软链接到当前执行目录，确保前缀一致以便被顺利读取
        VCF_BASENAME=$(basename ~{vcf})
        ln -s ~{vcf} $VCF_BASENAME
        ln -s ~{vcf_idx} ${VCF_BASENAME}.tbi 
        # 如果你的索引是 .csi 格式，请将上一行的 .tbi 改为 .csi

        echo "开始运行 peddy..."
        peddy \
            -p ~{runtime_cfg.cpu} \
            --sites ${fix_assembly} \
            --prefix ~{prefix} \
            $VCF_BASENAME \
            ~{ped}

        echo "Peddy 主任务完成，正在清理残留进程..."
        pkill -P $$ || true
    >>>

    output {
        File ped_check = "~{prefix}.ped_check.csv"
        File sex_check = "~{prefix}.sex_check.csv"
        File het_check = "~{prefix}.het_check.csv"
    }

    requirements {
        container: runtime_cfg.container
        cpu: runtime_cfg.cpu
        memory: runtime_cfg.memory
    }
}
