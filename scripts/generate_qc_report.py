#!/usr/bin/env python3
"""
全外显子质控报表生成脚本
从test文件夹的中间文件提取关键质控信息，生成JSON格式报表
"""

import json
import math
import argparse


def parse_fastp_stats(fastp_file: str) -> dict:
    """
    从fastp_stats.json提取过滤前后的关键指标

    返回:
        dict: 包含before_filtering和after_filtering的质控数据
    """
    with open(fastp_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    summary = data.get('summary', {})

    result = {}

    # 提取过滤前数据
    before = summary.get('before_filtering', {})
    result['before_filtering'] = {
        'total_reads': before.get('total_reads', 0),
        'total_bases': before.get('total_bases', 0),
        'q20_rate': before.get('q20_rate', 0),
        'q30_rate': before.get('q30_rate', 0),
        'read1_mean_length': before.get('read1_mean_length', 0),
        'read2_mean_length': before.get('read2_mean_length', 0),
        'gc_content': before.get('gc_content', 0)
    }

    # 提取过滤后数据
    after = summary.get('after_filtering', {})
    result['after_filtering'] = {
        'total_reads': after.get('total_reads', 0),
        'total_bases': after.get('total_bases', 0),
        'q20_rate': after.get('q20_rate', 0),
        'q30_rate': after.get('q30_rate', 0),
        'read1_mean_length': after.get('read1_mean_length', 0),
        'read2_mean_length': after.get('read2_mean_length', 0),
        'gc_content': after.get('gc_content', 0)
    }

    return result


def parse_xamdst_report(xamdst_file: str) -> dict:
    """
    从xamdst.report.json提取比对和覆盖度关键指标

    返回:
        dict: 包含比对统计和覆盖度数据
    """
    with open(xamdst_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    result = {}

    # 提取比对统计
    total = data.get('total', {})
    result['mapped_reads'] = total.get('mapped_reads', 0)
    result['mapped_reads_fraction'] = total.get('mapped_reads_fraction', 0)

    # 提取插入片段大小
    insert_size = data.get('insert_size', {})
    result['insert_size_average'] = insert_size.get('average', 0)
    result['insert_size_median'] = insert_size.get('median', 0)

    # 提取目标区域统计
    target = data.get('target', {})
    result['target_data_fraction_all'] = target.get('target_data_fraction_all', 0)
    result['average_depth'] = target.get('average_depth', 0)
    result['average_depth_rmdup'] = target.get('average_depth_rmdup', 0)
    result['region_length'] = target.get('region_length', 0)

    # 提取覆盖度指标（去重后数据）
    coverage_rmdup = target.get('coverage_rmdup', {})
    result['coverage_gt_0x'] = coverage_rmdup.get('gt_0x', 0)
    result['coverage_gte_30x'] = coverage_rmdup.get('gte_30x', 0)
    result['coverage_gte_100x'] = coverage_rmdup.get('gte_100x', 0)

    # gt_0_2_avg 使用去重前数据
    coverage = target.get('coverage', {})
    result['coverage_gt_0_2_avg'] = coverage.get('gt_0_2_avg', 0)

    return result


def parse_mt_xamdst_report(mt_xamdst_file: str) -> dict:
    """
    从mt.xamdst.report.json提取线粒体覆盖度指标

    返回:
        dict: 包含线粒体去重后覆盖度数据
    """
    with open(mt_xamdst_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    result = {}

    target = data.get('target', {})

    result['mt_average_depth'] = target.get('average_depth', 0)
    result['mt_average_depth_rmdup'] = target.get('average_depth_rmdup', 0)

    coverage_rmdup = target.get('coverage_rmdup', {})

    result['mt_coverage_gt_0x'] = coverage_rmdup.get('gt_0x', 0)

    # gte_1000x 在 custom 字段中
    custom = coverage_rmdup.get('custom', {})
    result['mt_coverage_gte_1000x'] = custom.get('gte_1000x', 0)

    return result


def parse_fingerprint(fingerprint_file: str) -> dict:
    """
    从fingerprint.json提取指纹信息

    返回:
        dict: 包含fingerprint和fingerprint_hash
    """
    with open(fingerprint_file, 'r', encoding='utf-8') as f:
        data = json.load(f)

    result = {
        'fingerprint': data.get('fingerprint', ''),
        'fingerprint_hash': data.get('fingerprint_hash', '')
    }

    return result


def parse_metrics(metrics_file: str) -> dict:
    """
    从metrics.txt提取Picard比对质量指标

    返回:
        dict: 包含PF_MISMATCH_RATE
    """
    result = {}

    with open(metrics_file, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    # 找到METRICS CLASS行和数据行
    for i, line in enumerate(lines):
        if line.startswith('## METRICS CLASS'):
            # 下一行是列名，再下一行开始是数据
            header_line = lines[i + 1].strip()
            data_lines = []
            for j in range(i + 2, len(lines)):
                data_line = lines[j].strip()
                if data_line and not data_line.startswith('##'):
                    data_lines.append(data_line)
                else:
                    break

            # 解析列名
            headers = header_line.split('\t')

            # 找PAIR行的数据（整体统计）
            for data_line in data_lines:
                values = data_line.split('\t')
                if values[0] == 'PAIR':
                    # 找到PF_MISMATCH_RATE列
                    for idx, header in enumerate(headers):
                        if header == 'PF_MISMATCH_RATE':
                            result['pf_mismatch_rate'] = float(values[idx]) if idx < len(values) else 0
                            break
                    break
            break

    return result


def parse_hs_metrics(hs_file: str) -> dict:
    """
    从hs.txt提取Picard HsMetrics靶向测序质控指标

    返回:
        dict: 包含覆盖度和富集效率相关指标
    """
    result = {}

    with open(hs_file, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    # 找到METRICS CLASS行和数据行
    for i, line in enumerate(lines):
        if line.startswith('## METRICS CLASS') and 'HsMetrics' in line:
            # 下一行是列名，再下一行开始是数据
            header_line = lines[i + 1].strip()
            data_line = lines[i + 2].strip()

            if data_line and not data_line.startswith('##'):
                headers = header_line.split('\t')
                values = data_line.split('\t')

                # 提取关键指标
                key_fields = [
                    'MEAN_TARGET_COVERAGE',
                    'MEDIAN_TARGET_COVERAGE',
                    'PCT_TARGET_BASES_30X',
                    'PCT_TARGET_BASES_100X',
                    'ZERO_CVG_TARGETS_PCT',
                    'FOLD_ENRICHMENT',
                    'HET_SNP_SENSITIVITY',
                    'FOLD_80_BASE_PENALTY'
                ]

                for idx, header in enumerate(headers):
                    if header in key_fields and idx < len(values):
                        key_name = header.lower()
                        try:
                            result[key_name] = float(values[idx])
                        except ValueError:
                            result[key_name] = values[idx]
            break

    return result


def parse_sry_count(sry_file: str, cutoff: int) -> dict:
    """
    从SRY.count.txt提取SRY计数并判断性别

    参数:
        cutoff: SRY计数阈值，大于此值为male

    返回:
        dict: 包含sry_count和predicted_gender
    """
    result = {}

    with open(sry_file, 'r', encoding='utf-8') as f:
        content = f.read().strip()

    try:
        sry_count = int(content)
    except ValueError:
        sry_count = 0

    result['sry_count'] = sry_count
    result['predicted_gender'] = 'male' if sry_count > cutoff else 'female'

    return result


def _parse_markdup_metrics_lines(lines: list) -> dict:
    """
    从FastDup或Picard MarkDuplicates输出的metrics表提取与sambamba.stats一致的指标
    """
    required_cols = {
        'UNPAIRED_READS_EXAMINED',
        'READ_PAIRS_EXAMINED',
        'UNPAIRED_READ_DUPLICATES',
        'READ_PAIR_DUPLICATES',
    }

    header_idx = None
    for i, raw_line in enumerate(lines):
        stripped = raw_line.strip()
        if stripped == '## METRICS' or stripped.startswith('## METRICS\t') or stripped.startswith('## METRICS '):
            j = i + 1
            while j < len(lines) and not lines[j].strip():
                j += 1
            if j < len(lines):
                header_idx = j
            break

    if header_idx is None:
        for i, raw_line in enumerate(lines):
            if '\t' in raw_line and not raw_line.lstrip().startswith('#'):
                cols = {h.strip() for h in raw_line.rstrip('\r\n').split('\t')}
                if required_cols.issubset(cols):
                    header_idx = i
                    break

    if header_idx is None:
        return {}

    headers = [h.strip() for h in lines[header_idx].rstrip('\r\n').split('\t')]
    col_idx = {name: idx for idx, name in enumerate(headers)}
    if not required_cols.issubset(col_idx):
        return {}

    data_rows = []
    for raw_line in lines[header_idx + 1:]:
        stripped = raw_line.strip()
        if not stripped or stripped.startswith('##'):
            break
        data_rows.append(raw_line.rstrip('\r\n').split('\t'))

    if not data_rows:
        return {}

    def get_cell(values: list, col_name: str) -> str:
        idx = col_idx.get(col_name)
        if idx is None or idx >= len(values):
            return ''
        return values[idx].strip()

    def to_int(text: str) -> int:
        if not text:
            return 0
        try:
            return int(float(text))
        except ValueError:
            return 0

    unpaired_examined = 0
    pairs_examined = 0
    unpaired_dups = 0
    pair_dups = 0
    est_lib_size = 0
    raw_pct_dup = ''

    for row_num, values in enumerate(data_rows):
        unpaired_examined += to_int(get_cell(values, 'UNPAIRED_READS_EXAMINED'))
        pairs_examined += to_int(get_cell(values, 'READ_PAIRS_EXAMINED'))
        unpaired_dups += to_int(get_cell(values, 'UNPAIRED_READ_DUPLICATES'))
        pair_dups += to_int(get_cell(values, 'READ_PAIR_DUPLICATES'))
        est_lib_size += to_int(get_cell(values, 'ESTIMATED_LIBRARY_SIZE'))
        if row_num == 0:
            raw_pct_dup = get_cell(values, 'PERCENT_DUPLICATION')

    total_reads = unpaired_examined + pairs_examined * 2
    duplicate_reads = unpaired_dups + pair_dups * 2
    unique_reads = max(0, total_reads - duplicate_reads)

    percent_duplication = None
    if len(data_rows) == 1 and raw_pct_dup:
        try:
            parsed_pct = float(raw_pct_dup)
            if math.isfinite(parsed_pct):
                percent_duplication = parsed_pct
        except ValueError:
            pass
    if percent_duplication is None:
        percent_duplication = (duplicate_reads / total_reads) if total_reads > 0 else 0.0

    return {
        'total_reads': total_reads,
        'duplicate_reads': duplicate_reads,
        'unique_reads': unique_reads,
        'percent_duplication': percent_duplication,
        'estimated_library_size': est_lib_size,
    }


def parse_sambamba_stats(sambamba_file: str) -> dict:
    """
    自动识别并提取去重与文库复杂度指标，兼容两种格式:
    1. FastDup / Picard MarkDuplicates 输出的 ## METRICS 表格文件
    2. 历史 sambamba.stats 的 Key: Value 文本格式

    返回:
        dict: 包含total_reads, duplicate_reads, unique_reads,
              percent_duplication, estimated_library_size
    """
    with open(sambamba_file, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    metrics_result = _parse_markdup_metrics_lines(lines)
    if metrics_result:
        return metrics_result

    result = {}
    for line in lines:
        line = line.strip()
        if ':' in line:
            key, value = line.split(':', 1)
            key = key.strip()
            value = value.strip()

            if key == 'Total Reads':
                try:
                    result['total_reads'] = int(value)
                except ValueError:
                    pass
            elif key == 'Duplicate Reads':
                try:
                    result['duplicate_reads'] = int(value)
                except ValueError:
                    pass
            elif key == 'Unique Reads':
                try:
                    result['unique_reads'] = int(value)
                except ValueError:
                    pass
            elif key == 'PERCENT_DUPLICATION':
                try:
                    result['percent_duplication'] = float(value)
                except ValueError:
                    pass
            elif key == 'ESTIMATED_LIBRARY_SIZE':
                try:
                    result['estimated_library_size'] = int(float(value))
                except ValueError:
                    pass

    return result


def parse_library_complexity(lc_file: str) -> dict:
    """
    从GATK EstimateLibraryComplexity输出文件提取文库复杂度指标

    返回:
        dict: 包含estimated_library_size, percent_duplication等
    """
    result = {}

    with open(lc_file, 'r', encoding='utf-8') as f:
        lines = f.readlines()

    # 找到METRICS CLASS行和数据行
    for i, line in enumerate(lines):
        if line.startswith('## METRICS CLASS'):
            # 下一行是列名，再下一行开始是数据
            header_line = lines[i + 1].strip()
            data_line = lines[i + 2].strip()

            if data_line and not data_line.startswith('##'):
                headers = header_line.split('\t')
                values = data_line.split('\t')

                # 提取关键指标
                key_fields = [
                    'ESTIMATED_LIBRARY_SIZE',
                    'UNIQUE_READ_PAIRS',
                    'DUPLICATE_READ_PAIRS',
                    'PERCENT_DUPLICATION',
                    'MAX_LIBRARY_SIZE',
                    'MIN_LIBRARY_SIZE'
                ]

                for idx, header in enumerate(headers):
                    if header in key_fields and idx < len(values):
                        key_name = header.lower()
                        try:
                            result[key_name] = float(values[idx])
                        except ValueError:
                            result[key_name] = values[idx]
            break

    return result


def main():
    parser = argparse.ArgumentParser(description='生成全外显子质控报表')
    parser.add_argument('--sample', required=True, help='样本编号')
    parser.add_argument('--output', required=True, help='输出JSON报表路径')
    parser.add_argument('--sry-cutoff', type=int, default=10, help='SRY count cutoff for gender determination (default: 10)')
    parser.add_argument('--fastp', help='fastp_stats.json文件路径')
    parser.add_argument('--xamdst', help='xamdst.report.json文件路径')
    parser.add_argument('--mt-xamdst', help='mt.xamdst.report.json文件路径')
    parser.add_argument('--fingerprint', help='fingerprint.json文件路径')
    parser.add_argument('--metrics', help='metrics.txt文件路径')
    parser.add_argument('--hs', help='hs.txt文件路径')
    parser.add_argument('--sry', help='SRY.count.txt文件路径')
    parser.add_argument('--library-complexity', help='GATK EstimateLibraryComplexity输出文件路径')
    parser.add_argument('--stat-file', '--sambamba-stats', dest='stat_file', help='sambamba.stats或FastDup/Picard metrics文件路径')
    args = parser.parse_args()

    # 初始化报表数据
    report = {
        'sample_id': args.sample,
        'fastp': {},
        'xamdst': {},
        'mt_xamdst': {},
        'fingerprint': {},
        'metrics': {},
        'hs_metrics': {},
        'sry': {},
        'library_complexity': {},
        'sambamba': {}
    }

    # 解析各个输入文件
    if args.fastp:
        report['fastp'] = parse_fastp_stats(args.fastp)

    if args.xamdst:
        report['xamdst'] = parse_xamdst_report(args.xamdst)

    if args.mt_xamdst:
        report['mt_xamdst'] = parse_mt_xamdst_report(args.mt_xamdst)

    if args.fingerprint:
        report['fingerprint'] = parse_fingerprint(args.fingerprint)

    if args.metrics:
        report['metrics'] = parse_metrics(args.metrics)

    if args.hs:
        report['hs_metrics'] = parse_hs_metrics(args.hs)

    if args.sry:
        report['sry'] = parse_sry_count(args.sry, args.sry_cutoff)

    if args.library_complexity:
        report['library_complexity'] = parse_library_complexity(args.library_complexity)

    if args.stat_file:
        report['sambamba'] = parse_sambamba_stats(args.stat_file)

    # 输出JSON报表
    with open(args.output, 'w', encoding='utf-8') as f:
        json.dump(report, f, indent=2, ensure_ascii=False)


if __name__ == '__main__':
    main()