"""Verify FastDup WDL command and auto-detecting metrics parsing in generate_qc_report.py."""
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.generate_qc_report import parse_sambamba_stats

BASH = shutil.which('bash')
if os.name == 'nt':
    BASH = r'C:\Program Files\Git\bin\bash.exe'

SAMPLE_FASTDUP_METRICS = """## StringHeader
# fastdup --metrics fastdup.metrix.txt --compression-level 1 --input sample.sorted.bam --output fastdup.bam --num-threads 8
## StringHeader
# Started on: December 17, 2026 at 09:29:50 AM UTC

## METRICS
LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\tUNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\tREAD_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE
e6a9e13f-4d4e-43cd-8a86-8e6020528d39\t7882\t15869625\t33081\t48522\t1575\t167426\t144\t0.0105971\t747442984

## HISTOGRAM\tDouble
BIN CoverageMult
1\t1.000009
2\t1.979010
"""

LEGACY_SAMBAMBA_STATS = """Total Reads:          92689731
Duplicate Reads:      22591790
Unique Reads:         70097941
PERCENT_DUPLICATION:  0.2437
--------------------------------------
ESTIMATED_LIBRARY_SIZE: 123456789
"""


class FastDupCommandTest(unittest.TestCase):
    def run_fastdup(self, metrics_text, *, prefix='sample', threads=8, fail_fastdup=False):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            tools = root / 'bin'
            tools.mkdir()
            metrics_fixture = root / 'fixture.metrics.txt'
            metrics_fixture.write_text(metrics_text, encoding='utf-8')
            in_bam = root / f'{prefix}.sorted.bam'
            in_bam.write_text('BAM', encoding='utf-8')
            in_bai = root / f'{prefix}.sorted.bam.bai'
            in_bai.write_text('BAI', encoding='utf-8')

            fastdup_script = (
                '#!/bin/bash\n'
                'printf "%s\\n" "$@" > "$FASTDUP_ARGS"\n'
                + ('exit 2\n' if fail_fastdup else '')
                + 'out=""\n'
                'metrics=""\n'
                'create_index=0\n'
                'while [ $# -gt 0 ]; do\n'
                '    case "$1" in\n'
                '        --output) out="$2"; shift 2 ;;\n'
                '        --metrics) metrics="$2"; shift 2 ;;\n'
                '        --create-index) create_index=1; shift ;;\n'
                '        *) shift ;;\n'
                '    esac\n'
                'done\n'
                'echo "MARKDUP_BAM" > "$out"\n'
                'if [ "$create_index" -eq 1 ]; then echo "MARKDUP_BAI" > "${out}.bai"; fi\n'
                'cp "$METRICS_FIXTURE" "$metrics"\n'
            )
            fastdup = tools / 'fastdup'
            fastdup.write_text(fastdup_script, encoding='utf-8')
            fastdup.chmod(0o755)

            wdl = (ROOT / 'tasks/fastdup.wdl').read_text(encoding='utf-8')
            command = wdl.split('command <<<', 1)[1].split('>>>', 1)[0]
            substitutions = {
                'prefix': prefix,
                'bam': in_bam.as_posix(),
                'bai': in_bai.as_posix(),
                'runtime_cfg.cpu': str(threads),
            }
            command = re.sub(r'~\{([^}]+)\}', lambda match: substitutions[match[1]], command)

            env = dict(
                os.environ,
                PATH=tools.as_posix() + os.pathsep + os.environ['PATH'],
                FASTDUP_ARGS=(root / 'fastdup.args').as_posix(),
                METRICS_FIXTURE=metrics_fixture.as_posix(),
            )
            if os.name == 'nt':
                env['PATH'] = tools.as_posix() + os.pathsep + r'C:\Program Files\Git\usr\bin' + os.pathsep + os.environ['PATH']

            result = subprocess.run([BASH, '-c', command], cwd=root, env=env, capture_output=True, text=True)
            metrics_path = root / f'{prefix}.fastdup.metrics.txt'
            artifacts = {
                'bam_exists': (root / f'{prefix}.markdup.bam').exists(),
                'bai_exists': (root / f'{prefix}.markdup.bam.bai').exists(),
                'metrics_exists': metrics_path.exists(),
                'parsed_metrics': parse_sambamba_stats(str(metrics_path)) if metrics_path.exists() else {},
                'fastdup_args': (root / 'fastdup.args').read_text(encoding='utf-8').splitlines()
                if (root / 'fastdup.args').exists()
                else [],
            }
            return result, artifacts

    def test_fastdup_command_produces_bam_bai_and_parseable_metrics(self):
        result, artifacts = self.run_fastdup(SAMPLE_FASTDUP_METRICS, prefix='case1', threads=8)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertTrue(artifacts['bam_exists'])
        self.assertTrue(artifacts['bai_exists'])
        self.assertTrue(artifacts['metrics_exists'])

        self.assertIn('--compression-level', artifacts['fastdup_args'])
        self.assertIn('1', artifacts['fastdup_args'])
        self.assertIn('--create-index', artifacts['fastdup_args'])
        self.assertIn('--num-threads', artifacts['fastdup_args'])
        self.assertIn('8', artifacts['fastdup_args'])

        self.assertEqual(
            artifacts['parsed_metrics'],
            {
                'total_reads': 31747132,
                'duplicate_reads': 336427,
                'unique_reads': 31410705,
                'percent_duplication': 0.0105971,
                'estimated_library_size': 747442984,
            },
        )

    def test_failed_fastdup_aborts_task(self):
        result, artifacts = self.run_fastdup(SAMPLE_FASTDUP_METRICS, fail_fastdup=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(artifacts['bam_exists'])


class AutoDetectStatsParserTest(unittest.TestCase):
    def parse_text(self, text):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / 'stats.txt'
            path.write_text(text, encoding='utf-8')
            return parse_sambamba_stats(str(path))

    def test_auto_detects_legacy_sambamba_stats(self):
        self.assertEqual(
            self.parse_text(LEGACY_SAMBAMBA_STATS),
            {
                'total_reads': 92689731,
                'duplicate_reads': 22591790,
                'unique_reads': 70097941,
                'percent_duplication': 0.2437,
                'estimated_library_size': 123456789,
            },
        )

    def test_auto_detects_fastdup_metrics(self):
        self.assertEqual(
            self.parse_text(SAMPLE_FASTDUP_METRICS),
            {
                'total_reads': 31747132,
                'duplicate_reads': 336427,
                'unique_reads': 31410705,
                'percent_duplication': 0.0105971,
                'estimated_library_size': 747442984,
            },
        )

    def test_auto_detects_picard_metrics_with_blank_optional_fields(self):
        picard_metrics = (
            '## METRICS CLASS\tpicard.sam.DuplicationMetrics\n'
            'LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t'
            'UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t'
            'READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE\n'
            'LIB1\t4\t10\t0\t2\t1\t2\t2\t?\t\n'
        )
        self.assertEqual(
            self.parse_text(picard_metrics),
            {
                'total_reads': 24,
                'duplicate_reads': 5,
                'unique_reads': 19,
                'percent_duplication': 5 / 24,
                'estimated_library_size': 0,
            },
        )

    def test_zero_reads_fastdup_metrics(self):
        zero_metrics = (
            '## METRICS\n'
            'LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t'
            'UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t'
            'READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE\n'
            'EMPTY\t0\t0\t0\t0\t0\t0\t0\t0\t0\n'
        )
        self.assertEqual(
            self.parse_text(zero_metrics),
            {
                'total_reads': 0,
                'duplicate_reads': 0,
                'unique_reads': 0,
                'percent_duplication': 0.0,
                'estimated_library_size': 0,
            },
        )

    def test_multi_library_fastdup_metrics(self):
        multi_metrics = (
            '## METRICS\n'
            'LIBRARY\tUNPAIRED_READS_EXAMINED\tREAD_PAIRS_EXAMINED\tSECONDARY_OR_SUPPLEMENTARY_RDS\t'
            'UNMAPPED_READS\tUNPAIRED_READ_DUPLICATES\tREAD_PAIR_DUPLICATES\t'
            'READ_PAIR_OPTICAL_DUPLICATES\tPERCENT_DUPLICATION\tESTIMATED_LIBRARY_SIZE\n'
            'LIB1\t10\t100\t0\t0\t2\t10\t0\t0.104762\t500\n'
            'LIB2\t30\t200\t0\t0\t6\t40\t0\t0.200000\t1000\n'
        )
        self.assertEqual(
            self.parse_text(multi_metrics),
            {
                'total_reads': 640,
                'duplicate_reads': 108,
                'unique_reads': 532,
                'percent_duplication': 108 / 640,
                'estimated_library_size': 1500,
            },
        )

    def test_empty_or_unrecognized_file_returns_empty_dict(self):
        self.assertEqual(self.parse_text('## StringHeader\n# Started on: today\n'), {})

    def test_generate_qc_report_cli_accepts_both_formats(self):
        script = ROOT / 'scripts/generate_qc_report.py'
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            for flag in ['--stat-file', '--sambamba-stats']:
                for name, content, expected_lib in [
                    ('fastdup', SAMPLE_FASTDUP_METRICS, 747442984),
                    ('sambamba', LEGACY_SAMBAMBA_STATS, 123456789),
                ]:
                    with self.subTest(flag=flag, name=name):
                        stats_file = root / f'{name}.txt'
                        out_json = root / f'{name}.{flag.lstrip("-")}.qc.json'
                        stats_file.write_text(content, encoding='utf-8')
                        res = subprocess.run(
                            [sys.executable, str(script), '--sample', name, '--output', str(out_json), flag, str(stats_file)],
                            capture_output=True,
                            text=True,
                        )
                        self.assertEqual(res.returncode, 0, res.stderr)
                        report = json.loads(out_json.read_text(encoding='utf-8'))
                        self.assertEqual(report['sambamba']['estimated_library_size'], expected_lib)
                        self.assertEqual(
                            set(report['sambamba'].keys()),
                            {'total_reads', 'duplicate_reads', 'unique_reads', 'percent_duplication', 'estimated_library_size'},
                        )


if __name__ == '__main__':
    unittest.main()
