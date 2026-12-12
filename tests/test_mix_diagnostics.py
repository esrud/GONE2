"""Issue #24: failure diagnostics survive the real CLI and resampling path."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

BINARY = Path(sys.argv.pop(1)).resolve()


def diagnostics(text):
    lines = text.splitlines()
    header = next(i for i, line in enumerate(lines) if line.startswith('# round\t'))
    keys = lines[header][2:].split('\t')
    return [dict(zip(keys, line[2:].split('\t')))
            for line in lines[header + 1:] if line.startswith('# ') and
            line[2:].split('\t')[0].isdigit()]


class DiagnosticTests(unittest.TestCase):
    def test_cli(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            # Identical markers guarantee linked d² == unlinked d² for any
            # selected subset, so these fixtures never enter demographic fitting.
            gt = ['0/0'] * 4 + ['1/1'] * 4
            positions = [1] + [int(10 ** (4 + 3.5 * i / 79)) for i in range(80)]
            linked_per_chromosome = sum(b - a > 5000000
                                        for i, a in enumerate(positions)
                                        for b in positions[i + 1:])
            header = ['##fileformat=VCFv4.2',
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' +
                      '\t'.join('s' + str(i) for i in range(8))]
            for chromosomes in [1, 2]:
                rows = [f'{c}\t{bp}\ts{c}_{j}\tA\tC\t.\tPASS\t.\tGT\t' + '\t'.join(gt)
                        for c in range(1, chromosomes + 1)
                        for j, bp in enumerate(positions)]
                (root / 'input.vcf').write_text('\n'.join(header + rows) + '\n')
                for extra in [[], ['-q'], ['-s', '140']] if chromosomes == 2 else [[]]:
                    with self.subTest(chromosomes=chromosomes, options=extra):
                        # Relative input/output names keep fixture logs portable.
                        command = [str(BINARY), '-x', '-r', '1', '-t', '1',
                                   '-S', '24', '-B', '1', '-o', 'result'] + extra + ['input.vcf']
                        run = subprocess.run(command, cwd=root, text=True,
                                             capture_output=True, timeout=30)
                        stats = (root / 'result_GONE2_mix_STATS').read_text()
                        self.assertEqual(run.returncode, 0, run.stderr)
                        self.assertIn('NOT ESTIMATED', stats)
                        rows = diagnostics(stats)
                        expected_rounds = 20 if '-s' in extra else 1
                        self.assertEqual(len(rows), expected_rounds)
                        for number, row in enumerate(rows, 1):
                            self.assertEqual(int(row['round']), number)
                            self.assertEqual(float(row['sampled_individuals']), 8)
                            self.assertEqual(float(row['effective_individuals']), 8)
                            self.assertEqual(row['prerequisite'],
                                             'no_unlinked_pairs' if chromosomes == 1
                                             else 'linked_ld_not_greater')
                            self.assertEqual(float(row['linked_d2']), 4)
                        if chromosomes == 1:
                            self.assertEqual(rows[0]['unlinked_d2'], 'NA')
                            self.assertEqual(int(rows[0]['unlinked_pairs']), 0)
                        elif not extra or extra == ['-q']:
                            self.assertEqual(int(rows[0]['unlinked_pairs']), len(positions) ** 2)
                            self.assertEqual(int(rows[0]['linked_pairs']), 2 * linked_per_chromosome)
                        self.assertFalse((root / 'result_GONE2_mix_Ne').exists())
                        self.assertFalse((root / 'result_GONE2_mix_d2').exists())
                if chromosomes == 2:
                    run = subprocess.run([str(BINARY), '-x', '-p', '-r', '1',
                                          '-t', '1', '-B', '1', '-o', 'stdout', 'input.vcf'],
                                         cwd=root, text=True, capture_output=True, timeout=30)
                    self.assertEqual(len(diagnostics(run.stdout)), 1)
                    self.assertFalse((root / 'stdout_GONE2_mix_STATS').exists())


if __name__ == '__main__':
    unittest.main()
