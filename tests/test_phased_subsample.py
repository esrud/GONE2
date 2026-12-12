"""Issue #32: exercise file readers, CLI sampling and reported sample sizes.

Usage: python3 tests/test_phased_subsample.py ./gone2
The five-marker fixtures intentionally stop before demographic fitting.
"""
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

BINARY = Path(sys.argv.pop(1)).resolve()


class SubsampleTests(unittest.TestCase):
    def test_requested_individuals(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            n = 120
            rng = random.Random(32)
            genotypes = [[(rng.randrange(2), rng.randrange(2)) for _ in range(n)]
                         for _ in range(5)]
            positions = [1, 1000001, 2000001, 26000001, 27000001]
            vcf = root / 'input.vcf'
            header = ['##fileformat=VCFv4.2',
                      '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t' +
                      '\t'.join('s' + str(i) for i in range(n))]
            rows = ['1\t{}\ts{}\tA\tC\t.\tPASS\t.\tGT\t{}'.format(
                bp, j, '\t'.join(f'{a}|{b}' for a, b in genotypes[j]))
                for j, bp in enumerate(positions)]
            vcf.write_text('\n'.join(header + rows) + '\n')
            (root / 'input.map').write_text(''.join(
                f'1 s{j} {bp / 1000000} {bp}\n' for j, bp in enumerate(positions)))
            (root / 'input.ped').write_text(''.join(
                f'F s{i} 0 0 0 -9 ' + ' '.join(
                    'AC'[a] for locus in genotypes for a in locus[i]) + '\n'
                for i in range(n)))
            (root / 'input.tped').write_text(''.join(
                f'1 s{j} {bp / 1000000} {bp} ' + ' '.join(
                    'AC'[a] for pair in genotypes[j] for a in pair) + '\n'
                for j, bp in enumerate(positions)))
            for extension in ['vcf', 'ped', 'tped']:
                for mode in [0, 2]:
                    for requested in [25, 100, 120, 200, None]:
                        with self.subTest(format=extension, mode=mode, requested=requested):
                            output = root / f'{extension}-{mode}-{requested}'
                            command = [str(BINARY), '-g', str(mode), '-r', '1',
                                       '-t', '1', '-S', '32', '-o', str(output)]
                            if requested is not None:
                                command += ['-i', str(requested)]
                            command += [str(root / ('input.' + extension))]
                            run = subprocess.run(command, capture_output=True, text=True,
                                                 timeout=30)
                            self.assertIn('not enough recombination bins', run.stderr)
                            stats = Path(str(output) + '_GONE2_STATS').read_text().splitlines()
                            label = '# Number of individuals included in the analysis:'
                            actual = int(stats[stats.index(label) + 1])
                            self.assertEqual(actual, min(requested or n, n))


if __name__ == '__main__':
    unittest.main()
