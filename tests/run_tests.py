"""Build the actual GONE2 sources and run small regression fixtures.

CXX, CXXFLAGS and LDFLAGS override the compiler configuration. Tests use
MAXLOCI=2048 and MAXIND=512 to keep allocation small, with normal GA defaults.
"""
import os
from pathlib import Path
import shlex
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
CXX = shlex.split(os.environ.get('CXX', 'c++'))
FLAGS = shlex.split(os.environ.get('CXXFLAGS', '-O2 -std=c++17 -fopenmp'))
FLAGS += ['-DMAXLOCI=2048', '-DMAXIND=512', '-DGONE_COMBO']
LINK = shlex.split(os.environ.get('LDFLAGS', ''))


def run(command):
    print('+ ' + shlex.join([str(x) for x in command]), flush=True)
    subprocess.run(command, cwd=ROOT, check=True, timeout=120)


with tempfile.TemporaryDirectory(prefix='gone2-regression-') as tmp:
    build = Path(tmp)
    objects = []
    for source in sorted((ROOT / 'lib').glob('*.cpp')):
        obj = build / (source.stem + '.o')
        run(CXX + FLAGS + ['-c', source, '-o', obj])
        objects.append(obj)
    for source in sorted((ROOT / 'tests').glob('test_*.cpp')):
        name = source.stem
        exe = build / name
        run(CXX + FLAGS + [source] +
            objects + LINK + ['-o', exe])
        run([exe, build / (name + '.txt')])
    cli_tests = sorted((ROOT / 'tests').glob('test_*.py'))
    if cli_tests:
        binary = build / 'gone2'
        run(CXX + FLAGS + [ROOT / 'gone2.cpp'] + objects + LINK + ['-o', binary])
        for source in cli_tests:
            run([sys.executable, source, binary])
print('All issue regression tests passed.', flush=True)
