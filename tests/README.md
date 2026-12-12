# Structure LD diagnostic regression tests

Run `python3 tests/run_tests.py` from the repository root with a C++17 compiler
and OpenMP. The runner builds the actual sources with reduced allocation limits
(`MAXLOCI=2048`, `MAXIND=512`) in a temporary directory. Python 3.8+ is sufficient;
no additional Python packages or production data are needed.

`CXX`, `CXXFLAGS` and `LDFLAGS` override the compiler configuration. For Apple
Clang, set `OPENMP_PREFIX` to your libomp installation:

```sh
: "${OPENMP_PREFIX:?Set OPENMP_PREFIX to your libomp installation}"
CXX=c++ \
CXXFLAGS="-O2 -std=c++17 -Xpreprocessor -fopenmp -I${OPENMP_PREFIX}/include" \
LDFLAGS="-L${OPENMP_PREFIX}/lib -Wl,-rpath,${OPENMP_PREFIX}/lib -lomp" \
python3 tests/run_tests.py
```

The C++ test checks known LD values, pair counts, missingness, phased/unphased
sample-size units, one/two threads, missing linked/unlinked pairs, retention of
multiple rounds, and reset behavior. The CLI test checks persistent diagnostics
on failure, quiet mode, stdout mode, and all 20 failed resampling rounds.
These deliberately constructed failure fixtures do not assess demographic
accuracy or reproduce the sea-urchin dataset in issue #24.
