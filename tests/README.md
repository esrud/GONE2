# Regression tests

Run from the repository root with Python 3.8+, a C++17 compiler and OpenMP:

```sh
python3 tests/run_tests.py
```

The runner discovers `tests/test_*.cpp` and `tests/test_*.py`, compiles the actual
GONE2 sources in a temporary directory, and runs the available regression tests.
No Python packages, production datasets or network access are required.

Set `CXX`, `CXXFLAGS` and `LDFLAGS` to select a compiler or OpenMP installation.
For Apple Clang, set `OPENMP_PREFIX` to your libomp installation and run:

```sh
: "${OPENMP_PREFIX:?Set OPENMP_PREFIX to your libomp installation}"
CXX=c++ \
CXXFLAGS="-O2 -std=c++17 -Xpreprocessor -fopenmp -I${OPENMP_PREFIX}/include" \
LDFLAGS="-L${OPENMP_PREFIX}/lib -Wl,-rpath,${OPENMP_PREFIX}/lib -lomp" \
python3 tests/run_tests.py
```

For AddressSanitizer and UndefinedBehaviorSanitizer, add
`-fsanitize=address,undefined -fno-omit-frame-pointer` to `CXXFLAGS`.

Test builds use `MAXLOCI=2048` and `MAXIND=512` for small allocations, with normal
GA defaults. Each test identifies the issue it covers. The small CLI fixtures
intentionally stop before demographic inference because they have fewer than
15 recombination bins. These tests verify implementation behaviour, not the
magnitude or direction of changes in final inferred Ne.
