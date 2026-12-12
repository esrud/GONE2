// Issue #31: exercise the real intermediate-file reader, including reuse.
#include "../lib/gsample.hpp"
#include <cstdio>
#include <memory>

int main(int argc, char** argv) {
  if (argc != 2) return 2; // caller supplies a temporary filename
  auto sample = std::unique_ptr<GsampleInfo>(new GsampleInfo());
  int failures = 0;
  for (int mode : {0, 1, 2, 3}) {
    for (double f : {0.2, 0.0, -0.2}) {
      std::ofstream out(argv[1]);
      out << mode << "\n100\n" << f << "\n0\n"
          << "10000 0.15 0.02\n10000 0.10 0.03\n10000 0.05 0.04\n";
      out.close();
      sample->flags = FLAG_NBINS;
      sample->nBins = 3;
      const int n = ProcessFile(argv[1], 0.0, 0.5, sample.get());
      const double expectedF = mode == 2 ? (1.0 + f * 99.0) / (99.0 + f)
          : mode == 0 ? (1.0 + f * 199.0) / (199.0 + f) : 0.0;
      const double expectedZ = (mode == 2 ? 1.0 + expectedF : 1.0) / 99.0;
      if (n != 3 || std::abs(sample->fVal - expectedF) > 1e-14 ||
          std::abs(sample->sampleZ4 - expectedZ) > 1e-14) {
        std::cerr << "mode=" << mode << " f=" << f
                  << " sampleZ4=" << sample->sampleZ4
                  << " expected=" << expectedZ << '\n';
        ++failures;
      }
    }
  }
  std::remove(argv[1]);
  return failures ? 1 : 0;
}
