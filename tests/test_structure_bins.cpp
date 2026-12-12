// Issue #28: preserve the affine structure transform during bin compaction.
#include "../lib/gsample.hpp"
#include <memory>

static bool close(double a, double b) { return std::abs(a - b) < 1e-12; }

int main(int argc, char** argv) {
  if (argc != 2) return 2;
  int failures = 0;
  for (bool structured : {false, true}) {
    for (int target : {4, 3, 1}) {
      auto s = std::unique_ptr<GsampleInfo>(new GsampleInfo());
      s->flags = FLAG_NBINS;
      s->nBins = target;
      // Deliberately unsorted; the first merge combines c=.15 and c=.10.
      std::ofstream out(argv[1]);
      out << "0\n100\n0\n0\n";
      const double c[] = {0.05, 0.15, 0.10, 0.025};
      const double n[] = {1000, 100, 200, 4000};
      const double scale[] = {0.3, 0.8, 0.7, 0.2};
      const double offset[] = {0.03, 0.01, 0.02, 0.04};
      for (int i = 0; i < 4; ++i) {
        out << n[i] << ' ' << c[i] << ' ' << 0.02 + i * 0.01;
        if (structured) out << ' ' << scale[i] << ' ' << offset[i];
        out << '\n';
      }
      out.close();
      const int count = ProcessFile(argv[1], 0, 0.5, s.get());
      double sumN = 0, sumScale = 0, sumOffset = 0;
      for (int i = 0; i < count; ++i) {
        const int idx = s->indx[i];
        sumN += s->nBin[idx];
        sumScale += s->nBin[idx] * s->structScale[idx];
        sumOffset += s->nBin[idx] * s->structOffset[idx];
      }
      if (count != target || !close(sumN, 5300) ||
          !close(sumScale, structured ? 1320 : 5300) ||
          !close(sumOffset, structured ? 195 : 0)) {
        std::cerr << "target=" << target << " structured=" << structured
                  << " totals=" << sumN << ',' << sumScale << ',' << sumOffset << '\n';
        ++failures;
      }
      if (target == 3 && structured) {
        const int merged = s->indx[0], shifted = s->indx[1], tail = s->indx[2];
        if (!close(s->cVal[merged], 0.1125) ||
            !close(s->structScale[merged], 220.0 / 300) ||
            !close(s->structOffset[merged], 5.0 / 300) ||
            !close(s->cVal[shifted], 0.05) ||
            !close(s->structScale[shifted], 0.3) ||
            !close(s->structOffset[shifted], 0.03) ||
            !close(s->structScale[tail], 0.2) ||
            !close(s->structOffset[tail], 0.04)) {
          std::cerr << "structure transform is misaligned after merge\n";
          ++failures;
        }
      }
    }
  }
  std::remove(argv[1]);
  return failures ? 1 : 0;
}
