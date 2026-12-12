// Issue #30: a terminal occupied distance class must contribute to the fit.
#include "../lib/sample.hpp"

int main() {
  double mapdist[MAXDIST] = {};
  if (NormalizeMapDistances(mapdist) != -1) return 1;
  mapdist[600] = 100;
  mapdist[20000] = 50;
  mapdist[30000] = 1;
  if (NormalizeMapDistances(mapdist) != 30000 ||
      std::abs(mapdist[30000] - 1.0 / 151.0) > 1e-14 ||
      std::abs(mapdist[600] + mapdist[20000] + mapdist[30000] - 1.0) > 1e-14) {
    std::cerr << "Sparse terminal class excluded from normalization\n";
    return 1;
  }
  std::fill_n(mapdist, MAXDIST, 0.0);
  mapdist[600] = 1.0; // one class at 6 cM, above the linked-pair cutoff
  int ps = 2;
  double kk2 = 4, kk4 = 16, linked = 0.02, unlinked = 0.01;
  double residual, bestNe, bestM, dw, db, cross, predU, predL;
  double m, Dw, Db, Cross, Ne;
  Mix05ylink(&ps, &kk2, &kk4, &linked, &unlinked, &residual,
             &bestNe, &bestM, &dw, &db, &cross, &predU, &predL,
             0.06, 100, 0, 0.1, &m, &Dw, &Db, &Cross, mapdist, &Ne, 0.001);
  if (!std::isfinite(residual) || residual == 99999999 ||
      !std::isfinite(bestNe) || bestNe <= 0) {
    std::cerr << "No finite fit for a single occupied terminal class\n";
    return 1;
  }
  return 0;
}
