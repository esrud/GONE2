// Issue #29: a second LD calculation must match a fresh calculation.
#include "../lib/sample.hpp"
#include <memory>

static void prepare(PopulationInfo* pop, SampleInfo* sample,
                    const std::vector<int>& loci) {
  sample->haplotype = 0;
  sample->sampleSizeIndi = 8;
  sample->numLoci = 3;
  sample->numSegLoci = 0;
  pop->avgNumIndiAnalyzed = 0;
  for (int i = 0; i < 6; ++i) sample->shuffledLoci[i] = loci[i];
  for (int i = 0; i < 8; ++i) sample->shuffledIndi[i] = i;
  CalculateFrequencies(pop, sample);
  CalculateF(sample, pop);
  CalculateHeterozigosity(pop, sample);
}

int main() {
  int failures = 0;
  for (int threads : {1, 2}) {
    auto pop = std::unique_ptr<PopulationInfo>(new PopulationInfo());
    auto reused = std::unique_ptr<SampleInfo>(new SampleInfo());
    auto fresh = std::unique_ptr<SampleInfo>(new SampleInfo());
    pop->numIndi = 8;
    pop->numLoci = 6;
    pop->numCromo = 1;
    const double cm[] = {0, 0.2, 1, 25, 30, 31};
    const int genotype[] = {0, 0, 1, 1, 1, 1, 2, 2};
    for (int j = 0; j < 6; ++j) {
      pop->cromo[j] = 1;
      pop->posiCM[j] = cm[j];
      for (int i = 0; i < 8; ++i) pop->indi[i][j] = genotype[i];
    }
    AppParams params;
    SetDefaultParameters(&params);
    params.numThreads = threads;
    params.quiet = true;
    prepare(pop.get(), reused.get(), {0, 1, 2, 3, 4, 5});
    CalculateD2Parallel(pop.get(), reused.get(), &params);
    const int previousMax = reused->binMax;
    // Stand in for the structure stage between two resampling rounds.
    reused->structuredMix = true;
    reused->mixAnchorD2pob = 0.1;
    reused->mixAnchorD2obs = 0.2;
    std::fill_n(reused->structScale, MAXBINS, 0.5);
    std::fill_n(reused->structOffset, MAXBINS, 0.01);
    std::fill_n(reused->mixBinD2pob, MAXBINS, 0.02);
    prepare(pop.get(), reused.get(), {3, 4, 5, 0, 1, 2});
    CalculateD2Parallel(pop.get(), reused.get(), &params);
    prepare(pop.get(), fresh.get(), {3, 4, 5, 0, 1, 2});
    CalculateD2Parallel(pop.get(), fresh.get(), &params);
    if (previousMax <= fresh->binMax) return 2; // fixture must lose a tail bin
    if (reused->binMax != fresh->binMax || reused->binExtra != fresh->binExtra ||
        reused->numSNPs != fresh->numSNPs || reused->structuredMix ||
        reused->mixAnchorD2pob != 0.0 || reused->mixAnchorD2obs != 0.0) {
      std::cerr << "threads=" << threads << " stale bounds/count: reused binMax="
                << reused->binMax << " fresh=" << fresh->binMax << '\n';
      ++failures;
    }
    for (int b = 0; b < MAXBINS; ++b) {
      if (reused->nxc[b] != fresh->nxc[b] ||
          std::abs(reused->xc[b] - fresh->xc[b]) > 1e-14 ||
          std::abs(reused->d2[b] - fresh->d2[b]) > 1e-14 ||
          reused->structScale[b] != 1.0 || reused->structOffset[b] != 0.0 ||
          reused->mixBinD2pob[b] != 0.0) {
        std::cerr << "threads=" << threads << " stale LD bin=" << b << '\n';
        ++failures;
      }
    }
  }
  return failures ? 1 : 0;
}
