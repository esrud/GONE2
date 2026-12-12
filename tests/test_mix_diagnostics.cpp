// Exercise the actual structure LD calculation with analytically known data.
#include "../lib/sample.hpp"
#include <cmath>
#include <memory>
#include <sstream>
#include <stdexcept>

static void require(bool ok, const char* message) {
  if (!ok) throw std::runtime_error(message);
}

int main() {
  for (int mode : {0, 2}) for (int threads : {1, 2}) {
    auto pop = std::unique_ptr<PopulationInfo>(new PopulationInfo());
    auto sample = std::unique_ptr<SampleInfo>(new SampleInfo());
    auto mix = std::unique_ptr<PopulationInfoMix>(new PopulationInfoMix());
    AppParams params;
    SetDefaultParameters(&params);
    params.numThreads = threads;
    params.haplotype = mode;
    params.quiet = true;
    params.mixRoundProbe = true;
    pop->haplotype = sample->haplotype = mode;
    pop->numIndi = sample->sampleSizeIndi = 8;
    pop->numLoci = sample->numLoci = sample->numSegLoci = 6;
    pop->numCromo = 2;
    for (int i = 0; i < 8; ++i) sample->shuffledIndi[i] = i;
    for (int j = 0; j < 6; ++j) {
      sample->shuffledLoci[j] = j;
      sample->segrega[j] = true;
      pop->cromo[j] = j / 3 + 1;
      pop->posiCM[j] = j % 3 == 0 ? 0 : (j % 3 == 1 ? 25 : 30);
      for (int i = 0; i < 8; ++i) pop->indi[i][j] = i < 4 ? 0 : 2;
    }
    // Identical balanced homozygous markers: composite d²=4 (diploid),
    // haplotypic d²=1 (phased).
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    auto d = params.mixLDDiagnostics.back();
    require(!params.mixConverged, "equal LD must fail");
    require(d.prerequisite == "linked_ld_not_greater", "wrong gate");
    require(d.pairs[0] == 9 && d.pairs[1] == 4, "wrong pair counts");
    const double expectedD2 = mode == 0 ? 4 : 1;
    require(d.observedD2[0] == expectedD2 && d.observedD2[1] == expectedD2,
            "wrong observed LD");
    const double n = mode == 2 ? 4 : 8;
    require(d.sampledIndividuals == n && d.effectiveIndividuals == n,
            "wrong sample units");
    require(d.pairMeanIndividuals[0] == n && d.pairMeanIndividuals[1] == n,
            "wrong complete-pair means");

    // One missing diploid (two rows in phased mode), at every locus.
    for (int j = 0; j < 6; ++j) {
      pop->indi[0][j] = 9;
      if (mode == 2) pop->indi[1][j] = 9;
    }
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    d = params.mixLDDiagnostics.back();
    require(d.effectiveIndividuals == n - 1, "missingness not reflected");
    require(d.pairMeanIndividuals[0] == n - 1 &&
            d.pairMeanIndividuals[1] == n - 1, "wrong pair missingness");
    require(params.mixLDDiagnostics.size() == 2, "rounds overwritten");

    // Retain only one locus per chromosome: no qualifying linked pairs.
    for (int j = 0; j < 6; ++j) sample->segrega[j] = j == 0 || j == 3;
    sample->numSegLoci = 2;
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    d = params.mixLDDiagnostics.back();
    require(d.prerequisite == "no_linked_pairs", "missing linked pairs not identified");
    require(d.pairs[0] == 1 && d.pairs[1] == 0, "wrong sparse counts");
    require(std::isnan(d.pairMeanIndividuals[1]), "undefined mean must be NA");

    // Orthogonal chromosomes: within-chromosome LD is strong, between-
    // chromosome LD is exactly zero and its sampling correction is negative.
    sample->numSegLoci = 6;
    for (int j = 0; j < 6; ++j) {
      sample->segrega[j] = true;
      for (int i = 0; i < 8; ++i)
        pop->indi[i][j] = j < 3 ? (i < 4 ? 0 : 2) : ((i / 2) % 2 ? 2 : 0);
    }
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    d = params.mixLDDiagnostics.back();
    require(d.prerequisite == "nonpositive_corrected_unlinked_ld", "wrong noise-floor gate");
    require(d.observedD2[0] == 0 && d.correctedUnlinkedD2 < 0, "wrong correction");

    // No individual observed on both chromosomes: zero information is
    // reported as undefined LD, not as an observed zero LD estimate.
    for (int j = 0; j < 6; ++j) for (int i = 0; i < 8; ++i) {
      const bool missing = j < 3 ? i >= 4 : i < 4;
      pop->indi[i][j] = missing ? 9 : ((i / 2) % 2 ? 2 : 0);
    }
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    d = params.mixLDDiagnostics.back();
    require(d.prerequisite == "nonfinite_ld", "undefined LD not identified");
    require(d.pairs[0] == 9 && d.pairMeanIndividuals[0] == 0,
            "empty pairs must retain zero observations");
    require(!std::isfinite(d.observedD2[0]), "undefined LD reported as finite");

    // One chromosome has no possible between-chromosome pair.
    for (int j = 0; j < 6; ++j) {
      sample->segrega[j] = true;
      pop->cromo[j] = 1;
      pop->posiCM[j] = j * 10;
    }
    pop->numCromo = 1;
    sample->numSegLoci = 6;
    CalculateD2ParallelFst(mix.get(), pop.get(), sample.get(), &params);
    require(params.mixLDDiagnostics.back().prerequisite == "no_unlinked_pairs",
            "missing unlinked pairs not identified");
    require(params.mixFatal, "existing fatal behavior changed");

    std::ostringstream report;
    WriteMixLDDiagnostics(report, params.mixLDDiagnostics);
    require(report.str().find("NA") != std::string::npos, "missing NA output");
    require(report.str().find("# 6\t6\t") != std::string::npos, "missing round row");
    SetDefaultParameters(&params);
    require(params.mixLDDiagnostics.empty(), "diagnostics survive reset");
  }
  std::cout << "Structure diagnostic calculations passed.\n";
}
