#pragma once

#include <limits>
#include <ostream>
#include <string>
#include <vector>

// One structure-search round. Sample sizes are in individuals (paired
// haplotype rows are divided by two in phased diploid mode).
struct MixLDDiagnostic {
  int selectedSnps = 0;
  double sampledIndividuals = 0;
  long int pairs[2] = {0, 0}; // between chromosomes, within chromosome >5 cM
  double observedD2[2] = {0, 0};
  double pairMeanIndividuals[2] = {0, 0};
  double effectiveIndividuals = 0;
  double correctedUnlinkedD2 = 0;
  std::string prerequisite;
};

void WriteMixLDDiagnostics(std::ostream& out,
                           const std::vector<MixLDDiagnostic>& rounds);
