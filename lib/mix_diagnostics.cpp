#include "mix_diagnostics.hpp"
#include <cmath>
#include <iomanip>
#include <locale>
#include <sstream>

void WriteMixLDDiagnostics(std::ostream& out,
                           const std::vector<MixLDDiagnostic>& rounds) {
  if (rounds.empty()) return;
  // A separate stream leaves the caller's precision/locale unchanged.
  std::ostringstream report;
  report.imbue(std::locale::classic());
  report << std::setprecision(17);
  report << "#\n# STRUCTURE LD DIAGNOSTICS (one row per attempted -x round):\n"
         << "# Linked: same chromosome, map distance >5 cM; unlinked: different chromosomes.\n"
         << "# Pair counts are evaluated pairs, not independent observations.\n"
         << "# Pair means count individuals observed at both loci, including zero for empty pairs.\n"
         << "# Effective individuals is the pooled sample size used by the structure calculation.\n"
         << "# All sample sizes are in individuals; phased haplotype counts are divided by two.\n"
         << "# NA means undefined/non-finite. Prerequisite=passed does not imply fit convergence.\n"
         << "# These diagnostics do not establish a biological cause or validate an Ne trajectory.\n"
         << "# round\tselected_snps\tsampled_individuals\tlinked_pairs\tunlinked_pairs"
         << "\tlinked_d2\tunlinked_d2\tcorrected_unlinked_d2\teffective_individuals"
         << "\tlinked_pair_mean_individuals\tunlinked_pair_mean_individuals\tprerequisite\n";
  auto number = [&](double value) {
    if (std::isfinite(value)) report << value;
    else report << "NA";
    report << '\t';
  };
  for (size_t i = 0; i < rounds.size(); ++i) {
    const auto& d = rounds[i];
    report << "# " << i + 1 << '\t' << d.selectedSnps << '\t';
    number(d.sampledIndividuals);
    report << d.pairs[1] << '\t' << d.pairs[0] << '\t';
    number(d.observedD2[1]);
    number(d.observedD2[0]);
    number(d.correctedUnlinkedD2);
    number(d.effectiveIndividuals);
    number(d.pairMeanIndividuals[1]);
    number(d.pairMeanIndividuals[0]);
    report << d.prerequisite << '\n';
  }
  out << report.str();
}
