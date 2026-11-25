// USAGE
//
// Binary:
//
// ./build/bin/runJetHealth -input forest.root -output out.root -year 2024
//   # -input can be a file list, one .root per line
//   # -jets akCs4PFJetAnalyzer/t  -maxevents n
//   # -filters pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4
//   # -flavor refparton_flavorForB
//   # -centtable auto|forest|table.txt
//   # -spike 1.5 (0 = off)  -spikeunmatched 0|1
//   # -unmatchedmax 3 (0 = off)  -mismatchmax 3 (0 = off)
//   # -trigger auto|none|HLT_path (auto = MB in data, none in MC)
//
// Interpreted:
//
// root -l -b -q 'macros/runJetHealth.C("forest.root", "out.root", 2024)'
//   # from the repo root, no build needed

#ifdef __CLING__
// interpreted: no build needed, list every src/ file this macro uses
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
R__ADD_INCLUDE_PATH(src)
// clang-format on
// repo root, run from there
#define ANALYSIS_DIR "."
#include "Centrality.cxx"
#include "ForestTrees.cxx"
#include "JetHealthHists.cxx"
#include "RunJetHealth.cxx"
#endif

#include "RunJetHealth.h"

#ifndef __CLING__
#include <cstdlib>
#include <exception>
#include <iostream>
#include <string>

namespace {
std::string getFlag(int argc, char *argv[], const std::string &flag,
                    const std::string &fallback = "") {
  for (int i = 1; i < argc - 1; ++i) {
    if (flag == argv[i]) {
      return argv[i + 1];
    }
  }
  return fallback;
}
} // namespace

int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: runJetHealth -input <forest.root|list.txt> -output out.root "
      "-year <2023|2024>\n"
      "  [-jets akCs4PFJetAnalyzer/t] [-maxevents n]\n"
      "  [-filters a,b,c] [-flavor refparton_flavorForB]\n"
      "  [-centtable auto|forest|table.txt] [-spike 1.5] [-spikeunmatched "
      "0|1]\n"
      "  [-unmatchedmax 3] [-mismatchmax 3] [-trigger auto|none|HLT_path]\n";

  std::string input = getFlag(argc, argv, "-input");
  std::string output = getFlag(argc, argv, "-output");
  std::string year = getFlag(argc, argv, "-year");
  std::string jets = getFlag(argc, argv, "-jets", "akCs4PFJetAnalyzer/t");
  long long maxEvents = std::stoll(getFlag(argc, argv, "-maxevents", "-1"));
  std::string filters = getFlag(
      argc, argv, "-filters",
      "pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4");
  std::string flavor = getFlag(argc, argv, "-flavor", "refparton_flavorForB");
  std::string centTable = getFlag(argc, argv, "-centtable", "auto");
  double spike = std::stod(getFlag(argc, argv, "-spike", "1.5"));
  bool spikeUnmatched = getFlag(argc, argv, "-spikeunmatched", "0") == "1";
  double unmatchedMax = std::stod(getFlag(argc, argv, "-unmatchedmax", "3"));
  double mismatchMax = std::stod(getFlag(argc, argv, "-mismatchmax", "3"));
  std::string trigger = getFlag(argc, argv, "-trigger", "auto");

  if (input.empty() || output.empty() || year.empty()) {
    std::cerr << kUsage;
    return 1;
  }

  try {
    runJetHealth(input, output, std::stoi(year), jets, (Long64_t)maxEvents,
                 filters, flavor, centTable, spike, spikeUnmatched,
                 unmatchedMax, mismatchMax, trigger);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
