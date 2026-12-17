// USAGE
//
// Binary:
//
// ./build/bin/runJetHealth -input forest.root -output out.root -year 2024
//   # -input can be a file list, one .root per line
//   # -system auto|pp|OO|PbPb (2025 ion forests need it)
//   # -jets auto|akCs4PFJetAnalyzer/t,...  -maxevents n
//   # -filters auto|none|pprimaryVertexFilter,pclusterCompatibilityFilter,...
//   # -flavor refparton_flavorForB
//   # -centtable auto|forest|table.txt
//   # -spike 1.5 (0 = off)  -spikeunmatched 0|1
//   # -unmatchedmax 3 (0 = off)  -mismatchmax 3 (0 = off)
//   # -trigger auto|none|HLT_path (auto = MB in PbPb data, else none)
//   # -golden none|auto|file.json
//   # -jec auto|none, single steps: -l1 -l2rel -l2res -jerres -jersf
//   #   file.txt|none
//   # -leadptmin -subleadptmin -leadabseta -subleadabseta (corrected jets)
//   # -population 0|1 (jet ID / veto map / event veto sparses)
//
// Interpreted:
//
// root -l -b -q 'macros/runJetHealth.C("forest.root", "out.root", 2024)'
//   # from the repo root, no build needed. Options:
//   # JetHealthOptions o; o.system = "OO"; runJetHealth(in, out, 2025, o)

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
#include "JetCorrections.cxx"
#include "JetHealthHists.cxx"
#include "PopulationHists.cxx"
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
      "-year <2023|2024|2025>\n"
      "  [-system auto|pp|OO|PbPb] [-jets auto|tree,tree] [-maxevents n]\n"
      "  [-filters auto|none|a,b,c] [-flavor refparton_flavorForB]\n"
      "  [-centtable auto|forest|table.txt] [-spike 1.5] [-spikeunmatched "
      "0|1]\n"
      "  [-unmatchedmax 3] [-mismatchmax 3] [-trigger auto|none|HLT_path]\n"
      "  [-golden none|auto|file.json] [-jec auto|none]\n"
      "  [-l1 f] [-l2rel f] [-l2res f] [-jerres f] [-jersf f]\n"
      "  [-leadptmin x] [-subleadptmin x] [-leadabseta x] [-subleadabseta x]\n"
      "  [-population 0|1]\n";

  auto flag = [&](const char *name, const TString &fallback) {
    return TString(getFlag(argc, argv, name, fallback.Data()).c_str());
  };
  auto num = [&](const char *name, double fallback) {
    const std::string v = getFlag(argc, argv, name);
    return v.empty() ? fallback : std::stod(v);
  };
  std::string input = getFlag(argc, argv, "-input");
  std::string output = getFlag(argc, argv, "-output");
  std::string year = getFlag(argc, argv, "-year");

  if (input.empty() || output.empty() || year.empty()) {
    std::cerr << kUsage;
    return 1;
  }

  try {
    JetHealthOptions o;
    o.system = flag("-system", o.system);
    o.jets = flag("-jets", o.jets);
    o.maxEvents = std::stoll(getFlag(argc, argv, "-maxevents", "-1"));
    o.filters = flag("-filters", o.filters);
    o.flavorBranch = flag("-flavor", o.flavorBranch);
    o.centTable = flag("-centtable", o.centTable);
    o.spikeFactor = num("-spike", o.spikeFactor);
    o.spikeUnmatched = flag("-spikeunmatched", "0") == "1";
    o.unmatchedMax = num("-unmatchedmax", o.unmatchedMax);
    o.mismatchMax = num("-mismatchmax", o.mismatchMax);
    o.trigger = flag("-trigger", o.trigger);
    o.golden = flag("-golden", o.golden);
    o.jec = flag("-jec", o.jec);
    o.jecFiles.l1 = flag("-l1", "");
    o.jecFiles.l2rel = flag("-l2rel", "");
    o.jecFiles.l2res = flag("-l2res", "");
    o.jecFiles.jerRes = flag("-jerres", "");
    o.jecFiles.jerSF = flag("-jersf", "");
    o.leading.leadPtMin = num("-leadptmin", 0);
    o.leading.subleadPtMin = num("-subleadptmin", 0);
    o.leading.leadAbsEtaMax = num("-leadabseta", -1);
    o.leading.subleadAbsEtaMax = num("-subleadabseta", -1);
    o.population = flag("-population", "0") == "1";
    runJetHealth(input, output, std::stoi(year), o);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
