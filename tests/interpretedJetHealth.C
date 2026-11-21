// runJetHealth through the interpreter, no build: ctest runs
// root -l -b -q tests/interpretedJetHealth.C from the repo root

#include "../macros/runJetHealth.C"

#include "ToyForest.h"

#include "TFile.h"
#include "THnSparse.h"
#include "TSystem.h"

#include <cstdio>
#include <iostream>

void interpretedJetHealth() {
  const char *input = "test_interp_forest.root";
  const char *output = "test_interp_output.root";
  MakeToyForest(input);
  runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
               "pprimaryVertexFilter,pclusterCompatibilityFilter,"
               "pphfCoincFilter2Th4",
               "refparton_flavorForB", "forest");
  bool ok = false;
  {
    TFile fo(output, "read");
    auto *kin = (THnSparse *)fo.Get("hs_kin");
    auto *pf = (THnSparse *)fo.Get("hs_pfFrac");
    auto *resp = (THnSparse *)fo.Get("hs_response");
    // same as TestJetHealth: 2 jets, 5 PF types each, 1 matched
    ok = kin && pf && resp && kin->GetEntries() == 2 &&
         pf->GetEntries() == 10 && resp->GetEntries() == 1;
  }
  std::remove(input);
  std::remove(output);
  if (!ok) {
    std::cerr << "interpretedJetHealth: unexpected output\n";
    gSystem->Exit(1);
  }
}
