#ifndef RUNJETHEALTH_H
#define RUNJETHEALTH_H

#include "TString.h"
#include "Rtypes.h"

// input: one forest .root or a file list. MC is detected from refpt in the
// jet tree; MC adds pthat and the response sparse.
// year: 2023 or 2024, picks the jet veto map
// filters: comma-separated skimanalysis branches, ANDed
void runJetHealth(
    TString input, TString output, Int_t year,
    TString jetTree = "akCs4PFJetAnalyzer/t", Long64_t maxEvents = -1,
    TString filters =
        "pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4",
    TString flavorBranch = "refparton_flavorForB");

#endif
