#ifndef RUNJETHEALTH_H
#define RUNJETHEALTH_H

#include "TString.h"
#include "Rtypes.h"

#include "nsbsw/hin/Forest.h"

// input: one forest .root or a file list. MC is detected from refpt in the
// jet tree; MC adds pthat and the response sparse.
// year: 2023 or 2024, picks the jet veto map
// filters: comma-separated skimanalysis branches, ANDed
// centTable: HFtowers table file to recompute the centrality bin from hiHF,
//   "forest" = the forest's hiBin, "auto" = data/centrality/<GT>.txt if it's
//   there (MC: the year's prompt GT, data: 170X_dataRun3_v3), else the
//   forest's hiBin
// spikeFactor: MC pthat spike cut factor (DiJetJERC), <= 0 = off;
//   spikeUnmatched also drops an unmatched leading jet > factor x pthat
// unmatchedMax: MC, drop unmatched jets with raw pT > this x pthat, <= 0 off
// mismatchMax: MC, drop matched jets with raw pT > this x refpt, <= 0 off
// trigger: hltanalysis path, required == 1, any _vN if no version given;
//   "auto" = HLT_HIMinimumBiasHF1ANDZDC1nOR in data, none in MC; "none" = off
void runJetHealth(
    TString input, TString output, Int_t year,
    TString jetTree = nsbsw::hin::tree::kJetsPbPb, Long64_t maxEvents = -1,
    TString filters =
        "pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4",
    TString flavorBranch = nsbsw::hin::kFlavorBranch,
    TString centTable = "auto", Double_t spikeFactor = 1.5,
    bool spikeUnmatched = false, Double_t unmatchedMax = 3.0,
    Double_t mismatchMax = 3.0, TString trigger = "auto");

#endif
