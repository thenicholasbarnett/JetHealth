#ifndef RUNJETHEALTH_H
#define RUNJETHEALTH_H

#include "TString.h"
#include "Rtypes.h"

#include "JetCorrections.h"
#include "PopulationHists.h"

#include "nsbsw/hin/Forest.h"

struct JetHealthOptions {
  // pp, OO, PbPb (= ion), or auto: pp if there is no hiBin or no Cs jets,
  // else PbPb for 2023 and 2024. 2025 ion forests need it spelled out.
  // pp: AK4CHS jet ID, no centrality (the hiBin axes are filled with 0, the
  // centrality hists aren't written)
  TString system = "auto";
  // jet trees, comma separated, one output directory each. auto: pp
  // ak4PFJetAnalyzer/t, PbPb akCs4PFJetAnalyzer/t, OO whichever of the two
  // the forest has
  TString jets = "auto";
  Long64_t maxEvents = -1;
  // comma separated skimanalysis branches, ANDed, "none" = off. auto: pp and
  // OO pprimaryVertexFilter, PbPb
  // pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4
  TString filters = "auto";
  TString flavorBranch = nsbsw::hin::kFlavorBranch;
  // HFtowers table file to recompute the centrality bin from hiHF, "forest" =
  // the forest's hiBin, "auto" = data/centrality/<GT>.txt for 2023 / 2024
  // PbPb (MC: the year's prompt GT, data: 170X_dataRun3_v3), the OO data
  // table (on hiHF_pf) for OO, else the forest's hiBin
  TString centTable = "auto";
  // MC pthat spike cut factor (DiJetJERC), <= 0 = off; spikeUnmatched also
  // drops an unmatched leading jet > factor x pthat
  Double_t spikeFactor = 1.5;
  bool spikeUnmatched = false;
  // MC: drop unmatched jets with pT > unmatchedMax x pthat and matched jets
  // with pT > mismatchMax x refpt, <= 0 = off
  Double_t unmatchedMax = 3.0;
  Double_t mismatchMax = 3.0;
  // hltanalysis path, required == 1, any _vN if no version given. auto =
  // HLT_HIMinimumBiasHF1ANDZDC1nOR in PbPb data, none in MC, pp and OO (set
  // it per PD, e.g. HLT_AK4PFJet80 / HLT_PPRefZeroBias); "none" = off
  TString trigger = "auto";
  // certification JSON (data): a file, "auto" = the dataset's in data/json/
  // (2024 ppRef), "none" = off
  TString golden = "none";

  // correction files: "auto" = the dataset's from data/jec/, "none" = raw and
  // forest pT only; files in jecFiles replace the default step by step
  TString jec = "auto";
  JecFiles jecFiles;
  // on the two leading corrected jets, for every output. leadPtMin is also
  // the trigger plateau cut
  LeadingJetCuts leading;
  // also write the jet ID / veto map / event veto sparses (big)
  bool population = false;
};

// input: one forest .root or a file list. MC is detected from refpt in the
// jet tree; MC adds pthat and the response sparses.
// year: 2023, 2024 or 2025, picks the jet veto map and corrections.
// Output: one directory per jet collection (ak4PF, akCs4PF, ...)
void runJetHealth(TString input, TString output, Int_t year,
                  const JetHealthOptions &opt = JetHealthOptions());

#endif
