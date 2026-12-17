#ifndef FORESTTREES_H
#define FORESTTREES_H

#include "TChain.h"
#include "TString.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"
#include "Rtypes.h"

#include <memory>
#include <optional>
#include <vector>

// hiEvtAnalyzer/HiTree
struct EventInfo {
  TTreeReaderValue<Float_t> vz;
  // ion only (ppRef forests have no centrality block)
  std::optional<TTreeReaderValue<Int_t>> hiBin;
  // HF tower Et sum, what hiBin is made from
  std::optional<TTreeReaderValue<Float_t>> hiHF;
  TTreeReaderValue<UInt_t> run, lumi;
  TTreeReaderValue<ULong64_t> evt;
  // MC
  std::optional<TTreeReaderValue<Float_t>> weight;
  std::optional<TTreeReaderValue<Float_t>> pthat;

  static void Check(TChain *t, bool isMC, bool isIon);
  EventInfo(TTreeReader &r, bool isMC, bool isIon);

  Double_t Weight() { return weight ? (Double_t)(**weight) : 1.0; }
};

// skimanalysis/HltTree, ANDed
struct EventFilters {
  std::vector<TString> names;
  std::vector<std::unique_ptr<TTreeReaderValue<Int_t>>> flags;

  static void Check(TChain *t, const std::vector<TString> &names);
  EventFilters(TTreeReader &r, const std::vector<TString> &names);
};

// one *JetAnalyzer/t
struct RecoJets {
  TTreeReaderArray<Float_t> rawpt, eta, phi;
  // PF fractions
  TTreeReaderArray<Float_t> CHF, NHF, CEF, NEF, MUF;
  // PF multiplicities
  TTreeReaderArray<Int_t> CHM, NHM, CEM, NEM, MUM;
  // MC, indexed like the reco jets, refpt < 0 if unmatched
  std::optional<TTreeReaderArray<Float_t>> refpt;
  std::optional<TTreeReaderArray<Int_t>> flavor;
  // MC gen jets, own count
  std::optional<TTreeReaderArray<Float_t>> genpt;
  // only with ReadJec / ReadPopulation
  std::optional<TTreeReaderArray<Float_t>> jtpt, area;
  std::optional<TTreeReaderArray<Float_t>> geneta, genphi;
  std::optional<TTreeReaderArray<Float_t>> calopt, caloeta, calophi;

  static void Check(TChain *t, bool isMC, const TString &flavorBranch);
  RecoJets(TTreeReader &r, bool isMC, const TString &flavorBranch);
  // forest jtpt and the jet area (L1), before the first entry
  void ReadJec(TChain *t, TTreeReader &r, bool forestPt, bool needArea);
  // calo jets, gen positions (MC), before the first entry
  void ReadPopulation(TChain *t, TTreeReader &r, bool isMC);

  Int_t n() const { return (Int_t)rawpt.GetSize(); }
};

#endif
