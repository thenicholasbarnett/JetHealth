#ifndef FORESTTREES_H
#define FORESTTREES_H

#include "TChain.h"
#include "TLeaf.h"
#include "TString.h"
#include "TTreeReader.h"
#include "TTreeReaderArray.h"
#include "TTreeReaderValue.h"
#include "Rtypes.h"

#include <memory>
#include <optional>
#include <vector>

// "a.root" or a text file with one .root per line ('#' comments ok)
std::vector<TString> ReadInputFiles(const TString &input);

// one TChain over every input file, throws if the tree is missing
std::unique_ptr<TChain> OpenChain(const TString &treePath,
                                  const std::vector<TString> &files);

// TTreeReader binds lazily and only complains on first read, so check the
// branch and its type up front
void RequireLeaf(TChain *t, const TString &name, const char *type);
bool HasLeaf(TChain *t, const TString &name);

// hiEvtAnalyzer/HiTree
struct EventInfo {
  TTreeReaderValue<Float_t> vz;
  TTreeReaderValue<Int_t> hiBin;
  // HF tower Et sum, what hiBin is made from
  TTreeReaderValue<Float_t> hiHF;
  TTreeReaderValue<UInt_t> run, lumi;
  TTreeReaderValue<ULong64_t> evt;
  // MC
  std::optional<TTreeReaderValue<Float_t>> weight;
  std::optional<TTreeReaderValue<Float_t>> pthat;

  static void Check(TChain *t, bool isMC);
  EventInfo(TTreeReader &r, bool isMC);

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

  static void Check(TChain *t, bool isMC, const TString &flavorBranch);
  RecoJets(TTreeReader &r, bool isMC, const TString &flavorBranch);

  Int_t n() const { return (Int_t)rawpt.GetSize(); }
};

#endif
