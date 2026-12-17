#include "ForestTrees.h"

#include "nsbsw/io/Leaves.h"

using nsbsw::io::RequireLeaf;

void EventInfo::Check(TChain *t, bool isMC, bool isIon) {
  RequireLeaf(t, "vz", "Float_t");
  if (isIon) {
    RequireLeaf(t, "hiBin", "Int_t");
    RequireLeaf(t, "hiHF", "Float_t");
  }
  RequireLeaf(t, "run", "UInt_t");
  RequireLeaf(t, "lumi", "UInt_t");
  RequireLeaf(t, "evt", "ULong64_t");
  if (isMC) {
    RequireLeaf(t, "weight", "Float_t");
    RequireLeaf(t, "pthat", "Float_t");
  }
}

EventInfo::EventInfo(TTreeReader &r, bool isMC, bool isIon)
    : vz(r, "vz"), run(r, "run"), lumi(r, "lumi"), evt(r, "evt") {
  if (isIon) {
    hiBin.emplace(r, "hiBin");
    hiHF.emplace(r, "hiHF");
  }
  if (isMC) {
    weight.emplace(r, "weight");
    pthat.emplace(r, "pthat");
  }
}

void EventFilters::Check(TChain *t, const std::vector<TString> &names) {
  for (const TString &f : names) {
    RequireLeaf(t, f, "Int_t");
  }
}

EventFilters::EventFilters(TTreeReader &r, const std::vector<TString> &names)
    : names(names) {
  for (const TString &f : names) {
    flags.push_back(std::make_unique<TTreeReaderValue<Int_t>>(r, f));
  }
}

void RecoJets::Check(TChain *t, bool isMC, const TString &flavorBranch) {
  for (const char *b : {"rawpt", "jteta", "jtphi", "jtPfCHF", "jtPfNHF",
                        "jtPfCEF", "jtPfNEF", "jtPfMUF"}) {
    RequireLeaf(t, b, "Float_t");
  }
  for (const char *b :
       {"jtPfCHM", "jtPfNHM", "jtPfCEM", "jtPfNEM", "jtPfMUM"}) {
    RequireLeaf(t, b, "Int_t");
  }
  if (isMC) {
    RequireLeaf(t, "refpt", "Float_t");
    RequireLeaf(t, flavorBranch, "Int_t");
    RequireLeaf(t, "genpt", "Float_t");
  }
}

RecoJets::RecoJets(TTreeReader &r, bool isMC, const TString &flavorBranch)
    : rawpt(r, "rawpt"), eta(r, "jteta"), phi(r, "jtphi"), CHF(r, "jtPfCHF"),
      NHF(r, "jtPfNHF"), CEF(r, "jtPfCEF"), NEF(r, "jtPfNEF"),
      MUF(r, "jtPfMUF"), CHM(r, "jtPfCHM"), NHM(r, "jtPfNHM"),
      CEM(r, "jtPfCEM"), NEM(r, "jtPfNEM"), MUM(r, "jtPfMUM") {
  if (isMC) {
    refpt.emplace(r, "refpt");
    flavor.emplace(r, flavorBranch);
    genpt.emplace(r, "genpt");
  }
}

void RecoJets::ReadJec(TChain *t, TTreeReader &r, bool forestPt,
                       bool needArea) {
  if (forestPt) {
    RequireLeaf(t, "jtpt", "Float_t");
    jtpt.emplace(r, "jtpt");
  }
  if (needArea) {
    RequireLeaf(t, "jtarea", "Float_t");
    area.emplace(r, "jtarea");
  }
}

void RecoJets::ReadPopulation(TChain *t, TTreeReader &r, bool isMC) {
  for (const char *b : {"calopt", "caloeta", "calophi"}) {
    RequireLeaf(t, b, "Float_t");
  }
  calopt.emplace(r, "calopt");
  caloeta.emplace(r, "caloeta");
  calophi.emplace(r, "calophi");
  if (isMC) {
    for (const char *b : {"geneta", "genphi"}) {
      RequireLeaf(t, b, "Float_t");
    }
    geneta.emplace(r, "geneta");
    genphi.emplace(r, "genphi");
  }
}
