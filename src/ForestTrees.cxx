#include "ForestTrees.h"

#include <fstream>
#include <stdexcept>
#include <string>

std::vector<TString> ReadInputFiles(const TString &input) {
  if (input.EndsWith(".root")) {
    return {input};
  }
  std::ifstream in(input.Data());
  if (!in) {
    throw std::runtime_error(
        Form("ERROR: cannot open file list %s", input.Data()));
  }
  std::vector<TString> files;
  std::string line;
  while (std::getline(in, line)) {
    TString f(line.c_str());
    f = f.Strip(TString::kBoth);
    if (f.IsNull() || f.BeginsWith("#")) {
      continue;
    }
    files.push_back(f);
  }
  if (files.empty()) {
    throw std::runtime_error(Form("ERROR: no files in %s", input.Data()));
  }
  return files;
}

std::unique_ptr<TChain> OpenChain(const TString &treePath,
                                  const std::vector<TString> &files) {
  auto chain = std::make_unique<TChain>(treePath);
  for (const TString &f : files) {
    chain->Add(f);
  }
  if (chain->LoadTree(0) < 0) {
    throw std::runtime_error(Form("ERROR: TTree '%s' not found in %s",
                                  treePath.Data(), files.front().Data()));
  }
  return chain;
}

bool HasLeaf(TChain *t, const TString &name) {
  return t->GetLeaf(name) != nullptr;
}

void RequireLeaf(TChain *t, const TString &name, const char *type) {
  TLeaf *l = t->GetLeaf(name);
  if (!l) {
    throw std::runtime_error(Form("ERROR: branch '%s' not found in TTree '%s'",
                                  name.Data(), t->GetName()));
  }
  if (TString(l->GetTypeName()) != type) {
    throw std::runtime_error(
        Form("ERROR: branch '%s' in TTree '%s' is %s, expected %s", name.Data(),
             t->GetName(), l->GetTypeName(), type));
  }
}

void EventInfo::Check(TChain *t, bool isMC) {
  RequireLeaf(t, "vz", "Float_t");
  RequireLeaf(t, "hiBin", "Int_t");
  RequireLeaf(t, "hiHF", "Float_t");
  RequireLeaf(t, "run", "UInt_t");
  RequireLeaf(t, "lumi", "UInt_t");
  RequireLeaf(t, "evt", "ULong64_t");
  if (isMC) {
    RequireLeaf(t, "weight", "Float_t");
    RequireLeaf(t, "pthat", "Float_t");
  }
}

EventInfo::EventInfo(TTreeReader &r, bool isMC)
    : vz(r, "vz"), hiBin(r, "hiBin"), hiHF(r, "hiHF"), run(r, "run"),
      lumi(r, "lumi"), evt(r, "evt") {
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
