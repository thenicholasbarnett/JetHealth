#include "RunJetHealth.h"

#include "TFile.h"
#include "TMath.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TSystem.h"
#include "TTree.h"

#include "Binning.h"
#include "Centrality.h"
#include "ForestTrees.h"
#include "JetCorrections.h"
#include "JetHealthHists.h"
#include "JetSelector.h"
#include "PopulationHists.h"

#include "nsbsw/hin/Forest.h"
#include "nsbsw/io/Chain.h"
#include "nsbsw/io/Leaves.h"

using namespace nsbsw;

#include <algorithm>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <utility>

namespace {

constexpr Float_t vzMax = 15.0;
constexpr Float_t absEtaMax = 5.2;
const char *kMinBiasTrigger = "HLT_HIMinimumBiasHF1ANDZDC1nOR";
const char *kJetTreeCs = "akCs4PFJetAnalyzer/t";
const char *kJetTreePP = "ak4PFJetAnalyzer/t";
const char *kFiltersIon =
    "pprimaryVertexFilter,pclusterCompatibilityFilter,pphfCoincFilter2Th4";
const char *kFiltersPP = "pprimaryVertexFilter";

void ReadEntry(TTreeReader &r, Long64_t i) {
  if (r.SetEntry(i) != TTreeReader::kEntryValid) {
    throw std::runtime_error(
        Form("ERROR: could not read entry %lld of TTree '%s'", i,
             r.GetTree()->GetName()));
  }
}

// "none" = empty
std::vector<TString> SplitComma(const TString &s) {
  std::vector<TString> out;
  if (s == "none") {
    return out;
  }
  TObjArray *tok = s.Tokenize(",");
  for (Int_t i = 0; i < tok->GetEntries(); i++) {
    out.push_back(
        ((TObjString *)tok->At(i))->GetString().Strip(TString::kBoth));
  }
  delete tok;
  return out;
}

// GlobalTag from HiForestInfo, so the output says which JECs/centrality made it
TString ReadGlobalTag(const std::vector<TString> &files) {
  std::unique_ptr<TFile> f(TFile::Open(files.front()));
  if (!f || f->IsZombie()) {
    return "";
  }
  TTree *t = (TTree *)f->Get("HiForestInfo/HiForest");
  if (!t || !t->GetBranch("GlobalTag")) {
    return "";
  }
  char gt[1024] = {0};
  t->SetBranchAddress("GlobalTag", gt);
  t->GetEntry(0);
  t->ResetBranchAddresses();
  return gt;
}

// HIN-Jets veto map per period
TString VetoMapFile(Int_t year) {
  if (year == 2023) {
    return "jetvetomaps_Summer23BPixPrompt23_RunD_V1.json";
  }
  if (year == 2024) {
    return "jetvetomaps_Summer24Prompt24_RunBCDEFGHI_V1.json";
  }
  if (year == 2025) {
    return "jetvetomaps_Summer24Prompt25_RunCDEFG_V1.json";
  }
  throw std::invalid_argument(Form(
      "ERROR: no veto map for year %d, expected 2023, 2024 or 2025", year));
}

// HLT path in the HLT tree: exact name, or name_vN for any N
TString ResolveTrigger(TChain *t, const TString &name) {
  if (io::HasLeaf(t, name)) {
    return name;
  }
  std::vector<TString> found;
  for (TObject *b : *t->GetListOfBranches()) {
    TString n = b->GetName();
    if (n.BeginsWith(name + "_v") &&
        TString(n(name.Length() + 2, n.Length())).IsDigit()) {
      found.push_back(n);
    }
  }
  if (found.size() != 1) {
    throw std::runtime_error(Form("ERROR: %zu HLT branches match %s_vN in %s",
                                  found.size(), name.Data(), t->GetName()));
  }
  return found.front();
}

// OO: the OO data table, on hiHF_pf (the forests' hiBin isn't OO centrality).
// PbPb, HFtowers: MC from the year's prompt GT, data from the offline GT
// (Run3v1302x04, both years; the 2024 prompt GT has a 2015 express table)
TString DefaultCentTable(const TString &system, Int_t year, bool isMC) {
  if (system == "OO") {
    return TString(ANALYSIS_DIR) + "/data/centrality/OO2025_data_hiHF_pf.txt";
  }
  const char *gt = "170X_dataRun3_v3";
  if (isMC) {
    gt = year == 2023 ? "132X_mcRun3_2023_realistic_HI_v10"
                      : "141X_mcRun3_2024_realistic_HI_v11";
  }
  return Form("%s/data/centrality/%s.txt", ANALYSIS_DIR, gt);
}

// pp, OO or PbPb
TString ResolveSystem(const TString &system, bool hasHiBin,
                      const TString &file, Int_t year) {
  if (system == "ion") {
    return "PbPb";
  }
  if (system == "pp" || system == "OO" || system == "PbPb") {
    return system;
  }
  if (system != "auto") {
    throw std::invalid_argument(Form(
        "ERROR: system must be pp, OO, PbPb or auto, got %s", system.Data()));
  }
  // some ppRef forests have the centrality block too, but no Cs jets
  std::unique_ptr<TFile> f(TFile::Open(file));
  if (!hasHiBin || !f || !f->Get(kJetTreeCs)) {
    return "pp";
  }
  if (year == 2023 || year == 2024) {
    return "PbPb";
  }
  throw std::invalid_argument(
      Form("ERROR: %d ion forests can be OO or PbPb, give -system", year));
}

// Cs jets in PbPb, no Cs in pp, whichever the forest has in OO
std::vector<TString> DefaultJetTrees(const TString &system,
                                     const TString &file) {
  if (system == "pp") {
    return {kJetTreePP};
  }
  if (system == "PbPb") {
    return {kJetTreeCs};
  }
  std::unique_ptr<TFile> f(TFile::Open(file));
  if (!f || f->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", file.Data()));
  }
  std::vector<TString> out;
  for (const char *t : {kJetTreePP, kJetTreeCs}) {
    if (f->Get(t)) {
      out.push_back(t);
    }
  }
  if (out.empty()) {
    throw std::runtime_error(
        Form("ERROR: no %s or %s in %s", kJetTreePP, kJetTreeCs, file.Data()));
  }
  return out;
}

// certification JSON, {"run": [[first lumi, last lumi], ...]}
class GoldenJson {
public:
  explicit GoldenJson(const TString &path) {
    std::ifstream in(path.Data());
    if (!in) {
      throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
    }
    const std::string text((std::istreambuf_iterator<char>(in)),
                           std::istreambuf_iterator<char>());
    const JetSelectorJSON::Value v = JetSelectorJSON::Parser(text).Parse();
    for (size_t r = 0; r < v.keys.size(); r++) {
      for (const auto &lumis : v.values[r].array) {
        runs_[(UInt_t)std::stoul(v.keys[r])].push_back(
            {(UInt_t)lumis.array.at(0).number,
             (UInt_t)lumis.array.at(1).number});
      }
    }
  }

  bool Good(UInt_t run, UInt_t lumi) const {
    const auto it = runs_.find(run);
    if (it == runs_.end()) {
      return false;
    }
    for (const auto &l : it->second) {
      if (lumi >= l.first && lumi <= l.second) {
        return true;
      }
    }
    return false;
  }

private:
  std::map<UInt_t, std::vector<std::pair<UInt_t, UInt_t>>> runs_;
};

void CopyJets(JetList &out, TTreeReaderArray<Float_t> &pt,
              TTreeReaderArray<Float_t> &eta, TTreeReaderArray<Float_t> &phi) {
  for (size_t j = 0; j < pt.GetSize(); j++) {
    out.pt.push_back(pt[j]);
    out.eta.push_back(eta[j]);
    out.phi.push_back(phi[j]);
  }
}

// one jet collection into dir. system, filters resolved
void RunCollection(const std::vector<TString> &files, const TString &jetTree,
                   const TString &system, const TString &filters, Int_t year,
                   const JetHealthOptions &opt, TDirectory *dir) {
  const bool isIon = system != "pp";
  const Double_t spikeFactor = opt.spikeFactor;
  const Double_t unmatchedMax = opt.unmatchedMax;
  const Double_t mismatchMax = opt.mismatchMax;
  const TString &flavorBranch = opt.flavorBranch;
  TString trigger = opt.trigger, centTable = opt.centTable;
  const TString collection = CollectionName(jetTree);
  const Int_t cone = ConeSize(collection);
  const std::vector<TString> filterNames = SplitComma(filters);

  auto evtChain = io::OpenChain(hin::tree::kEvent, files);
  // some forests have no skim tree, -filters none
  std::unique_ptr<TChain> skimChain;
  if (!filterNames.empty()) {
    skimChain = io::OpenChain(hin::tree::kSkim, files);
  }
  auto jetChain = io::OpenChain(jetTree, files);

  const bool isMC = io::HasLeaf(jetChain.get(), "refpt");

  // "auto" = MB in PbPb data, off in MC, pp and OO (their PDs differ in
  // trigger)
  if (trigger == "auto") {
    trigger = (isMC || system != "PbPb") ? "none" : kMinBiasTrigger;
  }
  std::unique_ptr<TChain> hltChain;
  if (trigger != "none") {
    hltChain = io::OpenChain(hin::tree::kHlt, files);
    trigger = ResolveTrigger(hltChain.get(), trigger);
    io::RequireLeaf(hltChain.get(), trigger, "Int_t");
  }

  EventInfo::Check(evtChain.get(), isMC, isIon);
  if (skimChain) {
    EventFilters::Check(skimChain.get(), filterNames);
  }
  RecoJets::Check(jetChain.get(), isMC, flavorBranch);

  TTreeReader evtR(evtChain.get());
  TTreeReader skimR;
  if (skimChain) {
    skimR.SetTree(skimChain.get());
  }
  TTreeReader jetR(jetChain.get());
  EventInfo evt(evtR, isMC, isIon);
  EventFilters fltr(skimR, filterNames);
  RecoJets jt(jetR, isMC, flavorBranch);
  std::unique_ptr<TTreeReader> hltR;
  std::unique_ptr<TTreeReaderValue<Int_t>> trig;
  if (hltChain) {
    hltR = std::make_unique<TTreeReader>(hltChain.get());
    trig = std::make_unique<TTreeReaderValue<Int_t>>(*hltR, trigger);
  }

  // corrections, forest jtpt next to them
  JecFiles jecFiles;
  if (opt.jec == "auto") {
    jecFiles = DefaultJecFiles(system, year, cone);
  } else if (opt.jec != "none") {
    throw std::invalid_argument(
        Form("ERROR: jec must be auto or none, got %s", opt.jec.Data()));
  }
  for (auto f : {&JecFiles::l1, &JecFiles::l2rel, &JecFiles::l2res,
                 &JecFiles::jerRes, &JecFiles::jerSF}) {
    if (opt.jecFiles.*f == "none") {
      jecFiles.*f = "";
    } else if (!(opt.jecFiles.*f).IsNull()) {
      jecFiles.*f = opt.jecFiles.*f;
    }
  }
  const bool hasJtpt = io::HasLeaf(jetChain.get(), "jtpt");
  JetCorrections jec(jecFiles, isMC, hasJtpt);
  jt.ReadJec(jetChain.get(), jetR, hasJtpt, jec.NeedsArea());
  if (opt.population) {
    jt.ReadPopulation(jetChain.get(), jetR, isMC);
  }
  std::unique_ptr<TChain> ggChain;
  std::unique_ptr<TTreeReader> ggR;
  std::unique_ptr<TTreeReaderValue<Float_t>> rhoV;
  if (jec.NeedsRho()) {
    ggChain = io::OpenChain(hin::tree::kGgHi, files);
    io::RequireLeaf(ggChain.get(), "rho", "Float_t");
    ggR = std::make_unique<TTreeReader>(ggChain.get());
    rhoV = std::make_unique<TTreeReaderValue<Float_t>>(*ggR, "rho");
  }

  TString goldenPath = opt.golden;
  if (isMC) {
    goldenPath = "none";
  } else if (goldenPath == "auto") {
    goldenPath = system == "pp" && year == 2024
                     ? TString(ANALYSIS_DIR) +
                           "/data/json/"
                           "Cert_Collisions2024_ppref_387474_387721_golden.json"
                     : TString("none");
  }
  std::unique_ptr<GoldenJson> golden;
  if (goldenPath != "none") {
    golden = std::make_unique<GoldenJson>(goldenPath);
  }

  const TString jsonDir = TString(ANALYSIS_DIR) + "/data/json/";
  JetSelector js(isIon ? JetSelector::System::Ion : JetSelector::System::pp,
                 (jsonDir + "jetid.json").Data(),
                 (jsonDir + VetoMapFile(year)).Data());

  const VetoMaps maps(
      isIon ? JetSelector::System::Ion : JetSelector::System::pp,
      (jsonDir + "jetid.json").Data(), (jsonDir + VetoMapFile(year)).Data());

  // centrality: "forest" = forest hiBin, "auto" = year default if present;
  // none in pp
  if (!isIon) {
    centTable = "none";
  } else if (centTable == "auto" && system == "PbPb" && year > 2024) {
    // no table of our own yet
    centTable = "forest";
  } else if (centTable == "auto") {
    centTable = DefaultCentTable(system, year, isMC);
    if (gSystem->AccessPathName(centTable)) {
      std::cout << "runJetHealth: WARNING no " << centTable
                << ", using the forest hiBin\n";
      centTable = "forest";
    }
  }
  // a bare file name is one in data/centrality/ (condor jobs)
  if (isIon && centTable != "forest" && !centTable.Contains("/") &&
      gSystem->AccessPathName(centTable)) {
    centTable = TString(ANALYSIS_DIR) + "/data/centrality/" + centTable;
  }
  std::unique_ptr<CentralityTable> cent;
  if (isIon && centTable != "forest") {
    cent = std::make_unique<CentralityTable>(centTable);
  }
  // HF energy the centrality is from, also what hhiHF gets
  std::unique_ptr<TTreeReaderValue<Float_t>> hfV;
  if (isIon) {
    const TString hf = cent ? cent->Variable() : TString("hiHF");
    if (hf != "hiHF") {
      io::RequireLeaf(evtChain.get(), hf, "Float_t");
      hfV = std::make_unique<TTreeReaderValue<Float_t>>(evtR, hf);
    }
  }
  auto HF = [&]() { return hfV ? **hfV : **evt.hiHF; };

  // MC jets far above pthat, before the spike cut, to see what the spikes are
  struct SpikeJet {
    UInt_t run, lumi;
    ULong64_t evt;
    Float_t pthat, weight, rawpt, eta, refpt, gen1, lead1;
    Int_t hiBin, isLead, cut;
  } sj;
  TTree *spikes = nullptr;
  if (isMC) {
    spikes =
        new TTree("spikes", "MC jets with raw pT > 2.5 pthat and > 50 GeV");
    spikes->SetDirectory(nullptr);
    spikes->Branch("run", &sj.run, "run/i");
    spikes->Branch("lumi", &sj.lumi, "lumi/i");
    spikes->Branch("evt", &sj.evt, "evt/l");
    for (auto b :
         {std::make_pair("pthat", &sj.pthat),
          std::make_pair("weight", &sj.weight),
          std::make_pair("rawpt", &sj.rawpt), std::make_pair("eta", &sj.eta),
          std::make_pair("refpt", &sj.refpt), std::make_pair("gen1", &sj.gen1),
          std::make_pair("lead1", &sj.lead1)}) {
      spikes->Branch(b.first, b.second, TString(b.first) + "/F");
    }
    for (auto b : {std::make_pair("hiBin", &sj.hiBin),
                   std::make_pair("isLead", &sj.isLead),
                   std::make_pair("cut", &sj.cut)}) {
      spikes->Branch(b.first, b.second, TString(b.first) + "/I");
    }
  }

  BinningStruct bins;
  // hfilters bins: trigger and golden JSON (if on), then the skim filters
  const Int_t trigOff = (trig ? 1 : 0) + (golden ? 1 : 0);
  std::vector<TString> cutNames = filterNames;
  if (golden) {
    cutNames.insert(cutNames.begin(), "golden JSON");
  }
  if (trig) {
    cutNames.insert(cutNames.begin(), trigger);
  }
  const Int_t nCut = (Int_t)cutNames.size();
  JetHealthHists hists(bins, cutNames, isMC, isIon);
  PopulationHists popHists(bins, jec, isMC, opt.population, 0.1 * cone);
  PopulationEvent pe;

  const Long64_t nEntries = evtChain->GetEntries();
  if ((skimChain && skimChain->GetEntries() != nEntries) ||
      jetChain->GetEntries() != nEntries ||
      (hltChain && hltChain->GetEntries() != nEntries) ||
      (ggChain && ggChain->GetEntries() != nEntries)) {
    throw std::runtime_error("ERROR: HiTree, skim, HLT, ggHiNtuplizer and jet "
                             "trees have different entries");
  }
  const Long64_t nLoop =
      (opt.maxEvents < 0) ? nEntries : std::min(opt.maxEvents, nEntries);

  const TString gt = ReadGlobalTag(files);
  std::cout << "runJetHealth: " << files.size() << " file(s), " << nLoop
            << " events, " << (isMC ? "MC" : "data") << ", " << jetTree
            << ", GT " << gt << ", " << system << ", veto map "
            << js.VetoMapTag() << ", centrality "
            << (!isIon ? TString("none")
                       : (cent ? centTable : TString("forest hiBin")))
            << ", trigger " << trigger << ", golden JSON "
            << gSystem->BaseName(goldenPath) << "\n  pT levels: ";
  for (Int_t l = 0; l < kNLevels; l++) {
    if (jec.Has((JecLevel)l)) {
      std::cout << (l ? ", " : "") << jec.Title((JecLevel)l);
    }
  }
  std::cout << "\n";

  auto DropJet = [&](Float_t pt, Float_t ref, Float_t pthat) {
    return (unmatchedMax > 0 && ref < 0 && pt > unmatchedMax * pthat) ||
           (mismatchMax > 0 && ref > 0 && pt > mismatchMax * ref);
  };

  Long64_t nPass = 0;
  for (Long64_t i = 0; i < nLoop; i++) {
    if (i % 100000 == 0 && i > 0) {
      std::cout << "  event " << i << " / " << nLoop << "\n";
    }

    ReadEntry(evtR, i);
    const Double_t w = evt.Weight();
    const Float_t vz = *evt.vz;
    hists.vz_all->Fill(vz, w);
    if (TMath::Abs(vz) > vzMax) {
      continue;
    }

    if (trig) {
      ReadEntry(*hltR, i);
      if (**trig != 1) {
        continue;
      }
      hists.filters->Fill(0., w);
    }

    if (golden) {
      if (!golden->Good(*evt.run, *evt.lumi)) {
        continue;
      }
      hists.filters->Fill(trigOff - 1, w);
    }

    // skim filters
    if (skimChain) {
      ReadEntry(skimR, i);
    }
    bool pass = true;
    for (size_t k = 0; k < fltr.flags.size(); k++) {
      if (**fltr.flags[k] == 1) {
        hists.filters->Fill(trigOff + k, w);
      } else {
        pass = false;
      }
    }
    if (!pass) {
      continue;
    }
    hists.filters->Fill(nCut, w);

    ReadEntry(jetR, i);
    // pp: no centrality, every hiBin axis gets 0
    const Int_t forestHiBin = isIon ? **evt.hiBin : 0;
    const Int_t hiBin = cent ? cent->Bin(HF()) : forestHiBin;

    // corrected pT: before the raw pT event veto below, the sparses carry
    // the event veto themselves
    Float_t rho = 0;
    if (rhoV) {
      ReadEntry(*ggR, i);
      rho = **rhoV;
    }
    pe.Clear();
    pe.w = w;
    pe.hiBin = hiBin;
    for (Int_t j = 0; j < jt.n(); j++) {
      const Float_t ref = isMC ? (*jt.refpt)[j] : -1;
      pe.levels.push_back(jec.Levels(
          jt.rawpt[j], jt.jtpt ? (*jt.jtpt)[j] : kNoLevel, jt.eta[j], jt.phi[j],
          jt.area ? (*jt.area)[j] : 0, rho, ref, *evt.evt));
      const Float_t pt = jec.Final(pe.levels.back());
      pe.pf.pt.push_back(pt);
      pe.pf.eta.push_back(jt.eta[j]);
      pe.pf.phi.push_back(jt.phi[j]);
      pe.refpt.push_back(ref);
      pe.emf.push_back(jt.CEF[j] + jt.NEF[j]);
      pe.id.push_back(js.PassesID(jt.eta[j], jt.CHF[j], jt.NHF[j], jt.CEF[j],
                                  jt.NEF[j], jt.MUF[j], jt.CHM[j], jt.NHM[j],
                                  jt.CEM[j], jt.NEM[j], jt.MUM[j]));
      pe.drop.push_back(isMC && DropJet(pt, ref, **evt.pthat));
    }
    if (!opt.leading.Pass(pe.pf)) {
      continue;
    }
    Float_t gen1 = 0;
    if (isMC) {
      for (size_t g = 0; g < jt.genpt->GetSize(); g++) {
        gen1 = std::max(gen1, (*jt.genpt)[g]);
      }
    }
    const Int_t corrLead = pe.pf.Leading();
    if (!isMC || corrLead < 0 ||
        !IsSpike(pe.pf.pt[corrLead], pe.refpt[corrLead], gen1, **evt.pthat,
                 spikeFactor, opt.spikeUnmatched)) {
      if (opt.population) {
        CopyJets(pe.calo, *jt.calopt, *jt.caloeta, *jt.calophi);
        // calo pT is raw and has no area: PF chain, nominal area
        for (Int_t j = 0; j < pe.calo.n(); j++) {
          pe.calo.pt[j] =
              jec.Correct(pe.calo.pt[j], pe.calo.eta[j], pe.calo.phi[j],
                          (Float_t)(TMath::Pi() * 0.01 * cone * cone), rho);
        }
        if (isMC) {
          CopyJets(pe.gen, *jt.genpt, *jt.geneta, *jt.genphi);
        }
      }
      popHists.Fill(pe, maps);
    }

    // JME event veto on raw pT, all jets
    bool vetoed = false;
    for (Int_t j = 0; j < jt.n() && !vetoed; j++) {
      vetoed =
          js.VetoEvent(jt.rawpt[j], jt.eta[j], jt.phi[j], jt.CHF[j], jt.NHF[j],
                       jt.CEF[j], jt.NEF[j], jt.MUF[j], jt.CHM[j], jt.NHM[j],
                       jt.CEM[j], jt.NEM[j], jt.MUM[j]);
    }
    if (vetoed) {
      continue;
    }
    hists.filters->Fill(nCut + 1, w);

    // MC pthat spikes, L2Res runPopulation's IsSpike: DiJetJERC's cut (leading
    // gen jet >= f pthat and leading jet >= f leading gen jet), optionally an
    // unmatched leading jet > f pthat (off: in PbPb that's mostly underlying
    // event jets in central low-pthat events)
    if (isMC) {
      const Float_t ph = **evt.pthat;
      Int_t lead = -1;
      for (Int_t j = 0; j < jt.n(); j++) {
        if (lead < 0 || jt.rawpt[j] > jt.rawpt[lead]) {
          lead = j;
        }
      }
      const Float_t pt1 = lead < 0 ? 0 : jt.rawpt[lead];
      const bool spike = lead >= 0 && IsSpike(pt1, (*jt.refpt)[lead], gen1, ph,
                                              spikeFactor, opt.spikeUnmatched);
      if (ph > 0) {
        hists.leadOverPthat->Fill(ph, pt1 / ph, w);
      }
      for (Int_t j = 0; j < jt.n(); j++) {
        if (jt.rawpt[j] > 2.5 * ph && jt.rawpt[j] > 50) {
          sj = {*evt.run,    *evt.lumi, *evt.evt,       ph,   (Float_t)w,
                jt.rawpt[j], jt.eta[j], (*jt.refpt)[j], gen1, pt1,
                hiBin,       j == lead, spike};
          spikes->Fill();
        }
      }
      if (spike) {
        continue;
      }
      hists.filters->Fill(hists.spikeBin, w);
    }
    nPass++;

    hists.vz->Fill(vz, w);
    if (isIon) {
      hists.hiBin->Fill(hiBin, w);
      hists.hiBinForest->Fill(forestHiBin, w);
      hists.hiBinDiff->Fill(hiBin - forestHiBin, w);
      hists.hiHF->Fill(HF(), w);
    }
    if (isMC) {
      hists.pthat->Fill(**evt.pthat, w);
    }

    // jet loop
    hists.nref->Fill(jt.n(), w);
    for (Int_t j = 0; j < jt.n(); j++) {
      const Float_t pt = jt.rawpt[j];
      const Float_t eta = jt.eta[j];
      if (TMath::Abs(eta) > absEtaMax) {
        continue;
      }
      hists.jets->Fill(0., w);
      if (js.InVetoRegion(eta, jt.phi[j])) {
        continue;
      }
      hists.jets->Fill(1., w);

      // MC: unmatched jets far above pthat (embedded background jets with the
      // signal's weight) and matched jets far above their gen jet (background
      // jet on a small signal jet)
      if (isMC) {
        if (DropJet(pt, (*jt.refpt)[j], **evt.pthat)) {
          continue;
        }
        hists.jets->Fill(2., w);
      }
      hists.FillKin(pt, eta, jt.phi[j], hiBin, w);
      hists.FillPF(pt, eta, hiBin,
                   {jt.CHF[j], jt.NHF[j], jt.CEF[j], jt.NEF[j], jt.MUF[j]}, w);

      // matched jets only
      if (isMC && (*jt.refpt)[j] > 0) {
        hists.FillResponse(pt, (*jt.refpt)[j], eta, hiBin, (*jt.flavor)[j], w);
      }
    }
  }

  if (hfV) {
    hists.hiHF->GetXaxis()->SetTitle(cent->Variable() + " (GeV)");
  }
  hists.Write(dir);
  popHists.Write(dir);
  TDirectory *info = dir->mkdir("info");
  info->cd();
  TNamed("GlobalTag", gt.Data()).Write();
  TNamed("system", system.Data()).Write();
  TNamed("year", Form("%d", year)).Write();
  TNamed("jetTree", jetTree.Data()).Write();
  TNamed("filters", filters.Data()).Write();
  TNamed("trigger", trigger.Data()).Write();
  TNamed("centrality", !isIon ? "none (pp)"
                       : cent ? centTable.Data()
                              : "forest hiBin")
      .Write();
  TNamed("goldenJson", gSystem->BaseName(goldenPath)).Write();
  for (const auto &f : {std::make_pair("L1", jecFiles.l1),
                        std::make_pair("L2Relative", jecFiles.l2rel),
                        std::make_pair("L2Residual", jecFiles.l2res),
                        std::make_pair("JERResolution", jecFiles.jerRes),
                        std::make_pair("JERScaleFactor", jecFiles.jerSF)}) {
    const bool used = isMC ? TString(f.first) != "L2Residual"
                           : !TString(f.first).BeginsWith("JER");
    TNamed(f.first,
           used && !f.second.IsNull() ? gSystem->BaseName(f.second) : "none")
        .Write();
  }
  const LeadingJetCuts &lc = opt.leading;
  TNamed("leadingJetCuts",
         lc.Any() ? Form("leading pT > %g, |eta| < %g, subleading pT > %g, "
                         "|eta| < %g (corrected, 0 / -1 = off)",
                         lc.leadPtMin, lc.leadAbsEtaMax, lc.subleadPtMin,
                         lc.subleadAbsEtaMax)
                  : "off")
      .Write();
  if (isMC) {
    TNamed("spikeCut",
           spikeFactor > 0
               ? Form("factor %g%s", spikeFactor,
                      opt.spikeUnmatched ? " + unmatched leading jet" : "")
               : "off")
        .Write();
    TNamed("jetCuts",
           Form("drop unmatched jets with raw pT > %g pthat (0 = off), "
                "matched jets with raw pT > %g refpt (0 = off)",
                unmatchedMax, mismatchMax))
        .Write();
    dir->cd();
    spikes->Write();
    delete spikes;
    info->cd();
  }
  TNamed("vetoMap", (js.VetoMapTag() + " " + js.VetoMapType()).c_str()).Write();
  if (isMC) {
    TNamed("flavorBranch", flavorBranch.Data()).Write();
  }

  std::cout << "runJetHealth: " << nPass << " / " << nLoop << " events passed, "
            << collection << "\n";
}

} // namespace

void runJetHealth(TString input, TString output, Int_t year,
                  const JetHealthOptions &opt) {
  const std::vector<TString> files = io::ReadInputFiles(input);
  const TString system = ResolveSystem(
      opt.system,
      io::HasLeaf(io::OpenChain(hin::tree::kEvent, files).get(), "hiBin"),
      files.front(), year);
  const std::vector<TString> jetTrees =
      opt.jets == "auto" ? DefaultJetTrees(system, files.front())
                         : SplitComma(opt.jets);
  const TString filters =
      opt.filters != "auto"
          ? opt.filters
          : TString(system == "PbPb" ? kFiltersIon : kFiltersPP);

  Ssiz_t sl = output.Last('/');
  if (sl != kNPOS) {
    gSystem->mkdir(TString(output(0, sl)), kTRUE);
  }
  TFile fo(output, "recreate");
  if (fo.IsZombie()) {
    throw std::runtime_error(Form("ERROR: could not create %s", output.Data()));
  }
  for (const TString &t : jetTrees) {
    RunCollection(files, t, system, filters, year, opt,
                  fo.mkdir(CollectionName(t)));
  }
  fo.Close();
  std::cout << "runJetHealth: wrote " << output << "\n";
}
