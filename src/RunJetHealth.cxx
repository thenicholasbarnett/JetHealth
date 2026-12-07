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
#include "JetHealthHists.h"
#include "JetSelector.h"

#include "nsbsw/hin/Forest.h"
#include "nsbsw/io/Chain.h"
#include "nsbsw/io/Leaves.h"

using namespace nsbsw;

#include <iostream>
#include <stdexcept>

namespace {

constexpr Float_t vzMax = 15.0;
constexpr Float_t absEtaMax = 5.2;
const char *kMinBiasTrigger = "HLT_HIMinimumBiasHF1ANDZDC1nOR";
const char *kJetTreeIon = "akCs4PFJetAnalyzer/t";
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

std::vector<TString> SplitComma(const TString &s) {
  std::vector<TString> out;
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
  throw std::invalid_argument(
      Form("ERROR: no veto map for year %d, expected 2023 or 2024", year));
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

// HFtowers table: MC from the year's prompt GT, data from the offline GT
// (Run3v1302x04, both years; the 2024 prompt GT has a 2015 express table)
TString DefaultCentTable(Int_t year, bool isMC) {
  const char *gt = "170X_dataRun3_v3";
  if (isMC) {
    gt = year == 2023 ? "132X_mcRun3_2023_realistic_HI_v10"
                      : "141X_mcRun3_2024_realistic_HI_v11";
  }
  return Form("%s/data/centrality/%s.txt", ANALYSIS_DIR, gt);
}

} // namespace

void runJetHealth(TString input, TString output, Int_t year, TString jetTree,
                  Long64_t maxEvents, TString filters, TString flavorBranch,
                  TString centTable, Double_t spikeFactor, bool spikeUnmatched,
                  Double_t unmatchedMax, Double_t mismatchMax,
                  TString trigger, TString system) {
  const std::vector<TString> files = io::ReadInputFiles(input);
  auto evtChain = io::OpenChain(hin::tree::kEvent, files);

  // pp (ppRef) or ion (PbPb): the ppRef forests have no centrality block
  if (system == "auto") {
    system = io::HasLeaf(evtChain.get(), "hiBin") ? "ion" : "pp";
  }
  if (system != "pp" && system != "ion") {
    throw std::invalid_argument(
        Form("ERROR: system must be pp, ion or auto, got %s", system.Data()));
  }
  const bool isIon = system == "ion";
  if (jetTree == "auto") {
    jetTree = isIon ? kJetTreeIon : kJetTreePP;
  }
  if (filters == "auto") {
    filters = isIon ? kFiltersIon : kFiltersPP;
  }
  const std::vector<TString> filterNames = SplitComma(filters);

  auto skimChain = io::OpenChain(hin::tree::kSkim, files);
  auto jetChain = io::OpenChain(jetTree, files);

  const bool isMC = io::HasLeaf(jetChain.get(), "refpt");

  // "auto" = MB in ion data, off in MC and pp (pp PDs differ in trigger)
  if (trigger == "auto") {
    trigger = (isMC || !isIon) ? "none" : kMinBiasTrigger;
  }
  std::unique_ptr<TChain> hltChain;
  if (trigger != "none") {
    hltChain = io::OpenChain(hin::tree::kHlt, files);
    trigger = ResolveTrigger(hltChain.get(), trigger);
    io::RequireLeaf(hltChain.get(), trigger, "Int_t");
  }

  EventInfo::Check(evtChain.get(), isMC, isIon);
  EventFilters::Check(skimChain.get(), filterNames);
  RecoJets::Check(jetChain.get(), isMC, flavorBranch);

  TTreeReader evtR(evtChain.get());
  TTreeReader skimR(skimChain.get());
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

  const TString jsonDir = TString(ANALYSIS_DIR) + "/data/json/";
  JetSelector js(isIon ? JetSelector::System::Ion : JetSelector::System::pp,
                 (jsonDir + "jetid.json").Data(),
                 (jsonDir + VetoMapFile(year)).Data());

  // centrality: "forest" = forest hiBin, "auto" = year default if present;
  // none in pp
  if (!isIon) {
    centTable = "none";
  } else if (centTable == "auto") {
    centTable = DefaultCentTable(year, isMC);
    if (gSystem->AccessPathName(centTable)) {
      std::cout << "runJetHealth: WARNING no " << centTable
                << ", using the forest hiBin\n";
      centTable = "forest";
    }
  }
  std::unique_ptr<CentralityTable> cent;
  if (isIon && centTable != "forest") {
    cent = std::make_unique<CentralityTable>(centTable);
  }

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
  // hfilters bins: trigger (if on), then the skim filters
  const Int_t trigOff = trig ? 1 : 0;
  std::vector<TString> cutNames = filterNames;
  if (trig) {
    cutNames.insert(cutNames.begin(), trigger);
  }
  const Int_t nCut = (Int_t)cutNames.size();
  JetHealthHists hists(bins, cutNames, isMC, isIon);

  const Long64_t nEntries = evtChain->GetEntries();
  if (skimChain->GetEntries() != nEntries ||
      jetChain->GetEntries() != nEntries ||
      (hltChain && hltChain->GetEntries() != nEntries)) {
    throw std::runtime_error(
        "ERROR: HiTree, skim, HLT and jet trees have different entries");
  }
  const Long64_t nLoop =
      (maxEvents < 0) ? nEntries : std::min(maxEvents, nEntries);

  const TString gt = ReadGlobalTag(files);
  std::cout << "runJetHealth: " << files.size() << " file(s), " << nLoop
            << " events, " << (isMC ? "MC" : "data") << ", " << jetTree
            << ", GT " << gt << ", " << system << ", veto map "
            << js.VetoMapTag() << ", centrality "
            << (!isIon ? TString("none")
                       : (cent ? centTable : TString("forest hiBin")))
            << ", trigger " << trigger << "\n";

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

    // skim filters
    ReadEntry(skimR, i);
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

    // JME event veto on raw pT, all jets
    ReadEntry(jetR, i);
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

    // pp: no centrality, every hiBin axis gets 0
    const Int_t forestHiBin = isIon ? **evt.hiBin : 0;
    const Int_t hiBin = cent ? cent->Bin(**evt.hiHF) : forestHiBin;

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
      Float_t gen1 = 0;
      for (size_t g = 0; g < jt.genpt->GetSize(); g++) {
        gen1 = std::max(gen1, (*jt.genpt)[g]);
      }
      const Float_t pt1 = lead < 0 ? 0 : jt.rawpt[lead];
      bool spike = false;
      if (spikeFactor > 0 && lead >= 0) {
        spike = !(gen1 < spikeFactor * ph || pt1 < spikeFactor * gen1);
        if (spikeUnmatched && (*jt.refpt)[lead] < 0 && pt1 > spikeFactor * ph) {
          spike = true;
        }
      }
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
      hists.hiHF->Fill(**evt.hiHF, w);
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
        const Float_t ref = (*jt.refpt)[j];
        if (unmatchedMax > 0 && ref < 0 && pt > unmatchedMax * **evt.pthat) {
          continue;
        }
        if (mismatchMax > 0 && ref > 0 && pt > mismatchMax * ref) {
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

  Ssiz_t sl = output.Last('/');
  if (sl != kNPOS) {
    gSystem->mkdir(TString(output(0, sl)), kTRUE);
  }
  TFile fo(output, "recreate");
  if (fo.IsZombie()) {
    throw std::runtime_error(Form("ERROR: could not create %s", output.Data()));
  }
  hists.Write(&fo);
  TDirectory *info = fo.mkdir("info");
  info->cd();
  TNamed("GlobalTag", gt.Data()).Write();
  TNamed("system", system.Data()).Write();
  TNamed("jetTree", jetTree.Data()).Write();
  TNamed("filters", filters.Data()).Write();
  TNamed("trigger", trigger.Data()).Write();
  TNamed("centrality", !isIon  ? "none (pp)"
                       : cent ? centTable.Data()
                              : "forest hiBin")
      .Write();
  if (isMC) {
    TNamed("spikeCut",
           spikeFactor > 0
               ? Form("factor %g%s", spikeFactor,
                      spikeUnmatched ? " + unmatched leading jet" : "")
               : "off")
        .Write();
    TNamed("jetCuts",
           Form("drop unmatched jets with raw pT > %g pthat (0 = off), "
                "matched jets with raw pT > %g refpt (0 = off)",
                unmatchedMax, mismatchMax))
        .Write();
    fo.cd();
    spikes->Write();
    delete spikes;
  }
  TNamed("vetoMap", (js.VetoMapTag() + " " + js.VetoMapType()).c_str()).Write();
  if (isMC) {
    TNamed("flavorBranch", flavorBranch.Data()).Write();
  }
  fo.Close();

  std::cout << "runJetHealth: " << nPass << " / " << nLoop
            << " events passed, wrote " << output << "\n";
}
