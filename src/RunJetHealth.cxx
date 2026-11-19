#include "RunJetHealth.h"

#include "TFile.h"
#include "TMath.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TSystem.h"

#include "Binning.h"
#include "Centrality.h"
#include "ForestTrees.h"
#include "JetHealthHists.h"
#include "JetSelector.h"

#include <iostream>
#include <stdexcept>

namespace {

constexpr Float_t vzMax = 15.0;
constexpr Float_t absEtaMax = 5.2;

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

// prompt GlobalTag's HFtowers table per year
TString DefaultCentTable(Int_t year) {
  const char *gt = year == 2023 ? "132X_mcRun3_2023_realistic_HI_v10"
                                : "141X_mcRun3_2024_realistic_HI_v11";
  return Form("%s/data/centrality/%s.txt", JETHEALTH_DIR, gt);
}

} // namespace

void runJetHealth(TString input, TString output, Int_t year, TString jetTree,
                  Long64_t maxEvents, TString filters, TString flavorBranch,
                  TString centTable) {
  const std::vector<TString> files = ReadInputFiles(input);
  const std::vector<TString> filterNames = SplitComma(filters);

  auto evtChain = OpenChain("hiEvtAnalyzer/HiTree", files);
  auto skimChain = OpenChain("skimanalysis/HltTree", files);
  auto jetChain = OpenChain(jetTree, files);

  const bool isMC = HasLeaf(jetChain.get(), "refpt");

  EventInfo::Check(evtChain.get(), isMC);
  EventFilters::Check(skimChain.get(), filterNames);
  RecoJets::Check(jetChain.get(), isMC, flavorBranch);

  TTreeReader evtR(evtChain.get());
  TTreeReader skimR(skimChain.get());
  TTreeReader jetR(jetChain.get());
  EventInfo evt(evtR, isMC);
  EventFilters fltr(skimR, filterNames);
  RecoJets jt(jetR, isMC, flavorBranch);

  const TString jsonDir = TString(JETHEALTH_DIR) + "/data/json/";
  JetSelector js(JetSelector::System::Ion, (jsonDir + "jetid.json").Data(),
                 (jsonDir + VetoMapFile(year)).Data());

  // centrality: "forest" = forest hiBin, "auto" = year default if present
  if (centTable == "auto") {
    centTable = DefaultCentTable(year);
    if (gSystem->AccessPathName(centTable)) {
      std::cout << "runJetHealth: WARNING no " << centTable
                << ", using the forest hiBin\n";
      centTable = "forest";
    }
  }
  std::unique_ptr<CentralityTable> cent;
  if (centTable != "forest") {
    cent = std::make_unique<CentralityTable>(centTable);
  }

  BinningStruct bins;
  JetHealthHists hists(bins, filterNames, isMC);

  const Long64_t nEntries = evtChain->GetEntries();
  if (skimChain->GetEntries() != nEntries ||
      jetChain->GetEntries() != nEntries) {
    throw std::runtime_error(
        "ERROR: HiTree, skim and jet trees have different entries");
  }
  const Long64_t nLoop =
      (maxEvents < 0) ? nEntries : std::min(maxEvents, nEntries);

  const TString gt = ReadGlobalTag(files);
  std::cout << "runJetHealth: " << files.size() << " file(s), " << nLoop
            << " events, " << (isMC ? "MC" : "data") << ", " << jetTree
            << ", GT " << gt << ", veto map " << js.VetoMapTag()
            << ", centrality " << (cent ? centTable : TString("forest hiBin"))
            << "\n";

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

    // skim filters
    ReadEntry(skimR, i);
    bool pass = true;
    for (size_t k = 0; k < fltr.flags.size(); k++) {
      if (**fltr.flags[k] == 1) {
        hists.filters->Fill(k, w);
      } else {
        pass = false;
      }
    }
    if (!pass) {
      continue;
    }
    hists.filters->Fill(fltr.flags.size(), w);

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
    hists.filters->Fill(fltr.flags.size() + 1, w);
    nPass++;

    const Int_t forestHiBin = *evt.hiBin;
    const Int_t hiBin = cent ? cent->Bin(*evt.hiHF) : forestHiBin;
    hists.vz->Fill(vz, w);
    hists.hiBin->Fill(hiBin, w);
    hists.hiBinForest->Fill(forestHiBin, w);
    hists.hiBinDiff->Fill(hiBin - forestHiBin, w);
    hists.hiHF->Fill(*evt.hiHF, w);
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
  TNamed("jetTree", jetTree.Data()).Write();
  TNamed("filters", filters.Data()).Write();
  TNamed("centrality", cent ? centTable.Data() : "forest hiBin").Write();
  TNamed("vetoMap", (js.VetoMapTag() + " " + js.VetoMapType()).c_str()).Write();
  if (isMC) {
    TNamed("flavorBranch", flavorBranch.Data()).Write();
  }
  fo.Close();

  std::cout << "runJetHealth: " << nPass << " / " << nLoop
            << " events passed, wrote " << output << "\n";
}
