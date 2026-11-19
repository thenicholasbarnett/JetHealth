#include "RunJetHealth.h"

#include "TFile.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TTree.h"

#include <cassert>
#include <cmath>
#include <cstdio>

// (eta, phi) inside the 2024 veto map
constexpr Float_t vetoEta = -2.4;
constexpr Float_t vetoPhi = -1.55;

// toy forest, 4 events, weight 2
//   0: passes, 3 jets: matched gluon, unmatched, EM jet in the veto map
//      (doesn't veto the event, dropped from the sparses)
//   1: |vz| > 15
//   2: fails pphfCoincFilter2Th4
//   3: hadronic jet in the veto map, event veto
void MakeToyForest(const char *path) {
  TFile f(path, "recreate");

  TDirectory *dEvt = f.mkdir("hiEvtAnalyzer");
  dEvt->cd();
  Float_t vz, weight, pthat, hiHF;
  Int_t hiBin;
  TTree tEvt("HiTree", "");
  tEvt.Branch("vz", &vz, "vz/F");
  tEvt.Branch("hiBin", &hiBin, "hiBin/I");
  tEvt.Branch("weight", &weight, "weight/F");
  tEvt.Branch("pthat", &pthat, "pthat/F");
  tEvt.Branch("hiHF", &hiHF, "hiHF/F");
  UInt_t run = 1, lumi = 1;
  ULong64_t evtNum = 0;
  tEvt.Branch("run", &run, "run/i");
  tEvt.Branch("lumi", &lumi, "lumi/i");
  tEvt.Branch("evt", &evtNum, "evt/l");

  TDirectory *dSkim = f.mkdir("skimanalysis");
  dSkim->cd();
  Int_t ppv, pclust, pphf;
  TTree tSkim("HltTree", "");
  tSkim.Branch("pprimaryVertexFilter", &ppv, "pprimaryVertexFilter/I");
  tSkim.Branch("pclusterCompatibilityFilter", &pclust,
               "pclusterCompatibilityFilter/I");
  tSkim.Branch("pphfCoincFilter2Th4", &pphf, "pphfCoincFilter2Th4/I");

  TDirectory *dJet = f.mkdir("akCs4PFJetAnalyzer");
  dJet->cd();
  Int_t nref;
  Float_t rawpt[3], eta[3], phi[3], refpt[3];
  Float_t CHF[3], NHF[3], CEF[3], NEF[3], MUF[3];
  Int_t CHM[3], NHM[3], CEM[3], NEM[3], MUM[3], flav[3];
  Int_t ngen = 1;
  Float_t genpt[1] = {50.0};
  TTree tJet("t", "");
  tJet.Branch("nref", &nref, "nref/I");
  tJet.Branch("rawpt", rawpt, "rawpt[nref]/F");
  tJet.Branch("jteta", eta, "jteta[nref]/F");
  tJet.Branch("jtphi", phi, "jtphi[nref]/F");
  tJet.Branch("refpt", refpt, "refpt[nref]/F");
  tJet.Branch("jtPfCHF", CHF, "jtPfCHF[nref]/F");
  tJet.Branch("jtPfNHF", NHF, "jtPfNHF[nref]/F");
  tJet.Branch("jtPfCEF", CEF, "jtPfCEF[nref]/F");
  tJet.Branch("jtPfNEF", NEF, "jtPfNEF[nref]/F");
  tJet.Branch("jtPfMUF", MUF, "jtPfMUF[nref]/F");
  tJet.Branch("jtPfCHM", CHM, "jtPfCHM[nref]/I");
  tJet.Branch("jtPfNHM", NHM, "jtPfNHM[nref]/I");
  tJet.Branch("jtPfCEM", CEM, "jtPfCEM[nref]/I");
  tJet.Branch("jtPfNEM", NEM, "jtPfNEM[nref]/I");
  tJet.Branch("jtPfMUM", MUM, "jtPfMUM[nref]/I");
  tJet.Branch("refparton_flavorForB", flav, "refparton_flavorForB[nref]/I");
  tJet.Branch("ngen", &ngen, "ngen/I");
  tJet.Branch("genpt", genpt, "genpt[ngen]/F");

  const Float_t vzs[4] = {1.0, 20.0, 1.0, 1.0};
  const Int_t pphfs[4] = {1, 1, 0, 1};
  for (Int_t i = 0; i < 4; i++) {
    vz = vzs[i];
    hiBin = 30;
    hiHF = 1600.0;
    evtNum = i;
    weight = 2.0;
    pthat = 50.0;
    ppv = 1;
    pclust = 1;
    pphf = pphfs[i];
    nref = 3;
    for (Int_t j = 0; j < 3; j++) {
      rawpt[j] = 40.0 - 10.0 * j;
      eta[j] = 0.5;
      phi[j] = 0.1;
      CHF[j] = 0.6;
      NHF[j] = 0.1;
      CEF[j] = 0.0;
      NEF[j] = 0.3;
      MUF[j] = 0.0;
      CHM[j] = 8;
      NHM[j] = 1;
      CEM[j] = 0;
      NEM[j] = 3;
      MUM[j] = 0;
      refpt[j] = -999;
      flav[j] = -999;
    }
    refpt[0] = 50.0;
    flav[0] = 21;
    eta[2] = vetoEta;
    phi[2] = vetoPhi;
    if (i == 3) {
      // hadronic, passes ID, vetoes the event
      CHF[2] = 0.6;
      NEF[2] = 0.3;
    } else {
      // EMF > 0.9, doesn't veto the event
      CHF[2] = 0.05;
      NHF[2] = 0.0;
      NEF[2] = 0.95;
    }
    tEvt.Fill();
    tSkim.Fill();
    tJet.Fill();
  }
  dEvt->cd();
  tEvt.Write();
  dSkim->cd();
  tSkim.Write();
  dJet->cd();
  tJet.Write();
}

int main() {
  const char *input = "test_jethealth_forest.root";
  const char *output = "test_jethealth_output.root";
  MakeToyForest(input);

  // forest hiBin, the toy hiHF isn't from any real table
  runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
               "pprimaryVertexFilter,pclusterCompatibilityFilter,"
               "pphfCoincFilter2Th4",
               "refparton_flavorForB", "forest");

  TFile fo(output, "read");
  assert(!fo.IsZombie());

  // only event 0 survives
  TH1D *hvz = (TH1D *)fo.Get("hvz");
  assert(hvz && hvz->GetEntries() == 1);
  TH1D *hf = (TH1D *)fo.Get("hfilters");
  assert(hf->GetBinContent(4) == 4.0);
  assert(hf->GetBinContent(5) == 2.0);

  // 3 jets, 1 in the veto map
  TH1D *hj = (TH1D *)fo.Get("hjets");
  assert(hj->GetBinContent(1) == 6.0);
  assert(hj->GetBinContent(2) == 4.0);

  // 2 jets, 5 PF types each, weight 2
  THnSparse *kin = (THnSparse *)fo.Get("hs_kin");
  THnSparse *pf = (THnSparse *)fo.Get("hs_pfFrac");
  THnSparse *resp = (THnSparse *)fo.Get("hs_response");
  assert(kin && pf && resp);
  assert(kin->GetEntries() == 2);
  assert(pf->GetEntries() == 10);
  assert(std::fabs(kin->Projection(0)->Integral() - 4.0) < 1e-9);

  // one matched jet, response 0.8, flavor g
  assert(resp->GetEntries() == 1);
  TH1D *r = resp->Projection(4);
  assert(std::fabs(r->GetMean() - 0.8) < 0.02);
  TH1D *g = resp->Projection(1);
  assert(std::fabs(g->GetMean() - 52.5) < 1e-6);
  TH1D *fl = resp->Projection(5);
  assert(fl->GetBinContent(fl->GetXaxis()->FindBin(6)) == 2.0);

  // forest hiBin
  TH1D *hd = (TH1D *)fo.Get("hhiBin_diff");
  assert(hd->GetBinContent(hd->FindBin(0.0)) == 2.0);
  fo.Close();

  // toy table, edges 2000, 1990, ... so hiHF 1600 is bin 40, forest says 30
  const char *table = "test_jethealth_table.txt";
  {
    FILE *ft = std::fopen(table, "w");
    std::fprintf(ft, "# toy\n");
    for (int i = 0; i < 200; i++) {
      std::fprintf(ft, "%d\n", 2000 - 10 * i);
    }
    std::fclose(ft);
  }
  runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
               "pprimaryVertexFilter,pclusterCompatibilityFilter,"
               "pphfCoincFilter2Th4",
               "refparton_flavorForB", table);
  TFile fc(output, "read");
  TH1D *hc = (TH1D *)fc.Get("hhiBin_diff");
  assert(hc->GetBinContent(hc->FindBin(10.0)) == 2.0);
  THnSparse *kc = (THnSparse *)fc.Get("hs_kin");
  TH1D *kh = kc->Projection(3);
  assert(kh->GetBinContent(kh->FindBin(40.0)) == 4.0);
  fc.Close();
  // unmatched jet (30 GeV, pthat 50) dropped at 0.5 x pthat
  runJetHealth(input, output, 2024, "akCs4PFJetAnalyzer/t", -1,
               "pprimaryVertexFilter,pclusterCompatibilityFilter,"
               "pphfCoincFilter2Th4",
               "refparton_flavorForB", "forest", 1.5, false, 0.5, 3.0);
  {
    TFile fu(output, "read");
    THnSparse *ku = (THnSparse *)fu.Get("hs_kin");
    assert(ku->GetEntries() == 1);
    TH1D *hju = (TH1D *)fu.Get("hjets");
    assert(hju->GetBinContent(3) == 2.0);
  }
  std::remove(table);

  std::remove(input);
  std::remove(output);
  return 0;
}
