#ifndef JETHEALTH_TESTS_TOYFOREST_H
#define JETHEALTH_TESTS_TOYFOREST_H

#include "TFile.h"
#include "TTree.h"

#include <vector>

// (eta, phi) inside the 2024 veto map
constexpr Float_t vetoEta = -2.4;
constexpr Float_t vetoPhi = -1.55;

// toy forest, 4 events, weight 2
//   0: passes, 3 jets: matched gluon, unmatched, EM jet in the veto map
//      (doesn't veto the event, dropped from the sparses)
//   1: |vz| > 15
//   2: fails pphfCoincFilter2Th4
//   3: hadronic jet in the veto map, event veto
// jtpt = 1.1 rawpt, calo and gen jets on top of the first reco jet. jetDirs:
// the same jets in every *JetAnalyzer
inline void MakeToyForest(const char *path,
                          const std::vector<const char *> &jetDirs = {
                              "akCs4PFJetAnalyzer"}) {
  TFile f(path, "recreate");

  TDirectory *dEvt = f.mkdir("hiEvtAnalyzer");
  dEvt->cd();
  Float_t vz, weight, pthat, hiHF, hiHF_pf = 246.0;
  Int_t hiBin;
  TTree tEvt("HiTree", "");
  tEvt.Branch("vz", &vz, "vz/F");
  tEvt.Branch("hiBin", &hiBin, "hiBin/I");
  tEvt.Branch("weight", &weight, "weight/F");
  tEvt.Branch("pthat", &pthat, "pthat/F");
  tEvt.Branch("hiHF", &hiHF, "hiHF/F");
  tEvt.Branch("hiHF_pf", &hiHF_pf, "hiHF_pf/F");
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

  f.cd();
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
  Float_t geneta[1] = {0.5}, genphi[1] = {0.1};
  tJet.Branch("geneta", geneta, "geneta[ngen]/F");
  tJet.Branch("genphi", genphi, "genphi[ngen]/F");
  Float_t jtpt[3];
  tJet.Branch("jtpt", jtpt, "jtpt[nref]/F");
  Int_t ncalo = 1;
  Float_t calopt[1] = {35.0};
  tJet.Branch("ncalo", &ncalo, "ncalo/I");
  tJet.Branch("calopt", calopt, "calopt[ncalo]/F");
  tJet.Branch("caloeta", geneta, "caloeta[ncalo]/F");
  tJet.Branch("calophi", genphi, "calophi[ncalo]/F");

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
      jtpt[j] = 1.1 * rawpt[j];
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
  for (const char *d : jetDirs) {
    f.mkdir(d)->cd();
    tJet.Write();
  }
}

#endif
