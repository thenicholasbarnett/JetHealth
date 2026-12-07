#include "JetHealthHists.h"

#include "TAxis.h"
#include "TMath.h"

#include <cstdlib>

namespace {

TH1D *MakeTH1(const TString &name, const Axis &a) {
  TH1D *h = new TH1D(name, ";" + a.title + ";N", (Int_t)a.edges.size() - 1,
                     a.edges.data());
  h->SetDirectory(nullptr);
  h->Sumw2();
  return h;
}

THnSparseD *MakeSparse(const TString &name, const TString &title,
                       const std::vector<Axis> &axes) {
  const Int_t dim = (Int_t)axes.size();
  std::vector<Int_t> nbins(dim);
  std::vector<Double_t> lo(dim), hi(dim);
  for (Int_t d = 0; d < dim; d++) {
    nbins[d] = (Int_t)axes[d].edges.size() - 1;
    lo[d] = axes[d].edges.front();
    hi[d] = axes[d].edges.back();
  }
  THnSparseD *h =
      new THnSparseD(name, title, dim, nbins.data(), lo.data(), hi.data());
  for (Int_t d = 0; d < dim; d++) {
    h->SetBinEdges(d, axes[d].edges.data());
    h->GetAxis(d)->SetName(axes[d].name);
    h->GetAxis(d)->SetTitle(axes[d].title);
  }
  h->Sumw2();
  return h;
}

// integer label axis, bin i+1 centered on i
Axis LabelAxis(const TString &name, Int_t n) {
  return {name, name, Uniform(n, -0.5, n - 0.5)};
}

void SetLabels(THnSparse *h, Int_t axis, const char *const *labels, Int_t n) {
  for (Int_t i = 0; i < n; i++) {
    h->GetAxis(axis)->SetBinLabel(i + 1, labels[i]);
  }
}

} // namespace

Int_t FlavorToBin(Int_t pdgId) {
  switch (std::abs(pdgId)) {
  case 1:
    return kFlavD;
  case 2:
    return kFlavU;
  case 3:
    return kFlavS;
  case 4:
    return kFlavC;
  case 5:
    return kFlavB;
  case 21:
    return kFlavG;
  default:
    return kFlavNone;
  }
}

JetHealthHists::JetHealthHists(const BinningStruct &bins,
                               const std::vector<TString> &filterNames,
                               bool isMC, bool isIon) {
  vz_all = MakeTH1("hvz_all", bins.vz);
  vz = MakeTH1("hvz", bins.vz);
  if (isIon) {
    hiBin = MakeTH1("hhiBin", bins.hiBin);
    hiBinForest = MakeTH1("hhiBin_forest", bins.hiBin);
    hiBinDiff = MakeTH1("hhiBin_diff", bins.hiBinDiff);
    hiHF = MakeTH1("hhiHF", bins.hiHF);
  }
  nref = MakeTH1("hnref", bins.nref);
  vz_all->SetTitle("all events");
  vz->SetTitle("after vz + filters + event veto");

  // then all filters, event veto, spike cut (MC)
  const Int_t nf = (Int_t)filterNames.size();
  const Int_t nb = nf + (isMC ? 3 : 2);
  filters = new TH1D("hfilters", "events passing;;N", nb, -0.5, nb - 0.5);
  filters->SetDirectory(nullptr);
  for (Int_t k = 0; k < nf; k++) {
    filters->GetXaxis()->SetBinLabel(k + 1, filterNames[k]);
  }
  filters->GetXaxis()->SetBinLabel(nf + 1, "all");
  filters->GetXaxis()->SetBinLabel(nf + 2, "event veto");
  if (isMC) {
    spikeBin = nf + 2;
    filters->GetXaxis()->SetBinLabel(nf + 3, "spike cut");
  }

  // jets in |eta| < 5.2, then outside the veto map
  jets = new TH1D("hjets", "jets;;N", isMC ? 3 : 2, -0.5, isMC ? 2.5 : 1.5);
  jets->SetDirectory(nullptr);
  jets->GetXaxis()->SetBinLabel(1, "all");
  jets->GetXaxis()->SetBinLabel(2, "veto map");
  if (isMC) {
    jets->GetXaxis()->SetBinLabel(3, "pthat / ref cuts");
  }

  kin = MakeSparse("hs_kin", "jet kinematics",
                   {bins.rawpt, bins.eta, bins.phi, bins.hiBin});

  Axis type = LabelAxis("pfType", kNPFTypes);
  pfFrac = MakeSparse("hs_pfFrac", "PF energy fractions",
                      {bins.rawpt, bins.eta, bins.hiBin, type, bins.pfFrac});
  SetLabels(pfFrac, kPFType, PFFracNames.data(), kNPFTypes);

  if (isMC) {
    pthat = MakeTH1("hpthat", bins.pthat);
    leadOverPthat =
        new TH2D("hleadOverPthat",
                 ";#hat{p}_{T} (GeV);leading p_{T}^{raw} / #hat{p}_{T}",
                 (Int_t)bins.pthat.edges.size() - 1, bins.pthat.edges.data(),
                 100, 0, 10);
    leadOverPthat->SetDirectory(nullptr);
    leadOverPthat->Sumw2();
    response = MakeSparse("hs_response", "jet energy response",
                          {bins.rawpt, bins.genpt, bins.eta, bins.hiBin,
                           bins.response, LabelAxis("flavor", kNFlav)});
    SetLabels(response, kRespFlavor, FlavorNames.data(), kNFlav);
  }
}

JetHealthHists::~JetHealthHists() {
  delete vz_all;
  delete vz;
  delete filters;
  delete jets;
  delete hiBin;
  delete hiBinForest;
  delete hiBinDiff;
  delete hiHF;
  delete leadOverPthat;
  delete nref;
  delete pthat;
  delete kin;
  delete pfFrac;
  delete response;
}

void JetHealthHists::FillKin(Double_t pt, Double_t eta, Double_t phi,
                             Int_t hiBinVal, Double_t w) {
  Double_t x[kNKin] = {pt, eta, phi, (Double_t)hiBinVal};
  kin->Fill(x, w);
}

void JetHealthHists::FillPF(Double_t pt, Double_t eta, Int_t hiBinVal,
                            const std::array<Float_t, kNPFTypes> &frac,
                            Double_t w) {
  for (Int_t p = 0; p < kNPFTypes; p++) {
    Double_t x[kNPF] = {pt, eta, (Double_t)hiBinVal, (Double_t)p, frac[p]};
    pfFrac->Fill(x, w);
  }
}

void JetHealthHists::FillResponse(Double_t pt, Double_t genPt, Double_t eta,
                                  Int_t hiBinVal, Int_t pdgId, Double_t w) {
  Double_t x[kNResp] = {pt,         genPt,
                        eta,        (Double_t)hiBinVal,
                        pt / genPt, (Double_t)FlavorToBin(pdgId)};
  response->Fill(x, w);
}

void JetHealthHists::Write(TDirectory *dir) const {
  TDirectory::TContext ctx(dir);
  for (TH1D *h : {vz_all, vz, filters, jets, hiBin, hiBinForest, hiBinDiff,
                  hiHF, nref, pthat}) {
    if (h) {
      h->Write();
    }
  }
  if (leadOverPthat) {
    leadOverPthat->Write();
  }
  for (THnSparseD *h : {kin, pfFrac, response}) {
    if (h) {
      h->Write();
    }
  }
}
