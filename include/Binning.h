#ifndef BINNING_H
#define BINNING_H

#include "TAxis.h"
#include "THnSparse.h"
#include "TMath.h"
#include "TString.h"
#include "Rtypes.h"

#include <vector>

struct Axis {
  TString name;
  TString title;
  std::vector<Double_t> edges;
};

inline std::vector<Double_t> Uniform(Int_t n, Double_t lo, Double_t hi) {
  std::vector<Double_t> e(n + 1);
  for (Int_t i = 0; i <= n; i++) {
    e[i] = lo + (hi - lo) * i / n;
  }
  return e;
}

// 5 GeV to 200, 10 GeV to 500, 50 GeV to 1000
inline std::vector<Double_t> RawPtEdges() {
  std::vector<Double_t> e;
  for (Double_t x = 0; x < 200; x += 5) {
    e.push_back(x);
  }
  for (Double_t x = 200; x < 500; x += 10) {
    e.push_back(x);
  }
  for (Double_t x = 500; x <= 1000; x += 50) {
    e.push_back(x);
  }
  return e;
}

inline std::vector<Double_t> LogEdges(Int_t n, Double_t lo, Double_t hi) {
  std::vector<Double_t> e(n + 1);
  for (Int_t i = 0; i <= n; i++) {
    e[i] = lo * TMath::Power(hi / lo, (Double_t)i / n);
  }
  return e;
}

struct BinningStruct {
  Axis rawpt = {"rawpt", "raw p_{T} (GeV)", RawPtEdges()};
  Axis genpt = {"genpt", "p_{T}^{gen} (GeV)", RawPtEdges()};
  Axis eta = {"eta", "#eta", Uniform(104, -5.2, 5.2)};
  Axis phi = {"phi", "#phi", Uniform(64, -3.2, 3.2)};
  // 2.5% centrality bins
  Axis hiBin = {"hiBin", "hiBin", Uniform(40, 0, 200)};
  // top edge above 1 so fraction == 1 isn't overflow
  Axis pfFrac = {"pfFrac", "PF energy fraction", Uniform(51, 0, 1.02)};
  Axis response = {"response", "raw p_{T} / ref p_{T}", Uniform(150, 0, 3)};

  // corrected pT sparses (PopulationHists), L2Res runPopulation's binning
  Axis pt = {"pt", "p_{T} (GeV)", LogEdges(60, 5, 1000)};
  Axis genptLog = {"genpt", "p_{T}^{gen} (GeV)", LogEdges(40, 5, 1000)};
  Axis absEta = {"abseta", "|#eta^{reco}|", Uniform(52, 0, 5.2)};
  Axis phiPi = {"phi", "#phi (rad)",
                Uniform(72, -(Float_t)TMath::Pi(), (Float_t)TMath::Pi())};
  Axis jes = {"response", "p_{T} / p_{T}^{gen}", Uniform(100, 0, 2)};
  // the centrality classes of plotting/Regions.h
  Axis centClass = {"hiBin", "hiBin", {0, 20, 60, 100, 140, 180, 200}};

  // event hists
  Axis vz = {"vz", "v_{z} (cm)", Uniform(60, -30, 30)};
  Axis nref = {"nref", "nref", Uniform(100, 0, 100)};
  Axis hiBinDiff = {"hiBinDiff", "hiBin - forest hiBin",
                    Uniform(41, -20.5, 20.5)};
  // wide enough for the 2023 offline GT tail
  Axis hiHF = {"hiHF", "hiHF (GeV)", Uniform(750, 0, 15000)};
  Axis pthat = {"pthat", "#hat{p}_{T} (GeV)", Uniform(200, 0, 1000)};
};

inline THnSparseD *MakeSparse(const TString &name, const TString &title,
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
inline Axis LabelAxis(const TString &name, Int_t n) {
  return {name, name, Uniform(n, -0.5, n - 0.5)};
}

inline void SetLabels(THnSparse *h, Int_t axis, const char *const *labels,
                      Int_t n) {
  for (Int_t i = 0; i < n; i++) {
    h->GetAxis(axis)->SetBinLabel(i + 1, labels[i]);
  }
}

#endif
