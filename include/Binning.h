#ifndef BINNING_H
#define BINNING_H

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

  // event hists
  Axis vz = {"vz", "v_{z} (cm)", Uniform(60, -30, 30)};
  Axis nref = {"nref", "nref", Uniform(100, 0, 100)};
  Axis hiBinDiff = {"hiBinDiff", "hiBin - forest hiBin",
                    Uniform(41, -20.5, 20.5)};
  // wide enough for the 2023 offline GT tail
  Axis hiHF = {"hiHF", "hiHF (GeV)", Uniform(750, 0, 15000)};
  Axis pthat = {"pthat", "#hat{p}_{T} (GeV)", Uniform(200, 0, 1000)};
};

#endif
