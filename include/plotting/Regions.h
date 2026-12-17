#ifndef JETHEALTH_REGIONS_H
#define JETHEALTH_REGIONS_H

// eta / centrality / pT^gen regions and sparse-to-TH1 helpers shared by the
// plot macros

#include "TAxis.h"
#include "TFile.h"
#include "TH1D.h"
#include "TNamed.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TPRegexp.h"
#include "TString.h"

#include <utility>
#include <vector>

struct Region {
  double lo;
  double hi;
  TString key;
  TString title;
};

inline const std::vector<Region> &EtaRegions() {
  static const std::vector<Region> r = {
      {0.0, 5.2, "eta0_5p2", "|#eta^{reco}| < 5.2"},
      {0.0, 1.3, "eta0_1p3", "|#eta^{reco}| < 1.3"},
      {1.3, 2.5, "eta1p3_2p5", "1.3 < |#eta^{reco}| < 2.5"},
      {2.5, 3.0, "eta2p5_3", "2.5 < |#eta^{reco}| < 3"},
      {3.0, 5.2, "eta3_5p2", "3 < |#eta^{reco}| < 5.2"},
  };
  return r;
}

// info/system of a runJetHealth output; outputs from before pp mode have
// none and are ion
inline bool IsPP(TFile *f) {
  TNamed *s = (TNamed *)f->Get("info/system");
  return s && TString(s->GetTitle()) == "pp";
}

// hiBin; pp: one inclusive region (runJetHealth fills the hiBin axes with 0)
inline const std::vector<Region> &CentRegions(bool pp = false) {
  static const std::vector<Region> ion = {
      {0, 200, "cent0_100", "0-100%"},   {0, 20, "cent0_10", "0-10%"},
      {20, 60, "cent10_30", "10-30%"},   {60, 100, "cent30_50", "30-50%"},
      {100, 140, "cent50_70", "50-70%"}, {140, 180, "cent70_90", "70-90%"},
  };
  static const std::vector<Region> ppIncl = {{0, 200, "inclusive", ""}};
  return pp ? ppIncl : ion;
}

// header right of the frame: "2024PbPb" -> "2024 PbPb (5.36 TeV)",
// "2024ppRef" -> "2024 pp (5.36 TeV)", any other label -> the system only
inline TString HeaderRight(const TString &label, bool pp) {
  const TString sys = pp ? "pp" : "PbPb";
  TObjArray *m = TPRegexp("^([0-9]{4}) ?(PbPb|ppRef|pp)$").MatchS(label);
  TString year;
  if (m->GetEntries() == 3) {
    year = ((TObjString *)m->At(1))->GetString() + " ";
  }
  delete m;
  return year + sys + " (5.36 TeV)";
}

// pT^gen bins for JES / JER, all on the sparse's edges
inline const std::vector<double> &GenPtEdges() {
  static const std::vector<double> e = {30,  40,  50,  60,  80,  100, 120,
                                        150, 200, 250, 300, 400, 500, 1000};
  return e;
}

// raw pT bins for mean PF fractions, on the sparse's edges
inline const std::vector<double> &PFPtEdges() {
  static const std::vector<double> e = {20,  30,  40,  50,  60,  80,
                                        100, 120, 150, 200, 300, 500};
  return e;
}

// raw pT ranges shown as PF fraction distributions
inline const std::vector<std::pair<double, double>> &PFDistPt() {
  static const std::vector<std::pair<double, double>> p = {{30, 60},
                                                           {100, 200}};
  return p;
}

// pT^gen bins (low edges) shown as response distributions
inline const std::vector<double> &DistGenPt() {
  static const std::vector<double> p = {30, 60, 100, 200};
  return p;
}

inline bool InRegion(const Region &r, double v) {
  return v >= r.lo && v < r.hi;
}

inline TH1D *NewH(const TString &name, const TAxis *a) {
  TH1D *h = a->GetXbins()->GetSize()
                ? new TH1D(name, "", a->GetNbins(), a->GetXbins()->GetArray())
                : new TH1D(name, "", a->GetNbins(), a->GetXmin(), a->GetXmax());
  h->SetDirectory(nullptr);
  h->Sumw2();
  return h;
}

inline void AddBin(TH1D *h, int b, double w, double e2) {
  h->SetBinContent(b, h->GetBinContent(b) + w);
  h->GetSumw2()->AddAt(h->GetSumw2()->At(b) + e2, b);
}

// sample, region, cent lines; data: the HLT path instead of the MC sample;
// pp: ak4PF, no centrality line
inline std::vector<TString> InfoLines(const Region &eta, const Region &cent,
                                      bool isMC = true,
                                      const TString &trigger = "",
                                      bool pp = false) {
  if (pp) {
    return {isMC ? TString("PYTHIA8") : trigger, "ak4PF", eta.title,
            "|v_{z}| < 15 cm"};
  }
  if (!isMC) {
    return {trigger, "akCs4PF", eta.title, "Centrality " + cent.title,
            "|v_{z}| < 15 cm"};
  }
  return {"PYTHIA8 + HYDJET", "#hat{p}_{T} > 15 GeV",     "akCs4PF",
          eta.title,          "Centrality " + cent.title, "|v_{z}| < 15 cm"};
}

#endif
