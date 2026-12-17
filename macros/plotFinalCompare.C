// USAGE
//
// Binary:
//
// ./build/bin/plotFinalCompare -pp 2024ppRef_MC.root -ion 2025OO_MC.root
//   -label 2024ppRef_vs_2025OO
//   # -ioncollection akCs4PF|ak4PF (default akCs4PF)
//   # -ppcollection ak4PF         (default the first in the file)
//   # -output dir                 (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotFinalCompare.C("2024ppRef_MC.root",
//   "2025OO_MC.root", "2024ppRef_vs_2025OO")'
//
// JES and JER vs pT^gen of pp and ion MC on one plot, each at the last
// correction level it has (the legend says which), tight y range. Per
// |eta^reco| region, into <label>/:
//   final/{jes,jer}/       pp and inclusive ion
//   final_cent/{jes,jer}/  pp and the ion centrality classes
//   nosmear*/              the same without pp JER smearing, when the ions
//                          have none: the fair JER comparison

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "plotting/Population.h"
#include "plotting/Response.h"

#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct Side {
  PlotInput in;
  std::vector<Level> levels;
  StageResp resp;
  const TAxis *ptAxis = nullptr;

  Side(const TString &path, const TString &collection)
      : in(OpenOutput(path, collection)) {
    THnSparse *hs = in.Sparse("hs_response_stages");
    levels = LevelsIn(hs);
    resp = ReadResp(hs, CentRegions(in.IsPP()), levels);
    ptAxis = hs->GetAxis(PopulationHists::kRSGenPt);
  }
  bool Smeared(size_t l) const { return levels[l].bin == kLvSmeared + 1; }
  // "2024 pp", "2025 OO"
  TString Name() const { return in.header(0, in.header.Index(" (")); }
};

} // namespace

void plotFinalCompare(TString pp, TString ion, TString label,
                      TString outDir = "", TString ionCollection = "akCs4PF",
                      TString ppCollection = "") {
  SetupPlotStyle();
  // fits of sparse bins
  gErrorIgnoreLevel = kError;
  const Side p(pp, ppCollection), o(ion, ionCollection);
  if (!p.in.IsPP() || o.in.IsPP()) {
    throw std::invalid_argument(
        "ERROR: -pp needs a pp output, -ion an ion one");
  }
  outDir = (outDir.IsNull() ? TString("plots") : outDir) + "/" + label;
  const auto &cents = CentRegions();
  const auto &etas = EtaRegions();
  const std::vector<Color_t> colors = {KlimtRed(),        KlimtRed(),
                                       HiroshigeOrange(), KlimtGreen(),
                                       KlimtBlue(),       KlimtPurple()};
  const std::vector<int> markers = {21, 21, 33, 34, 24, 25};

  const size_t lo = FinalLevel(o.levels), lpFinal = FinalLevel(p.levels);
  // pp without the smearing
  size_t lpCorr = lpFinal;
  if (p.Smeared(lpFinal) && !o.Smeared(lo)) {
    lpCorr = lpFinal - 1;
  }
  for (size_t lp : {lpFinal, lpCorr}) {
    const TString set = lp == lpFinal ? "final" : "nosmear";
    for (bool byCent : {false, true}) {
      const TString dir = outDir + "/" + set + (byCent ? "_cent" : "");
      for (const char *q : {"jes", "jer"}) {
        gSystem->mkdir(dir + "/" + q, true);
      }
      for (size_t e = 0; e < etas.size(); e++) {
        std::vector<TGraphErrors *> gJes, gJer;
        std::vector<TString> titles;
        auto add = [&](const Side &s, size_t c, size_t l, Color_t col, int mk,
                       const TString &t) {
          const auto g = FitGraphs(s.resp[c][e], l, s.ptAxis, col, mk);
          gJes.push_back(g.first);
          gJer.push_back(g.second);
          titles.push_back(t);
        };
        const TString ionTitle = o.Name() + " " + o.in.collection;
        add(p, 0, lp, kBlack, 20,
            p.Name() + " " + p.in.collection + ", " + p.levels[lp].title);
        std::vector<TString> info = {"MC", etas[e].title};
        if (byCent) {
          info.push_back(ionTitle + ": " + o.levels[lo].title);
        }
        for (size_t c = byCent ? 1 : 0; c < (byCent ? cents.size() : 1); c++) {
          add(o, c, lo, colors[c], markers[c],
              byCent ? o.in.system + " " + cents[c].title
                     : ionTitle + ", " + o.levels[lo].title);
        }
        if (gJes[0]->GetN() == 0 && gJes[1]->GetN() == 0) {
          continue;
        }
        for (bool jes : {true, false}) {
          const char *q = jes ? "jes" : "jer";
          DrawFinal(jes ? gJes : gJer, titles, info, jes, p.ptAxis->GetXmax(),
                    "pp, " + o.in.system + " (5.36 TeV)",
                    Form("%s/%s/%s_%s_%s", dir.Data(), q, q, label.Data(),
                         etas[e].key.Data()));
        }
      }
    }
    if (lpCorr == lpFinal) {
      break;
    }
  }
  std::cout << "Plots in " << outDir << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  const std::string pp = GetFlag(argc, argv, "-pp");
  const std::string ion = GetFlag(argc, argv, "-ion");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string ionColl = GetFlag(argc, argv, "-ioncollection", "akCs4PF");
  const std::string ppColl = GetFlag(argc, argv, "-ppcollection");
  if (pp.empty() || ion.empty() || label.empty()) {
    std::cerr << "Usage: plotFinalCompare -pp pp.root -ion OO.root -label name"
                 " [-ioncollection akCs4PF] [-ppcollection ak4PF]"
                 " [-output dir]\n";
    return 1;
  }
  try {
    plotFinalCompare(pp, ion, label, output, ionColl, ppColl);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
