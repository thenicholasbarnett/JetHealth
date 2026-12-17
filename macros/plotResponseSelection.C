// USAGE
//
// Binary:
//
// ./build/bin/plotResponseSelection -input MC.root -label 2024ppRef_MC
//   # needs a runJetHealth -population 1 output
//   # -map jetvetomap|jetvetomap_all|both (default jetvetomap_all; both: the
//   #    two maps on one plot, filled markers jetvetomap_all, open
//   #    jetvetomap, under compare/)
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -dataset name  (legend, ";" splits lines; default the generator)
//   # -output dir    (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotResponseSelection.C("MC.root", "2024ppRef_MC")'
//
// JES and JER of the last correction level vs pT^gen, for gen-matched jets
// passing the jet ID (not said on the plots) / + veto map / + event veto
// (p_T^veto <= 15 GeV), ratio to all of them below. Same core fit as
// plotResponseStages. Per |eta^reco| region and centrality class, into
//   <label>/<collection>/<cent>/response_selection/<map>/{jes,jer}/

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TError.h"
#include "TString.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <exception>
#include <string>
#include <vector>

using namespace nsbsw::plotting;
using namespace nsbsw::fitting;

namespace {

// JES / JER plots start here (below, the forest's reco threshold)
constexpr double kRxPtMin = 20.0;
// points with a larger relative error are drawn but don't set the y range
constexpr double kRxRangeMaxRelErr = 0.25;

// selections on top of the jet ID: all, outside map type `map` (-1: none),
// and also passing that map's event veto
struct RxSelection {
  TString title;
  Color_t color;
  int marker;
  int map;
  bool evt;
};

// one map type (m) or both (m = -1, jetvetomap_all filled, jetvetomap open)
std::vector<RxSelection> RxSelections(int m) {
  std::vector<RxSelection> s = {
      {"all gen-matched jets", kBlack, 20, -1, false}};
  if (m >= 0) {
    s.push_back({"veto map", KlimtGreen(), 33, m, false});
    s.push_back({"veto map + event veto", KlimtRed(), 34, m, true});
    return s;
  }
  for (int k : {1, 0}) {
    const TString t = Form(" (%s)", VetoMapTypes[k]);
    s.push_back({"veto map" + t, KlimtGreen(), k ? 33 : 27, k, false});
  }
  for (int k : {1, 0}) {
    const TString t = Form(" (%s)", VetoMapTypes[k]);
    s.push_back(
        {"veto map + event veto" + t, KlimtRed(), k ? 34 : 28, k, true});
  }
  return s;
}

void RxStyle(TGraphErrors *g, const RxSelection &s) {
  g->SetMarkerStyle(s.marker);
  g->SetMarkerColor(s.color);
  g->SetLineColor(s.color);
  g->SetLineWidth(2);
  g->SetMarkerSize(s.marker == 33 || s.marker == 27 ? 1.6 : 1.1);
}

// one centrality class
void DrawResponseSelection(const PlotInput &in, const Region &cent,
                           const TString &label, const TString &base,
                           const TString &dataset, const TString &mapType) {
  using P = PopulationHists;

  THnSparse *hs = in.Sparse("hs_response_selection");
  const bool both = mapType == "both";
  const int m = both ? -1 : MapIndex(mapType);
  const TString outDir = PlotDir(base, label, in, cent) +
                         "/response_selection/" + (both ? "compare" : mapType);
  for (const char *d : {"jes", "jer"}) {
    gSystem->mkdir(outDir + "/" + d, true);
  }

  const auto &regions = EtaRegions();
  const std::vector<RxSelection> sels = RxSelections(m);
  const size_t nReg = regions.size();
  const size_t nSel = sels.size();
  const TAxis *ptAxis = hs->GetAxis(P::kSelGenPt);
  const int nPt = ptAxis->GetNbins();
  const TAxis *rAxis = hs->GetAxis(P::kSelResp);

  // responses [region][pT bin][selection], one pass over the filled bins
  std::vector<std::vector<std::vector<TH1D *>>> resp(
      nReg, std::vector<std::vector<TH1D *>>(nPt, std::vector<TH1D *>(nSel)));
  for (size_t r = 0; r < nReg; r++) {
    for (int p = 0; p < nPt; p++) {
      for (size_t s = 0; s < nSel; s++) {
        TH1D *h =
            new TH1D(Form("rx_%zu_%d_%zu", r, p, s), "", rAxis->GetNbins(),
                     rAxis->GetXmin(), rAxis->GetXmax());
        h->SetDirectory(nullptr);
        h->Sumw2();
        resp[r][p][s] = h;
      }
    }
  }
  std::vector<Int_t> x(hs->GetNdimensions());
  for (Long64_t i = 0; i < hs->GetNbins(); i++) {
    const double w = hs->GetBinContent(i, x.data());
    const double e2 = hs->GetBinError2(i);
    if (!InCent(hs, P::kSelHiBin, x.data(), cent)) {
      continue;
    }
    const double absEta =
        hs->GetAxis(P::kSelAbsEta)->GetBinCenter(x[P::kSelAbsEta]);
    const int p = x[P::kSelGenPt] - 1;
    if (p < 0 || p >= nPt) {
      continue;
    }
    // jets passing the jet ID only
    if (x[P::kSelID] != 2) {
      continue;
    }
    std::vector<bool> pass(nSel);
    for (size_t s = 0; s < nSel; s++) {
      const int k = sels[s].map;
      pass[s] =
          k < 0 ||
          (x[P::kSelOutside + k] == 2 &&
           (!sels[s].evt || VetoPasses(hs->GetAxis(P::kSelVetoPt + k),
                                       x[P::kSelVetoPt + k], kPopVetoPt)));
    }
    const int b = x[P::kSelResp];
    for (size_t r = 0; r < nReg; r++) {
      if (absEta < regions[r].lo || absEta >= regions[r].hi) {
        continue;
      }
      for (size_t s = 0; s < nSel; s++) {
        if (!pass[s]) {
          continue;
        }
        TH1D *h = resp[r][p][s];
        h->SetBinContent(b, h->GetBinContent(b) + w);
        h->GetSumw2()->AddAt(h->GetSumw2()->At(b) + e2, b);
      }
    }
  }

  const std::vector<TString> sample = SampleLines(dataset, in, cent);

  for (size_t r = 0; r < nReg; r++) {
    // fits per selection, aligned in pT^gen for the ratios
    std::vector<std::vector<GaussFit>> fit(nSel, std::vector<GaussFit>(nPt));
    for (size_t s = 0; s < nSel; s++) {
      for (int p = 0; p < nPt; p++) {
        fit[s][p] = FitIterGauss(resp[r][p][s]);
      }
    }

    for (int which = 0; which < 2; which++) {
      const bool jes = which == 0;
      std::vector<TGraphErrors *> g(nSel), gr(nSel);
      double lo = 1e9, hi = -1e9, rLo = 1.0, rHi = 1.0;
      for (size_t s = 0; s < nSel; s++) {
        g[s] = new TGraphErrors();
        gr[s] = new TGraphErrors();
        RxStyle(g[s], sels[s]);
        RxStyle(gr[s], sels[s]);
        for (int p = 0; p < nPt; p++) {
          const double pt = TMath::Sqrt(ptAxis->GetBinLowEdge(p + 1) *
                                        ptAxis->GetBinUpEdge(p + 1));
          const GaussFit &f = fit[s][p];
          // one filled bin fits perfectly
          if (pt < kRxPtMin || !f.ok || f.mean <= 0 || f.meanErr <= 0) {
            continue;
          }
          const double v = jes ? f.mean : f.Resolution();
          const double e = jes ? f.meanErr : f.ResolutionErr();
          const int n = g[s]->GetN();
          g[s]->SetPoint(n, pt, v);
          g[s]->SetPointError(n, 0, e);
          const bool inRange = e < kRxRangeMaxRelErr * v;
          if (inRange) {
            lo = std::min(lo, v);
            hi = std::max(hi, v);
          }
          // ratio to all gen-matched jets; the selected jets are a subset,
          // so the error is shown for the selected curve alone
          const GaussFit &f0 = fit[0][p];
          if (s == 0 || !f0.ok || f0.mean <= 0) {
            continue;
          }
          const double v0 = jes ? f0.mean : f0.Resolution();
          const int nr = gr[s]->GetN();
          gr[s]->SetPoint(nr, pt, v / v0);
          gr[s]->SetPointError(nr, 0, e / v0);
          if (inRange) {
            rLo = std::min(rLo, v / v0);
            rHi = std::max(rHi, v / v0);
          }
        }
      }
      if (hi < lo) {
        continue;
      }

      const TString name =
          Form("response_selection_%s_%s_%s_%s_%s", jes ? "jes" : "jer",
               label.Data(), (both ? TString("compare") : mapType).Data(),
               regions[r].key.Data(), cent.key.Data());
      TwoPad cv = MakeSquareTwoPad(name);
      const double ts = SquareMainTextScale();

      // x out to the last point's bin (40 log bins: upper edge ~1.07 x the
      // geometric center)
      double xHi = kRxPtMin;
      for (size_t s = 0; s < nSel; s++) {
        for (int i = 0; i < g[s]->GetN(); i++) {
          xHi = std::max(xHi, 1.07 * g[s]->GetX()[i]);
        }
      }
      xHi = std::min(xHi, ptAxis->GetXmax());

      // legend geometry first: the y range leaves just enough room above the
      // points under it
      std::vector<TString> info = sample;
      info.push_back(in.collection);
      info.push_back(regions[r].title);
      // the correction level
      info.push_back(hs->GetTitle());
      if (!both) {
        info.push_back(mapType);
      }
      info.push_back(Form("p_{T}^{veto} = %.0f GeV", kPopVetoPt));
      const double row = 0.036 * ts;
      const double legH = row * (info.size() + nSel);
      double legY = 0.88 - legH;
      const double legX = 0.30;

      cv.main->cd();
      cv.main->SetLogx();
      TH1D *frame = new TH1D(name + "_frame", "", 1, kRxPtMin, xHi);
      frame->SetDirectory(nullptr);
      // bottom just below the points; top so the highest point under the
      // legend (in-range points, with their error) clears its bottom row
      const double span = std::max(hi - lo, 1e-3);
      const double yLo =
          jes ? std::min(0.998, lo - 0.08 * span) : lo - 0.08 * span;
      // in-range points under the legend's text (it ends ~3/4 across the
      // frame), with their errors
      double yUnderMax = lo, yUnderMin = hi;
      for (size_t s = 0; s < nSel; s++) {
        for (int i = 0; i < g[s]->GetN(); i++) {
          const double x = g[s]->GetX()[i], v = g[s]->GetY()[i];
          const double e = g[s]->GetEY()[i];
          const double f = std::log(x / kRxPtMin) / std::log(xHi / kRxPtMin);
          if (f < legX - 0.05 || f > (both ? 0.92 : 0.75) ||
              e >= kRxRangeMaxRelErr * v) {
            continue;
          }
          yUnderMax = std::max(yUnderMax, v + e);
          yUnderMin = std::min(yUnderMin, v - e);
        }
      }
      const double fb = cv.main->GetBottomMargin();
      const double ft = 1.0 - cv.main->GetTopMargin();
      // frame fractions of the legend's bottom (top placement) and top
      // (bottom placement)
      const double fTop = (legY - 0.01 - fb) / (ft - fb);
      const double legYBottom = fb + 0.02;
      const double fBottom = (legYBottom + legH + 0.01 - fb) / (ft - fb);
      // JES: 0.998 to 1.01 (a 1% non-closure bound), wider only when a point
      // sits outside; legend on top or at the bottom, whichever clears the
      // points, else on top with the range raised. JER: legend on top, range
      // raised to clear it
      double yHi = std::max(jes ? 1.01 : hi + 0.08 * span, hi + 0.08 * span);
      const bool topFits = yLo + fTop * (yHi - yLo) >= yUnderMax;
      const bool bottomFits = yLo + fBottom * (yHi - yLo) <= yUnderMin;
      if (jes && !topFits && bottomFits) {
        legY = legYBottom;
      } else if (!topFits) {
        yHi = yLo + (yUnderMax - yLo) / fTop;
      }
      frame->GetYaxis()->SetRangeUser(yLo, yHi);
      frame->GetXaxis()->SetLabelSize(0.0);
      frame->GetYaxis()->SetTitle(
          jes ? "#LTp_{T} / p_{T}^{gen}#GT"
              : "JER = #sigma / #LTp_{T} / p_{T}^{gen}#GT");
      frame->GetYaxis()->SetTitleSize(0.045 * ts);
      // JES tick labels carry four digits (1.005)
      frame->GetYaxis()->SetTitleOffset(jes ? 2.0 : 1.6);
      frame->GetYaxis()->SetLabelSize(0.045 * ts);
      frame->GetYaxis()->CenterTitle();
      frame->Draw("AXIS");
      if (jes) {
        TLine l;
        l.SetLineStyle(2);
        l.SetLineColor(kGray + 2);
        l.DrawLine(kRxPtMin, 1, xHi, 1);
      }
      for (size_t s = 0; s < nSel; s++) {
        g[s]->Draw("P SAME");
      }

      TLegend *leg = new TLegend(FrameX(cv.main, legX), legY,
                                 FrameX(cv.main, 1.0), legY + legH);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextFont(42);
      leg->SetTextSize(0.030 * ts);
      for (const auto &line : info) {
        leg->AddEntry((TObject *)nullptr, line, "");
      }
      for (size_t s = 0; s < nSel; s++) {
        leg->AddEntry(g[s], sels[s].title, "p");
      }
      leg->Draw();
      DrawHeader(cv.main, in.header, 0.045 * ts);

      cv.ratio->cd();
      cv.ratio->SetLogx();
      cv.ratio->SetGridy();
      TH1D *rframe = new TH1D(name + "_rframe", "", 1, kRxPtMin, xHi);
      rframe->SetDirectory(nullptr);
      const double rPad = 0.1 * (rHi - rLo) + 0.002;
      TuneRatio(rframe, "p_{T}^{gen} [GeV]", "/ all", rLo - rPad, rHi + rPad);
      rframe->GetXaxis()->SetMoreLogLabels();
      rframe->GetXaxis()->SetNoExponent();
      rframe->Draw("AXIS");
      TLine l1;
      l1.SetLineStyle(2);
      l1.SetLineColor(kGray + 2);
      l1.DrawLine(kRxPtMin, 1, xHi, 1);
      for (size_t s = 1; s < nSel; s++) {
        gr[s]->Draw("P SAME");
      }

      cv.c->SaveAs(Form("%s/%s/%s.png", outDir.Data(), jes ? "jes" : "jer",
                        name.Data()));
      delete cv.c;
    }
  }
}

} // namespace

void plotResponseSelection(TString input, TString label, TString outDir = "",
                           TString dataset = "",
                           TString mapType = "jetvetomap_all",
                           TString collection = "") {
  SetupPlotStyle();
  // fits of sparse bins
  gErrorIgnoreLevel = kError;
  const PlotInput in = OpenOutput(input, collection);
  for (const Region &cent : CentRegions(in.IsPP())) {
    DrawResponseSelection(in, cent, label, outDir, dataset, mapType);
  }
  std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
            << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotResponseSelection -input MC.root -label name"
      " [-map jetvetomap|jetvetomap_all|both] [-collection ak4PF]"
      " [-dataset name] [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string map = GetFlag(argc, argv, "-map", "jetvetomap_all");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotResponseSelection(input, label, output, dataset, map, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
