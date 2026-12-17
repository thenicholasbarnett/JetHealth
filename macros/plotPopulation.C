// USAGE
//
// Binary:
//
// ./build/bin/plotPopulation -input out.root -label 2024ppRef_MC
//   # needs a runJetHealth -population 1 output
//   # -jets PF|Calo|Gen       (default PF)
//   # -map jetvetomap|jetvetomap_all (default jetvetomap_all)
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -dataset name           (legend, ";" splits lines; default the MC
//   #                          generator or the HLT path)
//   # -output dir             (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotPopulation.C("out.root", "2024ppRef_MC")'
//
// Corrected pT of PF, calo or gen jets passing the jet ID only (not said on
// the plots), overlaid for all / veto map / event veto / map + event veto,
// with the ratio to all below. Per |eta| region and centrality class, as
// counts and normalized to unit integral, for every jet and for the leading
// jet alone (one entry per event). Calo and gen jets carry the jet ID of
// their matched PF jet (fails when unmatched, so only matched jets enter); PF
// and calo jets in MC get a "matched gen jet" curve. Into
//   <label>/<collection>/<cent>/population/<jets>/<map>/{pt,leadpt}/

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TFile.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLegend.h"
#include "TMath.h"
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

struct PopSelection {
  TString key;
  TString title;
  bool id;
  bool map;
  bool evt;
  bool match;
  bool genMatch;
  Color_t color;
  int lineStyle;
};

struct PopEtaRegion {
  double absEtaMax;
  TString key;
};

// one centrality class
void DrawPopulation(const PlotInput &in, const Region &cent,
                    const TString &label, const TString &base,
                    const TString &dataset, const TString &jets,
                    const TString &mapType) {

  // per collection: legend name, pT symbol, jet ID wording, file tag
  const bool isPF = jets == "PF";
  const bool isGen = jets == "Gen";
  TString collTitle = in.collection;
  TString ptSym = "Corr";
  TString fileTag = "";
  if (!isPF) {
    // gen jets go by the PF collection's name, the axis says gen
    if (!isGen) {
      collTitle += ", calo jets";
    }
    ptSym = isGen ? "Gen" : "Calo,Corr";
    fileTag = "_" + jets;
  }

  THnSparse *hs = in.Sparse("hs_population_" + jets);
  using P = PopulationHists;
  const int m = MapIndex(mapType);

  // every curve has the jet ID; the veto map dotted, the event veto solid,
  // both solid red
  std::vector<PopSelection> sels = {
      {"all", "all jets", true, false, false, false, false, kBlack, 1},
      {"map", "veto map", true, true, false, false, false, KlimtGreen(), 3},
      {"evt", "event veto", true, false, true, false, false, HiroshigeOrange(),
       1},
      {"map_evt", "map + event veto", true, true, true, false, false,
       KlimtRed(), 1},
  };
  // MC: gen matched at all (reco collections; gen jets are their own match)
  if (!isGen && in.isMC) {
    TH1D *g = hs->Projection(P::kPopMatchGen);
    if (g->GetBinContent(2) > 0) {
      sels.insert(sels.begin() + 1, {"genmatch", "matched gen jet", true, false,
                                     false, false, true, KlimtPink(), 3});
    }
    delete g;
  }

  const std::vector<PopEtaRegion> regions = {
      {1.6, "eta1p6"}, {2.1, "eta2p1"}, {5.2, "eta5p2"}};
  const size_t nSel = sels.size();
  const size_t nReg = regions.size();

  const TString outDir =
      PlotDir(base, label, in, cent) + "/population/" + jets + "/" + mapType;
  gSystem->mkdir(outDir + "/pt", true);
  gSystem->mkdir(outDir + "/leadpt", true);

  // pT spectra per region and selection, one pass over the filled bins
  const TAxis *ptAxis = hs->GetAxis(P::kPopPt);
  const int nPt = ptAxis->GetNbins();
  // k = 0 every jet, 1 leading jet
  const int nKind = 2;
  std::vector<std::vector<TH1D *>> hAll[nKind];
  for (int k = 0; k < nKind; k++) {
    hAll[k].assign(nReg, std::vector<TH1D *>(nSel));
    for (size_t r = 0; r < nReg; r++) {
      for (size_t s = 0; s < nSel; s++) {
        TH1D *hh = new TH1D(Form("pop_%s_%s_%s_%d", label.Data(),
                                 regions[r].key.Data(), sels[s].key.Data(), k),
                            "", nPt, ptAxis->GetXbins()->GetArray());
        hh->SetDirectory(nullptr);
        hh->Sumw2();
        hAll[k][r][s] = hh;
      }
    }
  }
  std::vector<Int_t> x(hs->GetNdimensions());
  for (Long64_t i = 0; i < hs->GetNbins(); i++) {
    const double w = hs->GetBinContent(i, x.data());
    const double e2 = hs->GetBinError2(i);
    if (!InCent(hs, P::kPopHiBin, x.data(), cent)) {
      continue;
    }
    const double absEta =
        TMath::Abs(hs->GetAxis(P::kPopEta)->GetBinCenter(x[P::kPopEta]));
    const PopFlags fl = GetPopFlags(hs, x.data(), m);
    const bool id = fl.id;
    const bool map = fl.map;
    const bool evt = fl.evt;
    const bool lead = fl.lead;
    const bool match = fl.match;
    const bool genMatch = fl.genMatch;
    for (size_t r = 0; r < nReg; r++) {
      if (absEta > regions[r].absEtaMax) {
        continue;
      }
      for (size_t s = 0; s < nSel; s++) {
        if ((sels[s].id && !id) || (sels[s].map && !map) ||
            (sels[s].evt && !evt) || (sels[s].match && !match) ||
            (sels[s].genMatch && !genMatch)) {
          continue;
        }
        for (int k = 0; k < (lead ? nKind : 1); k++) {
          TH1D *hh = hAll[k][r][s];
          hh->SetBinContent(x[P::kPopPt], hh->GetBinContent(x[P::kPopPt]) + w);
          hh->GetSumw2()->AddAt(hh->GetSumw2()->At(x[P::kPopPt]) + e2,
                                x[P::kPopPt]);
        }
      }
    }
  }

  for (int k = 0; k < nKind; k++) {
    const std::vector<std::vector<TH1D *>> &h = hAll[k];
    const TString allTitle = k ? "all leading jets" : "all jets";
    for (size_t r = 0; r < nReg; r++) {
      const double nAll = h[r][0]->Integral();
      if (nAll <= 0) {
        continue;
      }
      std::vector<double> frac(nSel);
      for (size_t s = 0; s < nSel; s++) {
        frac[s] = h[r][s]->Integral() / nAll;
      }

      for (int norm = 0; norm < 2; norm++) {

        std::vector<TH1D *> hm(nSel), hr(nSel);
        for (size_t s = 0; s < nSel; s++) {
          hm[s] = (TH1D *)h[r][s]->Clone(
              Form("%s_%s", h[r][s]->GetName(), norm ? "norm" : "counts"));
          hm[s]->SetDirectory(nullptr);
          if (norm && hm[s]->Integral() > 0) {
            hm[s]->Scale(1.0 / hm[s]->Integral());
          }
          // ratio before the bin-width division, same bins top and bottom
          hr[s] = (TH1D *)hm[s]->Clone(Form("%s_ratio", hm[s]->GetName()));
          hr[s]->SetDirectory(nullptr);
          hm[s]->Scale(1.0, "width");
          StyleH(hm[s], sels[s].color, 1);
          StyleH(hr[s], sels[s].color, 1);
          hm[s]->SetLineStyle(sels[s].lineStyle);
          hr[s]->SetLineStyle(sels[s].lineStyle);
        }
        // each selection is a subset of all jets: binomial errors on the
        // counts ratio (normalized: the same, times N_all / N_sel); all jets
        // themselves exactly 1
        for (size_t s = 1; s < nSel; s++) {
          hr[s]->Divide(h[r][s], h[r][0], 1.0, 1.0, "B");
          if (norm && frac[s] > 0) {
            hr[s]->Scale(1.0 / frac[s]);
          }
        }
        hr[0]->Divide(h[r][0], h[r][0]);
        for (int b = 0; b <= hr[0]->GetNbinsX() + 1; b++) {
          hr[0]->SetBinError(b, 0.0);
        }

        const TString cvName = Form(
            "population%s_%s_%s_%s_%s", fileTag.Data(), k ? "leadpt" : "pt",
            label.Data(), regions[r].key.Data(), norm ? "norm" : "counts");
        TwoPad cv = MakeSquareTwoPad(cvName);
        // text scale of the taller square main pad (not k, the jet-kind index)
        const double ts = SquareMainTextScale();

        // main
        cv.main->cd();
        cv.main->SetLogy();
        // x from the turn-on (the forest's jet threshold, the trigger
        // plateau) out to the last filled bin
        int firstBin = 1;
        while (firstBin < nPt && h[r][0]->GetBinContent(firstBin) <
                                     1e-2 * h[r][0]->GetMaximum()) {
          firstBin++;
        }
        double yMax = 0.0;
        double yMin = 0.0;
        int lastBin = nPt;
        for (int b = firstBin; b <= nPt; b++) {
          const double v = hm[0]->GetBinContent(b);
          if (v <= 0) {
            continue;
          }
          yMax = std::max(yMax, v);
          yMin = (yMin == 0.0) ? v : std::min(yMin, v);
          lastBin = b;
        }
        hm[0]->SetTitle("");
        hm[0]->GetXaxis()->SetRange(firstBin, lastBin);
        hm[0]->GetXaxis()->SetLabelSize(0.0);
        hm[0]->GetYaxis()->SetRangeUser(0.5 * yMin, 3.0 * yMax);
        hm[0]->GetYaxis()->SetTitle(norm ? "1/N dN/dp_{T} (GeV^{-1})"
                                         : "dN/dp_{T} (GeV^{-1})");
        hm[0]->GetYaxis()->SetTitleSize(0.045 * ts);
        hm[0]->GetYaxis()->SetTitleOffset(1.6);
        hm[0]->GetYaxis()->SetLabelSize(0.045 * ts);
        hm[0]->GetYaxis()->CenterTitle();
        hm[0]->Draw("hist");
        for (size_t s = 1; s < nSel; s++) {
          hm[s]->Draw("hist same");
        }
        hm[0]->Draw("hist same");
        for (size_t s = 0; s < nSel; s++) {
          DrawErrorBars(hm[s]);
        }

        // sample and event selection
        std::vector<TString> info = SampleLines(dataset, in, cent);
        const TString pathLine = TakePathLine(info);
        const double lineH = 0.042 * ts;
        const double legTop = pathLine.IsNull() ? 0.87 : 0.87 - lineH;
        info.push_back(collTitle);
        info.push_back(Form("|#eta^{%s}| < %.1f", isGen ? "gen" : "reco",
                            regions[r].absEtaMax));
        info.push_back("|v_{z}| < 15 cm");
        info.push_back(mapType);
        info.push_back(Form("p_{T}^{veto} = %.0f GeV", kPopVetoPt));

        DrawPathLine(cv.main, pathLine, 0.87 - 0.5 * lineH, 0.034 * ts);
        TLegend *leg = new TLegend(FrameX(cv.main, 0.45),
                                   legTop - lineH * (info.size() + nSel),
                                   FrameX(cv.main, 1.0), legTop);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextSize(0.034 * ts);
        for (const auto &line : info) {
          leg->AddEntry((TObject *)nullptr, line, "");
        }
        for (size_t s = 0; s < nSel; s++) {
          leg->AddEntry(hm[s],
                        s == 0
                            ? allTitle
                            : TString(Form("%s (%.1f%%)", sels[s].title.Data(),
                                           100.0 * frac[s])),
                        "l");
        }
        leg->Draw();
        DrawHeader(cv.main, in.header, 0.045 * ts);

        // ratio to all jets
        cv.ratio->cd();
        cv.ratio->SetGridy();
        double rLo = 1.0;
        double rHi = 1.0;
        for (size_t s = 1; s < nSel; s++) {
          // every drawn bin
          for (int b = firstBin; b <= lastBin; b++) {
            const double v = hr[s]->GetBinContent(b);
            if (v > 0) {
              rLo = std::min(rLo, v);
              rHi = std::max(rHi, v);
            }
          }
        }
        // just below the lowest curve to just above the highest (1 for
        // counts, every selection is a subset of all jets)
        const double pad = 0.08 * (rHi - rLo) + 0.005;
        TuneRatio(hr[0],
                  k ? Form("p_{T,leading}^{%s} (GeV)", ptSym.Data())
                    : Form("p_{T}^{%s} (GeV)", ptSym.Data()),
                  "/ all", rLo - pad, rHi + 0.5 * pad);
        hr[0]->GetXaxis()->SetRange(firstBin, lastBin);
        hr[0]->Draw("hist");
        for (size_t s = 1; s < nSel; s++) {
          hr[s]->Draw("hist same");
          DrawErrorBars(hr[s]);
        }

        cv.c->SaveAs(Form("%s/%s/%s.png", outDir.Data(), k ? "leadpt" : "pt",
                          cvName.Data()));
        delete cv.c;
      }
    }
  }
}

} // namespace

void plotPopulation(TString input, TString label, TString outDir = "",
                    TString dataset = "", TString jets = "PF",
                    TString mapType = "jetvetomap_all",
                    TString collection = "") {
  SetupPlotStyle();
  const PlotInput in = OpenOutput(input, collection);
  for (const Region &cent : CentRegions(in.IsPP())) {
    DrawPopulation(in, cent, label, outDir, dataset, jets, mapType);
  }
  std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
            << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotPopulation -input out.root -label name [-jets PF|Calo|Gen]"
      " [-map jetvetomap|jetvetomap_all] [-collection ak4PF]"
      " [-dataset name] [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string jets = GetFlag(argc, argv, "-jets", "PF");
  const std::string map = GetFlag(argc, argv, "-map", "jetvetomap_all");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotPopulation(input, label, output, dataset, jets, map, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
