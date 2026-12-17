// USAGE
//
// Binary:
//
// ./build/bin/plotVetoMapCompare -input out.root -label 2024ppRef_MC
//   # needs a runJetHealth -population 1 output
//   # -jets PF|Calo|Gen (default PF)
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -dataset name    (legend, ";" splits lines; default the MC generator or
//   #                   the HLT path)
//   # -output dir      (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotVetoMapCompare.C("out.root", "2024ppRef_MC")'
//
// Both veto maps on one plot: pT of jets passing the ID, then + outside the
// map, + event veto and + both (jetvetomap_all solid, jetvetomap dashed),
// ratio to the ID jets below. Per |eta| region and centrality class, every
// jet and the leading jet, as counts, into
//   <label>/<collection>/<cent>/vetomap_compare/<jets>/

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

// which flags a curve requires
struct VcSelection {
  TString key;
  bool id;
  bool map;
  bool evt;
};

const std::vector<VcSelection> &VcSelections() {
  static const std::vector<VcSelection> s = {
      {"id", true, false, false},
      {"id_map", true, true, false},
      {"id_evt", true, false, true},
      {"id_map_evt", true, true, true},
  };
  return s;
}

const std::vector<double> &VcRegions() {
  static const std::vector<double> r = {1.6, 2.1, 5.2};
  return r;
}

// [kind][region][selection], kind 0 every jet, 1 leading jet
using VcSpectra = std::vector<std::vector<std::vector<TH1D *>>>;

VcSpectra ProjectVc(const THnSparse *hs, const Region &cent, const TString &tag,
                    int m) {
  using P = PopulationHists;
  const auto &sels = VcSelections();
  const auto &regions = VcRegions();
  const TAxis *ptAxis = hs->GetAxis(P::kPopPt);
  const int nPt = ptAxis->GetNbins();
  VcSpectra out(2, std::vector<std::vector<TH1D *>>(
                       regions.size(), std::vector<TH1D *>(sels.size())));
  for (int k = 0; k < 2; k++) {
    for (size_t r = 0; r < regions.size(); r++) {
      for (size_t s = 0; s < sels.size(); s++) {
        TH1D *h = new TH1D(Form("vc_%s_%d_%zu_%zu", tag.Data(), k, r, s), "",
                           nPt, ptAxis->GetXbins()->GetArray());
        h->SetDirectory(nullptr);
        h->Sumw2();
        out[k][r][s] = h;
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
    for (size_t r = 0; r < regions.size(); r++) {
      if (absEta > regions[r]) {
        continue;
      }
      for (size_t s = 0; s < sels.size(); s++) {
        if ((sels[s].id && !id) || (sels[s].map && !map) ||
            (sels[s].evt && !evt)) {
          continue;
        }
        for (int k = 0; k < (lead ? 2 : 1); k++) {
          TH1D *h = out[k][r][s];
          h->SetBinContent(x[P::kPopPt], h->GetBinContent(x[P::kPopPt]) + w);
          h->GetSumw2()->AddAt(h->GetSumw2()->At(x[P::kPopPt]) + e2,
                               x[P::kPopPt]);
        }
      }
    }
  }
  return out;
}

// one centrality class
void DrawVetoMapCompare(const PlotInput &in, const Region &cent,
                        const TString &label, const TString &base,
                        const TString &dataset, const TString &jets) {
  const THnSparse *hs = in.Sparse("hs_population_" + jets);
  const TString outDir =
      PlotDir(base, label, in, cent) + "/vetomap_compare/" + jets;
  gSystem->mkdir(outDir, true);

  const bool isPF = jets == "PF", isGen = jets == "Gen";
  // gen jets go by the PF collection's name, the axis says gen
  const TString collTitle =
      in.collection + (isPF || isGen ? "" : ", calo jets");
  const TString ptSym = isPF ? "Corr" : isGen ? "Gen" : "Calo,Corr";

  const VcSpectra ana = ProjectVc(hs, cent, label + "_ana", 0);
  const VcSpectra all = ProjectVc(hs, cent, label + "_all", 1);
  const auto &regions = VcRegions();

  // curves: (spectra, selection index, title, color, line style)
  struct Curve {
    const VcSpectra *sp;
    size_t sel;
    TString title;
    Color_t color;
    int style;
  };
  // every curve has the ID, not said on the plot; ratios and fractions are
  // to the ID jets (kRef)
  const size_t kRef = 0;
  const std::vector<Curve> curves = {
      {&ana, kRef, "all", kBlack, 1},
      {&all, 1, "map (jetvetomap_all)", KlimtGreen(), 1},
      {&ana, 1, "map (jetvetomap)", KlimtGreen(), 2},
      {&all, 2, "event veto (jetvetomap_all)", HiroshigeOrange(), 1},
      {&ana, 2, "event veto (jetvetomap)", HiroshigeOrange(), 2},
      {&all, 3, "map + event veto (jetvetomap_all)", KlimtRed(), 1},
      {&ana, 3, "map + event veto (jetvetomap)", KlimtRed(), 2},
  };
  const size_t n = curves.size();

  for (int k = 0; k < 2; k++) {
    for (size_t r = 0; r < regions.size(); r++) {
      if (ana[k][r][kRef]->Integral() <= 0) {
        continue;
      }

      std::vector<TH1D *> hm(n), hr(n);
      for (size_t i = 0; i < n; i++) {
        TH1D *h = (*curves[i].sp)[k][r][curves[i].sel];
        hm[i] = (TH1D *)h->Clone(Form("%s_m", h->GetName()));
        hr[i] = (TH1D *)h->Clone(Form("%s_r", h->GetName()));
        hm[i]->SetDirectory(nullptr);
        hr[i]->SetDirectory(nullptr);
        hm[i]->Scale(1.0, "width");
        // subset of the ID jets: binomial errors (the reference exactly 1)
        const TH1D *ref = (*curves[i].sp)[k][r][kRef];
        hr[i]->Divide(h, ref, 1.0, 1.0, curves[i].sel == kRef ? "" : "B");
        if (curves[i].sel == kRef) {
          for (int b = 0; b <= hr[i]->GetNbinsX() + 1; b++) {
            hr[i]->SetBinError(b, 0.0);
          }
        }
        StyleH(hm[i], curves[i].color, 1);
        StyleH(hr[i], curves[i].color, 1);
        hm[i]->SetLineStyle(curves[i].style);
        hr[i]->SetLineStyle(curves[i].style);
      }
      const TString cvName =
          Form("vetomap_compare%s_%s_%s_eta%s", isPF ? "" : ("_" + jets).Data(),
               k ? "leadpt" : "pt", label.Data(),
               TString::Format("%.1f", regions[r]).ReplaceAll(".", "p").Data());
      TwoPad cv = MakeSquareTwoPad(cvName);
      // text scale of the taller square main pad (not k, the jet-kind index)
      const double ts = SquareMainTextScale();

      cv.main->cd();
      cv.main->SetLogy();
      const int nPt = hm[0]->GetNbinsX();
      // x from the turn-on (the forest's jet threshold, the trigger
      // plateau) out to the last filled bin
      const TH1D *hRef = (*curves[0].sp)[k][r][kRef];
      int firstBin = 1;
      while (firstBin < nPt &&
             hRef->GetBinContent(firstBin) < 1e-2 * hRef->GetMaximum()) {
        firstBin++;
      }
      double yMax = 0.0, yMin = 0.0;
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
      hm[0]->GetYaxis()->SetRangeUser(0.5 * yMin, 20.0 * yMax);
      hm[0]->GetYaxis()->SetTitle("dN/dp_{T} [GeV^{-1}]");
      hm[0]->GetYaxis()->SetTitleSize(0.045 * ts);
      hm[0]->GetYaxis()->SetTitleOffset(1.6);
      hm[0]->GetYaxis()->SetLabelSize(0.045 * ts);
      hm[0]->GetYaxis()->CenterTitle();
      hm[0]->Draw("hist");
      for (size_t i = 1; i < n; i++) {
        hm[i]->Draw("hist same");
      }
      hm[0]->Draw("hist same");
      for (size_t i = 0; i < n; i++) {
        DrawErrorBars(hm[i]);
      }

      std::vector<TString> info = SampleLines(dataset, in, cent);
      const TString pathLine = TakePathLine(info);
      const double lineH = 0.040 * ts;
      const double legTop = pathLine.IsNull() ? 0.87 : 0.87 - lineH;
      info.push_back(collTitle);
      info.push_back(
          Form("|#eta^{%s}| < %.1f", isGen ? "gen" : "reco", regions[r]));
      info.push_back("|v_{z}| < 15 cm");
      info.push_back(Form("p_{T}^{veto} = %.0f GeV", kPopVetoPt));
      DrawPathLine(cv.main, pathLine, 0.87 - 0.5 * lineH, 0.030 * ts);
      TLegend *leg =
          new TLegend(FrameX(cv.main, 0.28), legTop - lineH * (info.size() + n),
                      FrameX(cv.main, 1.0), legTop);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.030 * ts);
      for (const auto &line : info) {
        leg->AddEntry((TObject *)nullptr, line, "");
      }
      for (size_t i = 0; i < n; i++) {
        const double frac = (*curves[i].sp)[k][r][curves[i].sel]->Integral() /
                            (*curves[i].sp)[k][r][kRef]->Integral();
        leg->AddEntry(hm[i],
                      i == 0
                          ? TString(k ? "all leading jets" : "all jets")
                          : TString(Form("%s (%.1f%%)", curves[i].title.Data(),
                                         100.0 * frac)),
                      "l");
      }
      leg->Draw();
      DrawHeader(cv.main, in.header, 0.045 * ts);

      cv.ratio->cd();
      cv.ratio->SetGridy();
      // just below the lowest curve to just above the highest, every drawn
      // bin
      double rLo = 1.0, rHi = 1.0;
      for (size_t i = 1; i < n; i++) {
        for (int b = firstBin; b <= lastBin; b++) {
          const double v = hr[i]->GetBinContent(b);
          if (v > 0) {
            rLo = std::min(rLo, v);
            rHi = std::max(rHi, v);
          }
        }
      }
      const double pad = 0.08 * (rHi - rLo) + 0.005;
      TuneRatio(hr[0],
                k ? Form("p_{T,leading}^{%s} [GeV]", ptSym.Data())
                  : Form("p_{T}^{%s} [GeV]", ptSym.Data()),
                "/ all", rLo - pad, rHi + 0.5 * pad);
      hr[0]->GetXaxis()->SetRange(firstBin, lastBin);
      hr[0]->Draw("hist");
      for (size_t i = 1; i < n; i++) {
        hr[i]->Draw("hist same");
        DrawErrorBars(hr[i]);
      }

      cv.c->SaveAs(Form("%s/%s.png", outDir.Data(), cvName.Data()));
      delete cv.c;
    }
  }
}

} // namespace

void plotVetoMapCompare(TString input, TString label, TString outDir = "",
                        TString dataset = "", TString jets = "PF",
                        TString collection = "") {
  SetupPlotStyle();
  const PlotInput in = OpenOutput(input, collection);
  for (const Region &cent : CentRegions(in.IsPP())) {
    DrawVetoMapCompare(in, cent, label, outDir, dataset, jets);
  }
  std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
            << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotVetoMapCompare -input out.root -label name"
      " [-jets PF|Calo|Gen] [-collection ak4PF] [-dataset name]"
      " [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string jets = GetFlag(argc, argv, "-jets", "PF");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotVetoMapCompare(input, label, output, dataset, jets, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
