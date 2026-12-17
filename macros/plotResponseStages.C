// USAGE
//
// Binary:
//
// ./build/bin/plotResponseStages -input MC.root -label 2024ppRef_MC
//   # -collection ak4PF|akCs4PF (default every one in the file)
//   # -dataset name  (legend, ";" splits lines; default the generator)
//   # -output dir    (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotResponseStages.C("MC.root", "2024ppRef_MC")'
//
// JES and JER vs pT^gen after each correction level (raw, forest jtpt, L1,
// L1 + L2Rel, + smeared; the ones the output has), from hs_response_stages.
// JES = mean and JER = sigma / mean of a Gaussian fit to the response core
// (mean +- 1.5 sigma, nsbsw FitIterGauss). Per |eta^reco| region and
// centrality class, into <label>/<collection>/<cent>/response_stages/:
//   jes/  jer/   all levels vs pT^gen
//   dist/        response distributions for a few pT^gen bins
//   jes_final/  jer_final/  the last level alone (every correction the output
//                has), tight y range; jes_final also as a table (.txt) of
//                (JES - 1) in %, JER in %, per pT^gen bin
// Ion outputs also get every centrality class on one plot, per level, in
// <label>/<collection>/response_stages_cent/{jes,jer}/, the last level also
// with the tight y range in {jes_final,jer_final}/

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TCanvas.h"
#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TMultiGraph.h"
#include "TString.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"
#include "plotting/Response.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <exception>
#include <string>
#include <vector>

using namespace nsbsw::plotting;
using namespace nsbsw::fitting;

namespace {

// pT^gen bins (low edges) shown as distributions
const std::vector<double> &RsDistPt() {
  static const std::vector<double> p = {30.0, 100.0, 300.0};
  return p;
}

void DrawCollection(const PlotInput &in, const TString &label,
                    const TString &base, const TString &dataset) {
  using P = PopulationHists;
  THnSparse *hs = in.Sparse("hs_response_stages");
  const auto &cents = CentRegions(in.IsPP());
  const auto &regions = EtaRegions();
  const std::vector<Level> levels = LevelsIn(hs);
  const size_t nLv = levels.size();
  const TAxis *ptAxis = hs->GetAxis(P::kRSGenPt);
  const StageResp all = ReadResp(hs, cents, levels);
  std::vector<TString> titles;
  for (const Level &l : levels) {
    titles.push_back(l.title);
  }
  // [cent][eta][level]
  std::vector<
      std::vector<std::vector<std::pair<TGraphErrors *, TGraphErrors *>>>>
      fits(cents.size());

  for (size_t ic = 0; ic < cents.size(); ic++) {
    const Region &cent = cents[ic];
    const TString outDir = PlotDir(base, label, in, cent) + "/response_stages";
    for (const char *d : {"jes", "jer", "jes_final", "jer_final", "dist"}) {
      gSystem->mkdir(outDir + "/" + d, true);
    }
    const std::vector<TString> sample = SampleLines(dataset, in, cent);
    auto info = [&](const std::vector<TString> &extra) {
      std::vector<TString> lines = sample;
      lines.push_back(in.collection);
      lines.insert(lines.end(), extra.begin(), extra.end());
      for (const TString &l : SelectionLines(hs)) {
        lines.push_back(l);
      }
      return lines;
    };

    fits[ic].resize(regions.size());
    for (size_t r = 0; r < regions.size(); r++) {
      const auto &resp = all[ic][r];
      std::vector<TGraphErrors *> gJes, gJer;
      for (size_t s = 0; s < nLv; s++) {
        fits[ic][r].push_back(
            FitGraphs(resp, s, ptAxis, levels[s].color, levels[s].marker));
        gJes.push_back(fits[ic][r][s].first);
        gJer.push_back(fits[ic][r][s].second);
      }
      {
        const size_t l = FinalLevel(levels);
        const std::vector<TString> lines =
            info({regions[r].title, levels[l].title});
        const TString tail = Form("%s_%s_%s", label.Data(),
                                  regions[r].key.Data(), cent.key.Data());
        DrawFinal({gJes[l]}, {}, lines, true, ptAxis->GetXmax(), in.header,
                  outDir + "/jes_final/response_jes_final_" + tail);
        DrawFinal({gJer[l]}, {}, lines, false, ptAxis->GetXmax(), in.header,
                  outDir + "/jer_final/response_jer_final_" + tail);
        if (gJes[l]->GetN()) {
          WriteFinal(gJes[l], gJer[l], ptAxis,
                     label + ", " + in.collection + ", " + regions[r].key +
                         ", " + cent.key + ", " + levels[l].title,
                     outDir + "/jes_final/response_final_" + tail);
        }
      }
      for (bool jes : {true, false}) {
        const char *q = jes ? "jes" : "jer";
        DrawGraphs(jes ? gJes : gJer, titles, info({regions[r].title}), jes,
                   ptAxis->GetXmax(), in.header,
                   Form("%s/%s/response_%s_%s_%s_%s", outDir.Data(), q, q,
                        label.Data(), regions[r].key.Data(), cent.key.Data()));
      }

      // response distributions for a few pT^gen bins
      for (double ptLo : RsDistPt()) {
        const int p = ptAxis->FindBin(ptLo * 1.0001) - 1;
        if (p < 0 || p >= ptAxis->GetNbins()) {
          continue;
        }
        std::vector<TH1D *> h(nLv);
        double yMax = 0;
        for (size_t s = 0; s < nLv; s++) {
          h[s] = (TH1D *)resp[p][s]->Clone(Form("%s_n", resp[p][s]->GetName()));
          if (h[s]->Integral() > 0) {
            h[s]->Scale(1.0 / h[s]->Integral(), "width");
          }
          StyleH(h[s], levels[s].color, 1);
          yMax = std::max(yMax, h[s]->GetMaximum());
        }
        if (yMax <= 0) {
          continue;
        }
        const TString name =
            Form("response_dist_%s_%s_%s_ptgen%.0f_%.0f", label.Data(),
                 regions[r].key.Data(), cent.key.Data(),
                 ptAxis->GetBinLowEdge(p + 1), ptAxis->GetBinUpEdge(p + 1));
        TCanvas *c = MakeSquareCanvas(name);
        h[0]->SetTitle("");
        const double xLo = 0.2, xHi = 1.8;
        h[0]->GetXaxis()->SetRangeUser(xLo, xHi);
        // legends sit in the top corners; the top is raised until no curve
        // reaches into either legend's x range
        const double nInfo = sample.size() + 5;
        auto need = [&](double ndcLo, double ndcHi, double rows) {
          const double a = xLo + (ndcLo - 0.14) / 0.80 * (xHi - xLo);
          const double b = xLo + (ndcHi - 0.14) / 0.80 * (xHi - xLo);
          double v = 0;
          for (size_t s = 0; s < nLv; s++) {
            for (int i = h[s]->FindBin(a); i <= h[s]->FindBin(b); i++) {
              v = std::max(v, h[s]->GetBinContent(i));
            }
          }
          // legend bottom as a fraction of the frame height, small gap
          const double f = (0.89 - 0.034 * rows - 0.12) / 0.80 - 0.02;
          return v / f;
        };
        const double yTop = std::max(
            {1.3 * yMax, need(0.16, 0.48, nInfo), need(0.57, 0.93, nLv)});
        h[0]->GetYaxis()->SetRangeUser(0, yTop);
        h[0]->GetXaxis()->SetTitle("p_{T} / p_{T}^{gen}");
        h[0]->GetYaxis()->SetTitle("1/N dN/d(p_{T} / p_{T}^{gen})");
        for (TAxis *a : {h[0]->GetXaxis(), h[0]->GetYaxis()}) {
          a->CenterTitle();
          a->SetTitleSize(0.04);
          a->SetLabelSize(0.035);
        }
        h[0]->GetXaxis()->SetTitleOffset(1.3);
        h[0]->GetYaxis()->SetTitleOffset(1.6);
        h[0]->Draw("hist");
        for (size_t s = 1; s < nLv; s++) {
          h[s]->Draw("hist same");
        }
        std::vector<TString> lines =
            info({regions[r].title, Form("%.0f < p_{T}^{gen} < %.0f GeV",
                                         ptAxis->GetBinLowEdge(p + 1),
                                         ptAxis->GetBinUpEdge(p + 1))});
        TLegend *leg = InfoLegend(0.16, 0.89, 0.48, 0.034, 0.028, lines, 0);
        leg->Draw();
        TLegend *legStages =
            InfoLegend(0.57, 0.89, 0.93, 0.034, 0.028, {}, nLv);
        for (size_t s = 0; s < nLv; s++) {
          legStages->AddEntry(h[s], titles[s], "l");
        }
        legStages->Draw();
        DrawHeader(c, in.header, 0.035, 0.935);
        c->SaveAs(Form("%s/dist/%s.png", outDir.Data(), name.Data()));
        delete c;
      }
    }
  }

  // one level, every centrality class
  if (cents.size() < 2) {
    return;
  }
  const std::vector<Color_t> colors = {
      kBlack,       KlimtRed(),  HiroshigeOrange(),
      KlimtGreen(), KlimtBlue(), KlimtPurple()};
  const std::vector<int> markers = {24, 20, 21, 33, 34, 25};
  const TString outDir =
      PlotDir(base, label, in, {0, 0, "", ""}) + "response_stages_cent";
  for (const char *d : {"jes", "jer", "jes_final", "jer_final"}) {
    gSystem->mkdir(outDir + "/" + d, true);
  }
  for (size_t s = 0; s < nLv; s++) {
    for (size_t r = 0; r < regions.size(); r++) {
      std::vector<TString> lines = SampleLines(dataset, in, cents[0]);
      // the curves say the centrality
      lines.pop_back();
      lines.push_back(in.collection);
      lines.push_back(regions[r].title);
      for (const TString &l : SelectionLines(hs)) {
        lines.push_back(l);
      }
      lines.push_back(levels[s].title);
      for (bool jes : {true, false}) {
        std::vector<TGraphErrors *> g;
        std::vector<TString> t;
        for (size_t c = 0; c < cents.size(); c++) {
          auto *gr =
              (TGraphErrors *)(jes ? fits[c][r][s].first : fits[c][r][s].second)
                  ->Clone();
          gr->SetMarkerColor(colors[c]);
          gr->SetLineColor(colors[c]);
          gr->SetMarkerStyle(markers[c]);
          gr->SetMarkerSize(markers[c] == 33 ? 1.6 : 1.1);
          g.push_back(gr);
          t.push_back(cents[c].title);
        }
        const char *q = jes ? "jes" : "jer";
        TString lv = levels[s].title;
        lv.ReplaceAll(" + ", "_").ReplaceAll(" ", "_");
        if (s == FinalLevel(levels)) {
          DrawFinal(g, t, lines, jes, ptAxis->GetXmax(), in.header,
                    Form("%s/%s_final/response_%s_final_%s_%s", outDir.Data(),
                         q, q, label.Data(), regions[r].key.Data()));
        }
        DrawGraphs(g, t, lines, jes, ptAxis->GetXmax(), in.header,
                   Form("%s/%s/response_%s_%s_%s_%s", outDir.Data(), q, q,
                        label.Data(), regions[r].key.Data(), lv.Data()));
      }
    }
  }
}

} // namespace

void plotResponseStages(TString input, TString label, TString outDir = "",
                        TString dataset = "", TString collection = "") {
  SetupPlotStyle();
  // fits of sparse bins
  gErrorIgnoreLevel = kError;
  std::vector<TString> colls = {collection};
  if (collection.IsNull()) {
    colls = CollectionsIn(input);
  }
  for (const TString &c : colls) {
    const PlotInput in = OpenOutput(input, c);
    DrawCollection(in, label, outDir, dataset);
    std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
              << "\n";
  }
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotResponseStages -input MC.root -label name"
      " [-collection ak4PF] [-dataset name] [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotResponseStages(input, label, output, dataset, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
