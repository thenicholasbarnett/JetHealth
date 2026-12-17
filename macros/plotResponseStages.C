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
// Ion outputs also get every centrality class on one plot, per level, in
// <label>/<collection>/response_stages_cent/{jes,jer}/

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
constexpr double kRsPtMin = 20.0;

// pT^gen bins (low edges) shown as distributions
const std::vector<double> &RsDistPt() {
  static const std::vector<double> p = {30.0, 100.0, 300.0};
  return p;
}

// [cent][eta][pT^gen bin][level]
using StageResp = std::vector<std::vector<std::vector<std::vector<TH1D *>>>>;

// one pass over the filled bins
StageResp ReadResp(const THnSparse *hs, const std::vector<Region> &cents,
                   const std::vector<Level> &levels) {
  using P = PopulationHists;
  const auto &etas = EtaRegions();
  const int nPt = hs->GetAxis(P::kRSGenPt)->GetNbins();
  std::vector<int> levelOf(kNLevels + 2, -1);
  for (size_t s = 0; s < levels.size(); s++) {
    levelOf[levels[s].bin] = s;
  }
  StageResp resp(cents.size());
  for (size_t c = 0; c < cents.size(); c++) {
    resp[c].resize(etas.size());
    for (size_t e = 0; e < etas.size(); e++) {
      resp[c][e].resize(nPt);
      for (int p = 0; p < nPt; p++) {
        for (size_t s = 0; s < levels.size(); s++) {
          resp[c][e][p].push_back(NewH(Form("rs_%zu_%zu_%d_%zu", c, e, p, s),
                                       hs->GetAxis(P::kRSResp)));
        }
      }
    }
  }
  std::vector<Int_t> x(hs->GetNdimensions());
  for (Long64_t i = 0; i < hs->GetNbins(); i++) {
    const double w = hs->GetBinContent(i, x.data());
    const double e2 = hs->GetBinError2(i);
    const int s = levelOf[x[P::kRSLevel]];
    const int p = x[P::kRSGenPt] - 1;
    if (s < 0 || p < 0 || p >= nPt) {
      continue;
    }
    const double absEta =
        hs->GetAxis(P::kRSAbsEta)->GetBinCenter(x[P::kRSAbsEta]);
    for (size_t c = 0; c < cents.size(); c++) {
      if (!InCent(hs, P::kRSHiBin, x.data(), cents[c])) {
        continue;
      }
      for (size_t e = 0; e < etas.size(); e++) {
        if (InRegion(etas[e], absEta)) {
          AddBin(resp[c][e][p][s], x[P::kRSResp], w, e2);
        }
      }
    }
  }
  return resp;
}

// JES and JER vs pT^gen of one level
std::pair<TGraphErrors *, TGraphErrors *>
FitGraphs(const std::vector<std::vector<TH1D *>> &resp, size_t level,
          const TAxis *ptAxis, Color_t color, int marker) {
  auto *gJes = new TGraphErrors(), *gJer = new TGraphErrors();
  for (size_t p = 0; p < resp.size(); p++) {
    const double pt =
        TMath::Sqrt(ptAxis->GetBinLowEdge(p + 1) * ptAxis->GetBinUpEdge(p + 1));
    if (pt < kRsPtMin) {
      continue;
    }
    const GaussFit f = FitIterGauss(resp[p][level]);
    // one filled bin fits perfectly
    if (!f.ok || f.mean <= 0 || f.meanErr <= 0) {
      continue;
    }
    const int n = gJes->GetN();
    gJes->SetPoint(n, pt, f.mean);
    gJes->SetPointError(n, 0, f.meanErr);
    gJer->SetPoint(n, pt, f.Resolution());
    gJer->SetPointError(n, 0, f.ResolutionErr());
  }
  for (TGraphErrors *g : {gJes, gJer}) {
    g->SetMarkerStyle(marker);
    g->SetMarkerColor(color);
    g->SetLineColor(color);
    g->SetLineWidth(2);
    g->SetMarkerSize(marker == 33 ? 1.6 : 1.1);
  }
  return {gJes, gJer};
}

// JES or JER graphs on one square pad, legend (info lines, then the graphs)
// top right in the room left above the points
void DrawGraphs(const std::vector<TGraphErrors *> &g,
                const std::vector<TString> &titles,
                const std::vector<TString> &info, bool jes, double xHi,
                const TString &header, const TString &path) {
  double lo = 1e9, hi = -1e9;
  for (const TGraphErrors *gr : g) {
    for (int i = 0; i < gr->GetN(); i++) {
      // badly measured points are drawn but don't set the range
      if (gr->GetEY()[i] > 0.25 * gr->GetY()[i]) {
        continue;
      }
      lo = std::min(lo, gr->GetY()[i] - gr->GetEY()[i]);
      hi = std::max(hi, gr->GetY()[i] + gr->GetEY()[i]);
    }
  }
  if (hi < lo) {
    return;
  }
  const TString name = gSystem->BaseName(path);
  TCanvas *c = MakeSquareCanvas(name);
  c->SetLogx();
  TH1D *frame = new TH1D(name + "_frame", "", 1, kRsPtMin, xHi);
  frame->SetDirectory(nullptr);
  const double row = 0.034, legH = row * (info.size() + g.size());
  // points end below the legend
  const double fPts = (0.88 - legH - 0.12) / 0.80;
  const double span = std::max(hi - lo, 0.01);
  const double yLo = lo - 0.1 * span;
  frame->GetYaxis()->SetRangeUser(yLo, yLo + 1.15 * span / fPts);
  TuneSingle(frame, "p_{T}^{gen} [GeV]",
             jes ? "JES = #LTp_{T} / p_{T}^{gen}#GT"
                 : "JER = #sigma / #LTp_{T} / p_{T}^{gen}#GT");
  frame->GetXaxis()->SetMoreLogLabels();
  frame->GetXaxis()->SetNoExponent();
  frame->Draw("AXIS");
  if (jes) {
    DrawRefLine(kRsPtMin, xHi, 1.0, kGray + 2);
  }
  for (TGraphErrors *gr : g) {
    gr->Draw("P SAME");
  }
  TLegend *leg = InfoLegend(0.40, 0.89, 0.93, row, 0.028, info, g.size());
  for (size_t s = 0; s < g.size(); s++) {
    leg->AddEntry(g[s], titles[s], "p");
  }
  leg->Draw();
  DrawHeader(c, header, 0.035, 0.935);
  c->SaveAs(path + ".png");
  delete c;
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
    for (const char *d : {"jes", "jer", "dist"}) {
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
  for (const char *d : {"jes", "jer"}) {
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
