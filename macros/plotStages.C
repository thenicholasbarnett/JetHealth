// USAGE
//
// Binary:
//
// ./build/bin/plotStages -input out.root -label 2024ppRef_MC
//   # -collection ak4PF|akCs4PF (default the first in the file)
//   # -dataset name   (legend, ";" splits lines; default the MC generator or
//   #                  the HLT path)
//   # -inputMC mc.root  (adds the data / MC plots; -input is then data)
//   # -ptnorm x       (data / MC: both normalized to unit integral above x,
//   #                  default 20; use the trigger plateau)
//   # -output dir     (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotStages.C("out.root", "2024ppRef_MC")'
//
// Jet pT and eta after each correction level (raw, forest jtpt, L1, L1 +
// L2Rel, + L2Res in data or smeared in MC; the ones the output has), from
// hs_stages, for jets passing the selection in its title. Per centrality
// class, into <label>/<collection>/<cent>/stages/:
//   pt/      pT overlay of the levels per |eta| region
//   eta/     eta overlay, each level cut on its own pT
//   datamc/  last level, data over MC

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

struct StageSpectra {
  // [region][level] vs pT, [cut][level] vs eta
  std::vector<std::vector<TH1D *>> pt;
  std::vector<std::vector<TH1D *>> eta;
  std::vector<Level> levels;
};

// pT plots start here (below, the forest threshold and the turn-on)
constexpr double kStagePtMin = 20.0;

const std::vector<double> &StagePtCuts() {
  static const std::vector<double> c = {20.0, 50.0, 100.0, 200.0};
  return c;
}

// one pass over the filled bins
StageSpectra ProjectStages(const THnSparse *hs, const Region &cent,
                           const TString &tag) {
  using P = PopulationHists;
  const auto &regions = EtaRegions();
  const auto &cuts = StagePtCuts();
  const TAxis *etaAxis = hs->GetAxis(P::kStEta);
  const TAxis *ptAxis = hs->GetAxis(P::kStPt);
  StageSpectra out;
  out.levels = LevelsIn(hs);
  const size_t nLv = out.levels.size();
  std::vector<int> levelOf(kNLevels + 2, -1);
  out.pt.resize(regions.size());
  out.eta.resize(cuts.size());
  for (size_t s = 0; s < nLv; s++) {
    levelOf[out.levels[s].bin] = s;
    for (size_t r = 0; r < regions.size(); r++) {
      out.pt[r].push_back(
          NewH(Form("st_pt_%s_%zu_%zu", tag.Data(), r, s), ptAxis));
    }
    for (size_t c = 0; c < cuts.size(); c++) {
      out.eta[c].push_back(
          NewH(Form("st_eta_%s_%zu_%zu", tag.Data(), c, s), etaAxis));
    }
  }
  std::vector<Int_t> x(hs->GetNdimensions());
  for (Long64_t i = 0; i < hs->GetNbins(); i++) {
    const double w = hs->GetBinContent(i, x.data());
    const double e2 = hs->GetBinError2(i);
    const int s = levelOf[x[P::kStLevel]];
    const int b = x[P::kStPt], be = x[P::kStEta];
    if (s < 0 || b < 1 || b > ptAxis->GetNbins() ||
        !InCent(hs, P::kStHiBin, x.data(), cent)) {
      continue;
    }
    const double absEta = TMath::Abs(etaAxis->GetBinCenter(be));
    for (size_t r = 0; r < regions.size(); r++) {
      if (InRegion(regions[r], absEta)) {
        AddBin(out.pt[r][s], b, w, e2);
      }
    }
    for (size_t c = 0; c < cuts.size(); c++) {
      // bins fully above the cut
      if (ptAxis->GetBinLowEdge(b) >= cuts[c]) {
        AddBin(out.eta[c][s], be, w, e2);
      }
    }
  }
  return out;
}

// overlay with the ratio to the first histogram below; hists are bin counts
// (divided by bin width here when perWidth). legendPos: 0 top right, 1
// bottom middle (flat distributions), 2 bottom left (pT spectra,
// empty below the falling curves)
void DrawOverlay(std::vector<TH1D *> h, const std::vector<TString> &titles,
                 const std::vector<Color_t> &colors, std::vector<TString> info,
                 const TString &xTitle, const TString &yTitle,
                 const TString &ratioTitle, bool perWidth, bool logx,
                 int legendPos, double xLo, const TString &header,
                 const TString &path) {
  const size_t n = h.size();
  std::vector<TH1D *> hm(n), hr(n);
  for (size_t s = 0; s < n; s++) {
    hm[s] = (TH1D *)h[s]->Clone(Form("%s_main", h[s]->GetName()));
    hr[s] = (TH1D *)h[s]->Clone(Form("%s_ratio", h[s]->GetName()));
    hm[s]->SetDirectory(nullptr);
    hr[s]->SetDirectory(nullptr);
    if (perWidth) {
      hm[s]->Scale(1.0, "width");
    }
    StyleH(hm[s], colors[s], 1);
    StyleH(hr[s], colors[s], 1);
  }
  for (size_t s = n; s-- > 0;) {
    hr[s]->Divide(hr[0]);
  }

  // axis range from the filled bins of every histogram
  const int nb = hm[0]->GetNbinsX();
  int first = nb, last = 1;
  double yMax = 0.0, yMin = 0.0;
  for (size_t s = 0; s < n; s++) {
    for (int b = 1; b <= nb; b++) {
      const double v = hm[s]->GetBinContent(b);
      if (v <= 0 || hm[s]->GetXaxis()->GetBinLowEdge(b) < xLo * (1 - 1e-6)) {
        continue;
      }
      first = std::min(first, b);
      last = std::max(last, b);
      yMax = std::max(yMax, v);
      yMin = (yMin == 0.0) ? v : std::min(yMin, v);
    }
  }
  if (yMax <= 0) {
    return;
  }

  TwoPad cv = MakeSquareTwoPad(gSystem->BaseName(path));
  // text scale of the taller square main pad (not k, the jet-kind index)
  const double ts = SquareMainTextScale();
  cv.main->cd();
  cv.main->SetLogy();
  cv.main->SetLogx(logx);
  hm[0]->SetTitle("");
  hm[0]->GetXaxis()->SetRange(first, last);
  hm[0]->GetXaxis()->SetLabelSize(0.0);
  // bottom-middle legend (flat distributions): top just above the curves,
  // room below them for the legend
  double yTop = 30.0 * yMax;
  double yBottom = 0.5 * yMin;
  if (legendPos == 1) {
    yTop = 2.0 * yMax;
    yBottom = 0.1 * yMin;
  }
  // top-right legend: top raised until the curves under the legend (right of
  // its left edge) stay below its bottom row
  if (legendPos == 0) {
    const double legBottom = 0.87 - 0.042 * ts * (info.size() + n);
    const double fb = cv.main->GetBottomMargin();
    const double ft = 1.0 - cv.main->GetTopMargin();
    const double fL = (legBottom - 0.02 - fb) / (ft - fb);
    const TAxis *xa = hm[0]->GetXaxis();
    const double x0 = xa->GetBinLowEdge(first), x1 = xa->GetBinUpEdge(last);
    double yRight = 0.0;
    for (size_t s = 0; s < n; s++) {
      for (int b = first; b <= last; b++) {
        const double xc = xa->GetBinUpEdge(b);
        const double f = logx ? std::log(xc / x0) / std::log(x1 / x0)
                              : (xc - x0) / (x1 - x0);
        if (f >= 0.33) {
          yRight = std::max(yRight, hm[s]->GetBinContent(b));
        }
      }
    }
    if (yRight > yBottom && fL > 0) {
      yTop = std::max(yTop, yBottom * std::pow(yRight / yBottom, 1.0 / fL));
    }
  }
  hm[0]->GetYaxis()->SetRangeUser(yBottom, yTop);
  hm[0]->GetYaxis()->SetTitle(yTitle);
  hm[0]->GetYaxis()->SetTitleSize(0.045 * ts);
  hm[0]->GetYaxis()->SetTitleOffset(1.6);
  hm[0]->GetYaxis()->SetLabelSize(0.045 * ts);
  hm[0]->GetYaxis()->CenterTitle();
  hm[0]->Draw("hist");
  for (size_t s = 1; s < n; s++) {
    hm[s]->Draw("hist same");
  }
  for (size_t s = 0; s < n; s++) {
    DrawErrorBars(hm[s]);
  }

  const TString pathLine = TakePathLine(info);
  const double lineH = 0.042 * ts;
  const double legH = lineH * (info.size() + n);
  TLegend *leg = nullptr;
  if (legendPos == 1) {
    leg = new TLegend(FrameX(cv.main, 0.25), 0.05, FrameX(cv.main, 0.75),
                      0.05 + legH);
  } else if (legendPos == 2) {
    leg = new TLegend(FrameX(cv.main, 0.04), 0.05, FrameX(cv.main, 0.5),
                      0.05 + legH);
  } else {
    const double top = pathLine.IsNull() ? 0.87 : 0.87 - lineH;
    leg = new TLegend(FrameX(cv.main, 0.35), top - legH, FrameX(cv.main, 1.0),
                      top);
  }
  // the dataset path on its own line, at the legend's top
  DrawPathLine(cv.main, pathLine,
               legendPos == 0 ? 0.87 - 0.5 * lineH : 0.05 + legH + 0.5 * lineH,
               0.034 * ts);
  leg->SetBorderSize(0);
  leg->SetFillStyle(0);
  leg->SetTextSize(0.034 * ts);
  for (const auto &line : info) {
    leg->AddEntry((TObject *)nullptr, line, "");
  }
  for (size_t s = 0; s < n; s++) {
    leg->AddEntry(hm[s], titles[s], "l");
  }
  leg->Draw();
  DrawHeader(cv.main, header, 0.045 * ts);

  cv.ratio->cd();
  cv.ratio->SetGridy();
  cv.ratio->SetLogx(logx);
  double rLo = 1.0, rHi = 1.0;
  for (size_t s = 1; s < n; s++) {
    for (int b = first; b <= last; b++) {
      // every filled bin counts (steep spectra put the high-pT bins many
      // orders below the maximum); empty-ish tails only
      if (hm[0]->GetBinContent(b) * hm[0]->GetBinWidth(b) <
          1e-12 * h[0]->GetMaximum()) {
        continue;
      }
      const double v = hr[s]->GetBinContent(b);
      if (v > 0) {
        rLo = std::min(rLo, v);
        rHi = std::max(rHi, v);
      }
    }
  }
  rLo = std::max(rLo, 0.0);
  rHi = std::min(rHi, 3.0);
  // just below the lowest curve, just above the highest
  const double pad = 0.08 * (rHi - rLo) + 0.005;
  TuneRatio(hr[0], xTitle, ratioTitle, rLo - pad, rHi + pad);
  hr[0]->GetXaxis()->SetRange(first, last);
  if (logx) {
    hr[0]->GetXaxis()->SetMoreLogLabels();
    hr[0]->GetXaxis()->SetNoExponent();
  }
  hr[0]->Draw("hist");
  for (size_t s = 1; s < n; s++) {
    hr[s]->Draw("hist same");
    DrawErrorBars(hr[s]);
  }

  cv.c->SaveAs(path + ".png");
  delete cv.c;
}

// one centrality class; mc: nullptr = no data / MC
void DrawStages(const PlotInput &in, const PlotInput *mcIn, const Region &cent,
                const TString &label, const TString &base,
                const TString &dataset, double ptNorm) {
  THnSparse *hs = in.Sparse("hs_stages");
  const std::vector<TString> sample = SampleLines(dataset, in, cent);
  // info lines: the sample, the given lines, then the jet selection
  auto with = [&](std::vector<TString> lines) {
    lines.insert(lines.begin(), sample.begin(), sample.end());
    for (const TString &l : SelectionLines(hs)) {
      lines.push_back(l);
    }
    return lines;
  };
  const TString outDir = PlotDir(base, label, in, cent) + "/stages";
  for (const char *d : {"pt", "eta"}) {
    gSystem->mkdir(outDir + "/" + d, true);
  }

  const auto &regions = EtaRegions();
  const auto &cuts = StagePtCuts();
  const StageSpectra sp = ProjectStages(hs, cent, label + "_" + cent.key);
  std::vector<TString> titles;
  std::vector<Color_t> colors;
  for (const Level &l : sp.levels) {
    titles.push_back(l.title);
    colors.push_back(l.color);
  }

  // pT overlay per |eta| region
  for (size_t r = 0; r < regions.size(); r++) {
    DrawOverlay(sp.pt[r], titles, colors,
                with({in.collection, regions[r].title, "|v_{z}| < 15 cm"}),
                "p_{T} [GeV]", "dN/dp_{T} [GeV^{-1}]", "/ raw", true, false, 0,
                kStagePtMin, in.header,
                Form("%s/pt/stages_pt_%s_%s_%s", outDir.Data(), label.Data(),
                     regions[r].key.Data(), cent.key.Data()));
  }

  // eta overlay per pT cut, each level cut on its own pT
  for (size_t c = 0; c < cuts.size(); c++) {
    DrawOverlay(sp.eta[c], titles, colors,
                with({in.collection, Form("p_{T} > %.0f GeV", cuts[c]),
                      "|v_{z}| < 15 cm"}),
                "#eta^{reco}", "dN/d#eta^{reco}", "/ raw", true, false, 1, -6.0,
                in.header,
                Form("%s/eta/stages_eta_%s_pt%.0f_%s", outDir.Data(),
                     label.Data(), cuts[c], cent.key.Data()));
  }

  // fully corrected data over MC, shapes above ptNorm
  if (!mcIn) {
    return;
  }
  gSystem->mkdir(outDir + "/datamc", true);
  const StageSpectra mc =
      ProjectStages(mcIn->Sparse("hs_stages"), cent, label + "_mc_" + cent.key);
  // the last step of each chain, raw if there are no corrections
  auto lastLevel = [](const StageSpectra &s) {
    const size_t l = s.levels.size() - 1;
    return s.levels[l].bin == kLvForest + 1 ? (size_t)0 : l;
  };
  const size_t lD = lastLevel(sp), lM = lastLevel(mc);
  for (size_t r = 0; r < regions.size(); r++) {
    TH1D *hd = (TH1D *)sp.pt[r][lD]->Clone(Form("dm_d_%zu", r));
    TH1D *hm = (TH1D *)mc.pt[r][lM]->Clone(Form("dm_m_%zu", r));
    hd->SetDirectory(nullptr);
    hm->SetDirectory(nullptr);
    const int b0 = hd->GetXaxis()->FindBin(ptNorm * 1.0001);
    const int b1 = hd->GetNbinsX();
    // from the first bin fully above ptNorm
    const int bLo =
        hd->GetXaxis()->GetBinLowEdge(b0) < ptNorm * (1 - 1e-9) ? b0 + 1 : b0;
    for (int b = 0; b < bLo; b++) {
      for (TH1D *h : {hd, hm}) {
        h->SetBinContent(b, 0.0);
        h->SetBinError(b, 0.0);
      }
    }
    const double nd = hd->Integral(bLo, b1);
    const double nm = hm->Integral(bLo, b1);
    if (nd <= 0 || nm <= 0) {
      continue;
    }
    hd->Scale(1.0 / nd);
    hm->Scale(1.0 / nm);
    // MC first: ratio panel is data / MC
    std::vector<TString> lines = {"MC: " + MCLines(in.system)[0], in.collection,
                                  regions[r].title,
                                  Form("unit area, p_{T} > %.0f GeV",
                                       hd->GetXaxis()->GetBinLowEdge(bLo))};
    DrawOverlay({hm, hd},
                {"MC, " + mc.levels[lM].title, "Data, " + sp.levels[lD].title},
                {kBlack, KlimtRed()}, with(lines), "p_{T} [GeV]",
                "1/N dN/dp_{T} [GeV^{-1}]", "data / MC", true, true, 0,
                hd->GetXaxis()->GetBinLowEdge(bLo), in.header,
                Form("%s/datamc/stages_datamc_%s_%s_%s", outDir.Data(),
                     label.Data(), regions[r].key.Data(), cent.key.Data()));
  }
}

} // namespace

void plotStages(TString input, TString label, TString outDir = "",
                TString dataset = "", TString inputMC = "",
                double ptNorm = 20.0, TString collection = "") {
  SetupPlotStyle();
  const PlotInput in = OpenOutput(input, collection);
  PlotInput mc;
  if (!inputMC.IsNull()) {
    mc = OpenOutput(inputMC, in.collection);
    if (mc.system != in.system) {
      throw std::invalid_argument("ERROR: outputs of different systems");
    }
  }
  for (const Region &cent : CentRegions(in.IsPP())) {
    DrawStages(in, inputMC.IsNull() ? nullptr : &mc, cent, label, outDir,
               dataset, ptNorm);
  }
  std::cout << "Plots in " << PlotDir(outDir, label, in, {0, 0, "", ""})
            << "\n";
}

#ifndef __CLING__
int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotStages -input out.root -label name [-inputMC mc.root]"
      " [-ptnorm x] [-collection ak4PF] [-dataset name] [-output dir]\n";

  const std::string input = GetFlag(argc, argv, "-input");
  const std::string label = GetFlag(argc, argv, "-label");
  const std::string output = GetFlag(argc, argv, "-output");
  const std::string dataset = GetFlag(argc, argv, "-dataset");
  const std::string inputMC = GetFlag(argc, argv, "-inputMC");
  const std::string ptNorm = GetFlag(argc, argv, "-ptnorm", "20");
  const std::string collection = GetFlag(argc, argv, "-collection");
  if (input.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotStages(input, label, output, dataset, inputMC, std::stod(ptNorm),
               collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
