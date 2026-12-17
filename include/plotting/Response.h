#ifndef JETHEALTH_RESPONSE_H
#define JETHEALTH_RESPONSE_H

// JES and JER vs pT^gen from hs_response_stages, shared by plotResponseStages
// and plotFinalCompare

#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TString.h"
#include "TSystem.h"

#include "nsbsw/fitting/GaussFits.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Population.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <utility>
#include <vector>

using namespace nsbsw::plotting;
using namespace nsbsw::fitting;

// JES / JER plots start here (below, the forest's reco threshold)
constexpr double kRsPtMin = 20.0;
// the final JES / JER start above its turn-on
constexpr double kFinalPtMin = 28.0;

// [cent][eta][pT^gen bin][level]
using StageResp = std::vector<std::vector<std::vector<std::vector<TH1D *>>>>;

// one pass over the filled bins
inline StageResp ReadResp(const THnSparse *hs, const std::vector<Region> &cents,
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
inline std::pair<TGraphErrors *, TGraphErrors *>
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
inline void DrawGraphs(const std::vector<TGraphErrors *> &g,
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
  TuneSingle(frame, "p_{T}^{gen} (GeV)",
             jes ? "#LTp_{T} / p_{T}^{gen}#GT"
                 : "#sigma / #LTp_{T} / p_{T}^{gen}#GT");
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

// last step of the correction chain, the forest's jtpt isn't one
inline size_t FinalLevel(const std::vector<Level> &levels) {
  size_t l = levels.size() - 1;
  while (l > 0 && levels[l].bin == kLvForest + 1) {
    l--;
  }
  return l;
}

// JES or JER of the final pT, y range just around the points. JES: symmetric
// around 1, guides at every 0.5% (thin) and 1%, info lines above or below the
// points, wherever there's room
inline void DrawFinal(const std::vector<TGraphErrors *> &g,
                      const std::vector<TString> &titles,
                      const std::vector<TString> &info, bool jes, double xHi,
                      const TString &header, const TString &path) {
  double lo = 1e9, hi = -1e9, lastX = kFinalPtMin;
  for (const TGraphErrors *gr : g) {
    for (int i = 0; i < gr->GetN(); i++) {
      const double v = gr->GetY()[i], e = gr->GetEY()[i];
      // badly measured points don't set the range
      if (gr->GetX()[i] < kFinalPtMin || e > (jes ? 0.01 : 0.1 * v)) {
        continue;
      }
      lo = std::min(lo, v - e);
      hi = std::max(hi, v + e);
      lastX = std::max(lastX, gr->GetX()[i]);
    }
  }
  if (hi < lo) {
    return;
  }
  xHi = std::min(xHi, 1.15 * lastX);
  const int nEntries = g.size() > 1 ? g.size() : 0;
  const double row = 0.034, legH = row * (info.size() + nEntries);
  // frame fraction the info lines take, with a gap
  const double fLeg = (legH + 0.03) / 0.80;
  double yLo, yHi;
  bool top = true;
  if (jes) {
    const double up = std::max(hi - 1, 0.0), dn = std::max(1 - lo, 0.0);
    top = up <= dn;
    // the points stay out of the info lines' part, at least +- 1%
    const double near = std::max(up, dn), far = std::min(up, dn);
    const double d = std::max(
        {0.01, 1.08 * near, 1.08 * far / std::max(1 - 2 * fLeg, 0.01)});
    yLo = 1 - d;
    yHi = 1 + d;
    // points on both sides of 1: room for the info lines on one side only
    const double m = 0.04 * std::max(up + dn, 0.01);
    const double pLo = 1 - std::max(dn, 0.003) - m;
    const double pHi = 1 + std::max(up, 0.003) + m;
    const double span = (pHi - pLo) / (1 - fLeg);
    if (span < 2 * d) {
      yLo = top ? pLo : pHi - span;
      yHi = top ? pLo + span : pHi;
    }
  } else {
    const double span = std::max(hi - lo, 0.005);
    yLo = lo - 0.06 * span;
    yHi = hi + 0.06 * span;
    // JER falls with pT, the top right is free unless the points under the
    // info lines say otherwise
    const double legLeft = kFinalPtMin * std::pow(xHi / kFinalPtMin, 0.45);
    double under = lo;
    for (const TGraphErrors *gr : g) {
      for (int i = 0; i < gr->GetN(); i++) {
        if (gr->GetX()[i] > legLeft) {
          under = std::max(under, std::min(gr->GetY()[i], hi));
        }
      }
    }
    yHi = std::max(yHi, yLo + (under - yLo) / (1 - fLeg));
  }

  const TString name = gSystem->BaseName(path);
  TCanvas *c = MakeSquareCanvas(name);
  c->SetLogx();
  TH1D *frame = new TH1D(name + "_frame", "", 1, kFinalPtMin, xHi);
  frame->SetDirectory(nullptr);
  frame->GetYaxis()->SetRangeUser(yLo, yHi);
  TuneSingle(frame, "p_{T}^{gen} (GeV)",
             jes ? "#LTp_{T} / p_{T}^{gen}#GT"
                 : "#sigma / #LTp_{T} / p_{T}^{gen}#GT");
  frame->GetXaxis()->SetMoreLogLabels();
  frame->GetXaxis()->SetNoExponent();
  frame->GetYaxis()->SetTitleOffset(1.65);
  frame->Draw("AXIS");
  if (jes) {
    DrawRefLine(kFinalPtMin, xHi, 1.0, kBlack);
    TLine l;
    l.SetLineStyle(3);
    for (int k = 1; k * 0.005 < yHi - 1 && k <= 4; k++) {
      l.SetLineWidth(k % 2 ? 1 : 2);
      for (double y : {1 - k * 0.005, 1 + k * 0.005}) {
        l.DrawLine(kFinalPtMin, y, xHi, y);
      }
    }
  }
  for (TGraphErrors *gr : g) {
    gr->Draw("P SAME");
  }
  TLegend *leg =
      InfoLegend(jes ? (nEntries ? 0.30 : 0.36) : 0.44,
                 top ? 0.90 : 0.14 + legH, 0.93, row, 0.028, info, nEntries);
  // over the guides
  leg->SetFillStyle(1001);
  leg->SetFillColor(kWhite);
  for (int s = 0; s < nEntries; s++) {
    leg->AddEntry(g[s], titles[s], "p");
  }
  leg->Draw();
  DrawHeader(c, header, 0.035, 0.935);
  c->SaveAs(path + ".png");
  delete c;
}

// the final JES and JER as numbers
inline void WriteFinal(const TGraphErrors *jes, const TGraphErrors *jer,
                       const TAxis *ptAxis, const TString &title,
                       const TString &path) {
  FILE *f = std::fopen(path + ".txt", "w");
  if (!f) {
    throw std::runtime_error(
        Form("ERROR: could not create %s.txt", path.Data()));
  }
  std::fprintf(f, "# %s\n", title.Data());
  std::fprintf(f, "# pTgen lo, hi (GeV), JES - 1 (%%), error, JER (%%), "
                  "error\n");
  for (int i = 0; i < jes->GetN(); i++) {
    const int b = ptAxis->FindFixBin(jes->GetX()[i]);
    std::fprintf(f, "%7.1f %7.1f  %+7.2f %5.2f  %6.2f %5.2f\n",
                 ptAxis->GetBinLowEdge(b), ptAxis->GetBinUpEdge(b),
                 100 * (jes->GetY()[i] - 1), 100 * jes->GetEY()[i],
                 100 * jer->GetY()[i], 100 * jer->GetEY()[i]);
  }
  std::fclose(f);
}

#endif
