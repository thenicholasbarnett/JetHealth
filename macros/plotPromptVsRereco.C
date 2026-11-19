// USAGE
//
// Binary:
//
// ./build/bin/plotPromptVsRereco -prompt prompt.root -rereco rereco.root
//   -label 2024PbPb
//   # -output dir (default plots)
//
// Interpreted:
//
// root -l -b -q 'macros/plotPromptVsRereco.C("prompt.root", "rereco.root",
//   "2024PbPb")'
//
// Two runJetHealth MC outputs, prompt vs rereco, rereco / prompt below.
// Per |eta^reco| region and centrality class:
//   <label>/rawpt/     raw pT per event
//   <label>/response/  raw pT / pT^gen for a few pT^gen bins, unit area
//   <label>/jes/       JES vs pT^gen
//   <label>/jer/       JER vs pT^gen
// JES = mean, JER = sigma / mean of a Gaussian fit to the response core.

#ifdef __CLING__
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(cfg)
R__ADD_INCLUDE_PATH(external)
#if defined(__APPLE__)
R__LOAD_LIBRARY(build/lib/libjethealth.dylib)
#else
R__LOAD_LIBRARY(build/lib/libjethealth.so)
#endif
// clang-format on
#endif

#include "TAxis.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLine.h"
#include "TMath.h"
#include "TString.h"
#include "TSystem.h"

#include "JetHealthHists.h"
#include "plotting/PlotStyle.h"

#include <algorithm>
#include <iostream>
#include <vector>

namespace {

struct Region {
  double lo;
  double hi;
  TString key;
  TString title;
};

const std::vector<Region> &EtaRegions() {
  static const std::vector<Region> r = {
      {0.0, 5.2, "eta0_5p2", "|#eta^{reco}| < 5.2"},
      {0.0, 1.3, "eta0_1p3", "|#eta^{reco}| < 1.3"},
      {1.3, 2.5, "eta1p3_2p5", "1.3 < |#eta^{reco}| < 2.5"},
      {2.5, 3.0, "eta2p5_3", "2.5 < |#eta^{reco}| < 3"},
      {3.0, 5.2, "eta3_5p2", "3 < |#eta^{reco}| < 5.2"},
  };
  return r;
}

// hiBin
const std::vector<Region> &CentRegions() {
  static const std::vector<Region> r = {
      {0, 200, "cent0_100", "0-100%"},   {0, 20, "cent0_10", "0-10%"},
      {20, 60, "cent10_30", "10-30%"},   {60, 100, "cent30_50", "30-50%"},
      {100, 180, "cent50_90", "50-90%"},
  };
  return r;
}

// pT^gen bins for JES / JER, all on the sparse's edges
const std::vector<double> &GenPtEdges() {
  static const std::vector<double> e = {30,  40,  50,  60,  80,  100, 120,
                                        150, 200, 250, 300, 400, 500, 1000};
  return e;
}

// pT^gen bins (low edges) shown as response distributions
const std::vector<double> &DistGenPt() {
  static const std::vector<double> p = {30, 60, 100, 200};
  return p;
}

constexpr int kPrompt = 0;
constexpr int kRereco = 1;
const char *const kNames[2] = {"prompt", "rereco"};

Color_t SampleColor(int s) { return s == kPrompt ? kBlack : KlimtRed(); }

bool InRegion(const Region &r, double v) { return v >= r.lo && v < r.hi; }

TH1D *NewH(const TString &name, const TAxis *a) {
  TH1D *h = a->GetXbins()->GetSize()
                ? new TH1D(name, "", a->GetNbins(), a->GetXbins()->GetArray())
                : new TH1D(name, "", a->GetNbins(), a->GetXmin(), a->GetXmax());
  h->SetDirectory(nullptr);
  h->Sumw2();
  return h;
}

void AddBin(TH1D *h, int b, double w, double e2) {
  h->SetBinContent(b, h->GetBinContent(b) + w);
  h->GetSumw2()->AddAt(h->GetSumw2()->At(b) + e2, b);
}

struct SampleHists {
  double nEvents = 0;
  // [eta][cent]
  std::vector<std::vector<TH1D *>> rawpt;
  // [eta][cent][pT^gen bin]
  std::vector<std::vector<std::vector<TH1D *>>> resp;
  TAxis *respAxis = nullptr;
};

SampleHists ReadSample(const TString &path, int s) {
  TFile *fi = TFile::Open(path, "read");
  if (!fi || fi->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
  }
  THnSparse *kin = (THnSparse *)fi->Get("hs_kin");
  THnSparse *resp = (THnSparse *)fi->Get("hs_response");
  TH1D *hvz = (TH1D *)fi->Get("hvz");
  if (!kin || !resp || !hvz) {
    throw std::runtime_error(
        Form("ERROR: %s needs hs_kin, hs_response and hvz (MC)", path.Data()));
  }
  if (resp->GetNdimensions() != JetHealthHists::kNResp) {
    throw std::runtime_error(
        Form("ERROR: hs_response in %s has no pT^gen axis, rerun runJetHealth",
             path.Data()));
  }

  const auto &etas = EtaRegions();
  const auto &cents = CentRegions();
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;
  TAxis genBins(nGen, gEdges.data());

  SampleHists out;
  out.nEvents = hvz->Integral(0, hvz->GetNbinsX() + 1);
  out.respAxis = (TAxis *)resp->GetAxis(JetHealthHists::kRespR)->Clone();
  out.rawpt.assign(etas.size(), std::vector<TH1D *>(cents.size()));
  out.resp.assign(etas.size(), std::vector<std::vector<TH1D *>>(
                                   cents.size(), std::vector<TH1D *>(nGen)));
  for (size_t e = 0; e < etas.size(); e++) {
    for (size_t c = 0; c < cents.size(); c++) {
      out.rawpt[e][c] = NewH(Form("rawpt_%d_%zu_%zu", s, e, c),
                             kin->GetAxis(JetHealthHists::kKinPt));
      for (int p = 0; p < nGen; p++) {
        out.resp[e][c][p] =
            NewH(Form("resp_%d_%zu_%zu_%d", s, e, c, p), out.respAxis);
      }
    }
  }

  // one pass over each sparse's filled bins
  std::vector<Int_t> x(kin->GetNdimensions());
  for (Long64_t i = 0; i < kin->GetNbins(); i++) {
    const double w = kin->GetBinContent(i, x.data());
    const double e2 = kin->GetBinError2(i);
    const double absEta =
        TMath::Abs(kin->GetAxis(JetHealthHists::kKinEta)
                       ->GetBinCenter(x[JetHealthHists::kKinEta]));
    const double hiBin = kin->GetAxis(JetHealthHists::kKinHiBin)
                             ->GetBinCenter(x[JetHealthHists::kKinHiBin]);
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          AddBin(out.rawpt[e][c], x[JetHealthHists::kKinPt], w, e2);
        }
      }
    }
  }

  x.assign(resp->GetNdimensions(), 0);
  for (Long64_t i = 0; i < resp->GetNbins(); i++) {
    const double w = resp->GetBinContent(i, x.data());
    const double e2 = resp->GetBinError2(i);
    const double genPt = resp->GetAxis(JetHealthHists::kRespGenPt)
                             ->GetBinCenter(x[JetHealthHists::kRespGenPt]);
    const int p = genBins.FindFixBin(genPt) - 1;
    if (p < 0 || p >= nGen) {
      continue;
    }
    const double absEta =
        TMath::Abs(resp->GetAxis(JetHealthHists::kRespEta)
                       ->GetBinCenter(x[JetHealthHists::kRespEta]));
    const double hiBin = resp->GetAxis(JetHealthHists::kRespHiBin)
                             ->GetBinCenter(x[JetHealthHists::kRespHiBin]);
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          AddBin(out.resp[e][c][p], x[JetHealthHists::kRespR], w, e2);
        }
      }
    }
  }
  fi->Close();
  return out;
}

// sample, region, cent lines
std::vector<TString> InfoLines(const Region &eta, const Region &cent) {
  return {"PYTHIA8 DiJet + HYDJET", "#hat{p}_{T} > 15 GeV",
          "akCs4PF, " + eta.title,  "Centrality " + cent.title,
          "|v_{z}| < 15 cm",        "jetvetomap_all + event veto"};
}

// prompt and rereco hists on top, rereco / prompt below
void DrawHistPair(const TString &name, TH1D *h[2], const TString &xTitle,
                  const TString &yTitle, bool logx, bool logy,
                  const std::vector<TString> &info, const TString &right,
                  const TString &path, double xLo, double xHi) {
  TwoPad cv = MakeSquareTwoPad(name);
  const double ts = SquareMainTextScale();

  cv.main->cd();
  cv.main->SetLogx(logx);
  cv.main->SetLogy(logy);
  double yMax = 0, yMin = 0;
  for (int s = 0; s < 2; s++) {
    StyleH(h[s], SampleColor(s), 20);
    h[s]->GetXaxis()->SetRangeUser(xLo, xHi);
    for (int b = h[s]->FindBin(xLo); b <= h[s]->FindBin(xHi * 0.9999); b++) {
      const double v = h[s]->GetBinContent(b);
      if (v > 0) {
        yMax = std::max(yMax, v);
        yMin = (yMin == 0) ? v : std::min(yMin, v);
      }
    }
  }
  if (yMax <= 0) {
    delete cv.c;
    return;
  }
  TuneMain(h[kPrompt], yTitle);
  if (logy) {
    h[kPrompt]->GetYaxis()->SetRangeUser(0.5 * yMin, 50.0 * yMax);
  } else {
    h[kPrompt]->GetYaxis()->SetRangeUser(0, 1.6 * yMax);
  }
  h[kPrompt]->Draw("hist");
  h[kRereco]->Draw("hist same");
  for (int s = 0; s < 2; s++) {
    DrawErrorBars(h[s]);
  }

  TLegend *leg = InfoLegend(FrameX(cv.main, 0.42), 0.87, FrameX(cv.main, 1.0),
                            0.042 * ts, 0.034 * ts, info, 2);
  for (int s = 0; s < 2; s++) {
    leg->AddEntry(h[s], kNames[s], "l");
  }
  leg->Draw();
  DrawHeader(cv.main, right, 0.045 * ts);

  cv.ratio->cd();
  cv.ratio->SetLogx(logx);
  cv.ratio->SetGridy();
  TH1D *r = (TH1D *)h[kRereco]->Clone(name + "_ratio");
  r->SetDirectory(nullptr);
  r->Divide(h[kPrompt]);
  double rLo = 1, rHi = 1;
  for (int b = r->FindBin(xLo); b <= r->FindBin(xHi * 0.9999); b++) {
    const double v = r->GetBinContent(b);
    if (v > 0 && r->GetBinError(b) < 0.5 * v) {
      rLo = std::min(rLo, v);
      rHi = std::max(rHi, v);
    }
  }
  const double pad = 0.1 * (rHi - rLo) + 0.02;
  StyleH(r, SampleColor(kRereco), 1);
  TuneRatio(r, xTitle, "/ prompt", std::max(0.5, rLo - pad),
            std::min(1.5, rHi + pad));
  r->GetXaxis()->SetRangeUser(xLo, xHi);
  if (logx) {
    r->GetXaxis()->SetMoreLogLabels();
    r->GetXaxis()->SetNoExponent();
  }
  r->Draw("hist");
  DrawErrorBars(r);
  TLine l;
  l.SetLineColor(SampleColor(kPrompt));
  l.SetLineWidth(2);
  l.DrawLine(xLo, 1, xHi, 1);

  cv.c->SaveAs(path);
  delete cv.c;
}

// prompt and rereco graphs on top, rereco / prompt at matching x below
void DrawGraphPair(const TString &name, TGraphErrors *g[2],
                   const TString &xTitle, const TString &yTitle,
                   const std::vector<TString> &info, const TString &right,
                   const TString &path, double xLo, double xHi, bool unitLine) {
  if (g[kPrompt]->GetN() == 0 && g[kRereco]->GetN() == 0) {
    return;
  }
  TwoPad cv = MakeSquareTwoPad(name);
  const double ts = SquareMainTextScale();

  double lo = 1e9, hi = -1e9;
  for (int s = 0; s < 2; s++) {
    for (int i = 0; i < g[s]->GetN(); i++) {
      lo = std::min(lo, g[s]->GetY()[i] - g[s]->GetEY()[i]);
      hi = std::max(hi, g[s]->GetY()[i] + g[s]->GetEY()[i]);
    }
  }

  cv.main->cd();
  cv.main->SetLogx();
  TH1D *frame = new TH1D(name + "_frame", "", 1, xLo, xHi);
  frame->SetDirectory(nullptr);
  TuneMain(frame, yTitle);
  // room above for the legend
  const double span = std::max(hi - lo, 0.02);
  frame->GetYaxis()->SetRangeUser(lo - 0.1 * span, hi + 1.2 * span);
  frame->Draw("AXIS");
  if (unitLine) {
    TLine l;
    l.SetLineStyle(2);
    l.SetLineColor(kGray + 2);
    l.DrawLine(xLo, 1, xHi, 1);
  }
  const int markers[2] = {20, 24};
  for (int s = 0; s < 2; s++) {
    g[s]->SetMarkerStyle(markers[s]);
    g[s]->SetMarkerColor(SampleColor(s));
    g[s]->SetLineColor(SampleColor(s));
    g[s]->SetLineWidth(2);
    g[s]->SetMarkerSize(1.1);
    g[s]->Draw("P SAME");
  }
  TLegend *leg = InfoLegend(FrameX(cv.main, 0.40), 0.87, FrameX(cv.main, 1.0),
                            0.042 * ts, 0.034 * ts, info, 2);
  for (int s = 0; s < 2; s++) {
    leg->AddEntry(g[s], kNames[s], "p");
  }
  leg->Draw();
  DrawHeader(cv.main, right, 0.045 * ts);

  // ratio where both have a point at the same pT^gen
  TGraphErrors *r = new TGraphErrors();
  double rLo = 1, rHi = 1;
  for (int i = 0; i < g[kRereco]->GetN(); i++) {
    for (int k = 0; k < g[kPrompt]->GetN(); k++) {
      if (std::fabs(g[kPrompt]->GetX()[k] - g[kRereco]->GetX()[i]) > 1e-6) {
        continue;
      }
      const double a = g[kRereco]->GetY()[i], b = g[kPrompt]->GetY()[k];
      const double v = a / b;
      const double ev = v * std::sqrt(std::pow(g[kRereco]->GetEY()[i] / a, 2) +
                                      std::pow(g[kPrompt]->GetEY()[k] / b, 2));
      const int n = r->GetN();
      r->SetPoint(n, g[kRereco]->GetX()[i], v);
      r->SetPointError(n, 0, ev);
      rLo = std::min(rLo, v - ev);
      rHi = std::max(rHi, v + ev);
    }
  }
  cv.ratio->cd();
  cv.ratio->SetLogx();
  cv.ratio->SetGridy();
  TH1D *rFrame = new TH1D(name + "_rframe", "", 1, xLo, xHi);
  rFrame->SetDirectory(nullptr);
  const double pad = 0.1 * (rHi - rLo) + 0.01;
  TuneRatio(rFrame, xTitle, "/ prompt", rLo - pad, rHi + pad);
  rFrame->GetXaxis()->SetMoreLogLabels();
  rFrame->GetXaxis()->SetNoExponent();
  rFrame->Draw("AXIS");
  TLine l;
  l.SetLineStyle(2);
  l.SetLineColor(kGray + 2);
  l.DrawLine(xLo, 1, xHi, 1);
  r->SetMarkerStyle(20);
  r->SetMarkerSize(1.1);
  r->SetLineWidth(2);
  r->Draw("P SAME");

  cv.c->SaveAs(path);
  delete cv.c;
}

} // namespace

void plotPromptVsRereco(TString prompt, TString rereco, TString label,
                        TString outDir = "") {
  SetupPlotStyle();

  SampleHists h[2] = {ReadSample(prompt, kPrompt), ReadSample(rereco, kRereco)};
  if (outDir.IsNull()) {
    outDir = "plots";
  }
  outDir += "/" + label;
  // "2024PbPb" -> "2024 PbPb (5.36 TeV)"
  const TString right =
      TString(label).ReplaceAll("PbPb", " PbPb") + " (5.36 TeV)";

  const auto &etas = EtaRegions();
  const auto &cents = CentRegions();
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;

  for (size_t c = 0; c < cents.size(); c++) {
    const TString &ck = cents[c].key;
    for (const char *d : {"rawpt", "response", "jes", "jer"}) {
      gSystem->mkdir(outDir + "/" + d + "/" + ck, true);
    }

    for (size_t e = 0; e < etas.size(); e++) {
      const TString &ek = etas[e].key;
      const std::vector<TString> info = InfoLines(etas[e], cents[c]);

      // raw pT per event
      TH1D *pt[2];
      for (int s = 0; s < 2; s++) {
        pt[s] = (TH1D *)h[s].rawpt[e][c]->Clone(
            Form("%s_pt_n", h[s].rawpt[e][c]->GetName()));
        pt[s]->SetDirectory(nullptr);
        if (h[s].nEvents > 0) {
          pt[s]->Scale(1.0 / h[s].nEvents, "width");
        }
      }
      DrawHistPair(Form("rawpt_%s_%s_%s", label.Data(), ek.Data(), ck.Data()),
                   pt, "p_{T}^{raw} [GeV]",
                   "1/N_{evt} dN/dp_{T}^{raw} [GeV^{-1}]", false, true, info,
                   right,
                   Form("%s/rawpt/%s/rawpt_%s_%s_%s.png", outDir.Data(),
                        ck.Data(), label.Data(), ek.Data(), ck.Data()),
                   15.0, 500.0);

      // response distributions
      for (double ptLo : DistGenPt()) {
        const int p =
            (int)(std::lower_bound(gEdges.begin(), gEdges.end(), ptLo) -
                  gEdges.begin());
        if (p >= nGen) {
          continue;
        }
        TH1D *r[2];
        for (int s = 0; s < 2; s++) {
          r[s] = (TH1D *)h[s].resp[e][c][p]->Clone(
              Form("%s_n", h[s].resp[e][c][p]->GetName()));
          r[s]->SetDirectory(nullptr);
          if (r[s]->Integral() > 0) {
            r[s]->Scale(1.0 / r[s]->Integral(), "width");
          }
        }
        std::vector<TString> rinfo = info;
        rinfo.push_back(
            Form("%.0f < p_{T}^{gen} < %.0f GeV", gEdges[p], gEdges[p + 1]));
        const TString nm =
            Form("response_%s_%s_%s_ptgen%.0f_%.0f", label.Data(), ek.Data(),
                 ck.Data(), gEdges[p], gEdges[p + 1]);
        DrawHistPair(
            nm, r, "p_{T}^{raw} / p_{T}^{gen}",
            "1/N dN/d(p_{T}^{raw} / p_{T}^{gen})", false, false, rinfo, right,
            Form("%s/response/%s/%s.png", outDir.Data(), ck.Data(), nm.Data()),
            0.0, 2.5);
      }

      // JES / JER vs pT^gen
      TGraphErrors *jes[2], *jer[2];
      for (int s = 0; s < 2; s++) {
        jes[s] = new TGraphErrors();
        jer[s] = new TGraphErrors();
        for (int p = 0; p < nGen; p++) {
          const RespFit f = FitResponseCore(h[s].resp[e][c][p]);
          if (!f.ok) {
            continue;
          }
          const double x = TMath::Sqrt(gEdges[p] * gEdges[p + 1]);
          const int n = jes[s]->GetN();
          jes[s]->SetPoint(n, x, f.mean);
          jes[s]->SetPointError(n, 0, f.meanErr);
          jer[s]->SetPoint(n, x, f.Jer());
          jer[s]->SetPointError(n, 0, f.JerErr());
        }
      }
      const TString tag = Form("%s_%s_%s", label.Data(), ek.Data(), ck.Data());
      DrawGraphPair(
          "jes_" + tag, jes, "p_{T}^{gen} [GeV]",
          "JES = #LTp_{T}^{raw} / p_{T}^{gen}#GT", info, right,
          Form("%s/jes/%s/jes_%s.png", outDir.Data(), ck.Data(), tag.Data()),
          gEdges.front(), gEdges.back(), true);
      DrawGraphPair(
          "jer_" + tag, jer, "p_{T}^{gen} [GeV]",
          "JER = #sigma / #LTp_{T}^{raw} / p_{T}^{gen}#GT", info, right,
          Form("%s/jer/%s/jer_%s.png", outDir.Data(), ck.Data(), tag.Data()),
          gEdges.front(), gEdges.back(), false);
    }
  }
  std::cout << "Plots in " << outDir << "\n";
}

#ifndef __CLING__
#include <exception>
#include <string>

namespace {
std::string getFlag(int argc, char *argv[], const std::string &flag,
                    const std::string &fallback = "") {
  for (int i = 1; i < argc - 1; ++i) {
    if (flag == argv[i]) {
      return argv[i + 1];
    }
  }
  return fallback;
}
} // namespace

int main(int argc, char *argv[]) {
  static const char *const kUsage =
      "Usage: plotPromptVsRereco -prompt prompt.root -rereco rereco.root"
      " -label 2024PbPb [-output dir]\n";

  std::string prompt = getFlag(argc, argv, "-prompt");
  std::string rereco = getFlag(argc, argv, "-rereco");
  std::string label = getFlag(argc, argv, "-label");
  std::string output = getFlag(argc, argv, "-output");
  if (prompt.empty() || rereco.empty() || label.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotPromptVsRereco(prompt, rereco, label, output);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
