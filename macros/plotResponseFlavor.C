// USAGE
//
// Binary:
//
// ./build/bin/plotResponseFlavor -input MC_prompt_2023PbPb.root
//   -label 2023PbPb -sample prompt
//   # -output dir (default plots)
//   # -collection ak4PF|akCs4PF|... (default the first in the file)
//
// Interpreted:
//
// root -l -b -q 'macros/plotResponseFlavor.C("MC_prompt_2023PbPb.root",
//   "2023PbPb", "prompt")'
//
// Does a double Gaussian on the quark + gluon response line up with single
// Gaussians on the quark and gluon responses? Per |eta^reco| region and
// centrality class, into <label>/flavor_<sample>/:
//   dist/      q + g, quark, gluon responses (q and g as fractions of q + g)
//              with the double Gaussian on q + g (and its two components)
//              and single Gaussians on q and g, all over each hist's trunc95
//              window (nsbsw/fitting/GaussFits.h), a few pT^gen bins
//   mean/      component means vs pT^gen: double Gaussian narrow / wide,
//              quark / gluon
//   width/     component sigma / mean vs pT^gen
//   fraction/  narrow component fraction vs quark fraction of q + g
// quark = d u s c b, gluon = g, from the response sparse's flavor axis
// (unmatched to a parton not used). pp outputs (info/system): one inclusive
// centrality region, <dir>/inclusive/.

#ifdef __CLING__
// interpreted: no build needed, headers only
// clang-format off
R__ADD_INCLUDE_PATH(include)
R__ADD_INCLUDE_PATH(external)
// clang-format on
#endif

#include "TF1.h"
#include "TFile.h"
#include "TGraphErrors.h"
#include "TH1D.h"
#include "THnSparse.h"
#include "TLegend.h"
#include "TLine.h"
#include "TMath.h"
#include "TString.h"
#include "TSystem.h"

#include "JetHealthHists.h"
#include "nsbsw/plotting/Colors.h"
#include "nsbsw/plotting/PlotStyle.h"
#include "plotting/Regions.h"
#include "nsbsw/fitting/GaussFits.h"

#include <algorithm>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace nsbsw::fitting;
using namespace nsbsw::plotting;

namespace {

// q + g, quark, gluon
constexpr int kQG = 0;
constexpr int kQ = 1;
constexpr int kG = 2;
constexpr int kNKind = 3;
const char *const kKindNames[kNKind] = {"q + g", "quark", "gluon"};

Color_t KindColor(int k) {
  return k == kQG ? kBlack : (k == kQ ? KlimtBlue() : HiroshigeOrange());
}

int KindOf(int flavorBin) {
  if (flavorBin >= kFlavD && flavorBin <= kFlavB) {
    return kQ;
  }
  if (flavorBin == kFlavG) {
    return kG;
  }
  return -1;
}

// [eta][cent][pT^gen bin][kind]
using RespHists = std::vector<std::vector<std::vector<std::vector<TH1D *>>>>;

// collection "" = the first one; both are set to what was read
RespHists ReadResponse(const TString &path, TString &collection,
                       TString &system) {
  TFile *fi = TFile::Open(path, "read");
  if (!fi || fi->IsZombie()) {
    throw std::runtime_error(Form("ERROR: cannot open %s", path.Data()));
  }
  TDirectory *dir = CollectionDir(fi, collection);
  THnSparse *resp = dir ? (THnSparse *)dir->Get("hs_response") : nullptr;
  if (!resp || resp->GetNdimensions() != JetHealthHists::kNResp) {
    throw std::runtime_error(
        Form("ERROR: %s has no hs_response with a pT^gen axis", path.Data()));
  }
  system = SystemOf(dir);
  collection = CollectionOf(dir);
  const auto &etas = EtaRegions();
  const auto &cents = CentRegions(system == "pp");
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;
  TAxis genBins(nGen, gEdges.data());
  const TAxis *rAxis = resp->GetAxis(JetHealthHists::kRespR);

  RespHists out(etas.size(),
                std::vector<std::vector<std::vector<TH1D *>>>(
                    cents.size(), std::vector<std::vector<TH1D *>>(
                                      nGen, std::vector<TH1D *>(kNKind))));
  for (size_t e = 0; e < etas.size(); e++) {
    for (size_t c = 0; c < cents.size(); c++) {
      for (int p = 0; p < nGen; p++) {
        for (int k = 0; k < kNKind; k++) {
          out[e][c][p][k] = NewH(Form("fl_%zu_%zu_%d_%d", e, c, p, k), rAxis);
        }
      }
    }
  }

  std::vector<Int_t> x(resp->GetNdimensions());
  for (Long64_t i = 0; i < resp->GetNbins(); i++) {
    const double w = resp->GetBinContent(i, x.data());
    const double e2 = resp->GetBinError2(i);
    const int kind = KindOf(x[JetHealthHists::kRespFlavor] - 1);
    if (kind < 0) {
      continue;
    }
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
    const int b = x[JetHealthHists::kRespR];
    for (size_t e = 0; e < etas.size(); e++) {
      if (!InRegion(etas[e], absEta)) {
        continue;
      }
      for (size_t c = 0; c < cents.size(); c++) {
        if (InRegion(cents[c], hiBin)) {
          AddBin(out[e][c][p][kind], b, w, e2);
          AddBin(out[e][c][p][kQG], b, w, e2);
        }
      }
    }
  }
  fi->Close();
  return out;
}

double SumW(const TH1D *h) { return h->Integral(0, h->GetNbinsX() + 1); }

TF1 *GausCurve(const TString &name, double amp, double mean, double sigma,
               double lo, double hi, Color_t col, int style) {
  TF1 *f = new TF1(name, "gaus", lo, hi);
  f->SetParameters(amp, mean, sigma);
  f->SetNpx(400);
  f->SetLineColor(col);
  f->SetLineStyle(style);
  f->SetLineWidth(2);
  return f;
}

struct FlavorFits {
  DoubleGaussFit dg;
  GaussFit q, g;
  double quarkFrac = 0;
};

// fits on the q + g normalized hists, so the curves sit on the drawn hists
FlavorFits FitAll(TH1D *n[kNKind]) {
  FlavorFits f;
  f.dg = FitTruncDoubleGauss(n[kQG]);
  f.q = FitTruncGauss(n[kQ]);
  f.g = FitTruncGauss(n[kG]);
  f.quarkFrac = SumW(n[kQ]) / SumW(n[kQG]);
  return f;
}

// q + g normalized to unit area, q and g by the same factor, per unit x
void Normalize(TH1D *const h[kNKind], TH1D *n[kNKind], const TString &tag) {
  const double s = SumW(h[kQG]);
  for (int k = 0; k < kNKind; k++) {
    n[k] = (TH1D *)h[k]->Clone(Form("%s_n%s", h[k]->GetName(), tag.Data()));
    n[k]->SetDirectory(nullptr);
    if (s > 0) {
      n[k]->Scale(1.0 / s, "width");
    }
  }
}

void DrawDist(const TString &name, TH1D *const h[kNKind],
              const std::vector<TString> &info, const TString &right,
              const TString &path) {
  TH1D *n[kNKind];
  Normalize(h, n, name);
  const FlavorFits f = FitAll(n);

  TCanvas *c = MakeSquareCanvas(name);
  for (int k = 0; k < kNKind; k++) {
    StyleH(n[k], KindColor(k), 1);
  }
  const double xLo = 0.0, xHi = 2.0;
  TuneSingle(n[kQG], "p_{T}^{raw} / p_{T}^{gen}",
             "1/N_{q+g} dN/d(p_{T}^{raw} / p_{T}^{gen})");
  n[kQG]->GetXaxis()->SetRangeUser(xLo, xHi);
  n[kQG]->GetYaxis()->SetRangeUser(0, 2.3 * n[kQG]->GetMaximum());
  n[kQG]->Draw("hist");
  n[kQ]->Draw("hist same");
  n[kG]->Draw("hist same");

  TLegend *leg = InfoLegend(0.16, 0.89, 0.45, 0.028, 0.024, info, 0);
  TLegend *fits = InfoLegend(0.53, 0.89, 0.93, 0.028, 0.024, {}, 9);
  for (int k = 0; k < kNKind; k++) {
    fits->AddEntry(
        n[k],
        k == kQG ? TString(kKindNames[k])
                 : Form("%s (%.0f%%)", kKindNames[k],
                        100.0 * (k == kQ ? f.quarkFrac : 1.0 - f.quarkFrac)),
        "l");
  }
  if (f.dg.ok) {
    TF1 *tot = new TF1(name + "_dg", "gaus(0)+gaus(3)", f.dg.lo, f.dg.hi);
    tot->SetParameters(f.dg.amp[0], f.dg.mean[0], f.dg.sigma[0], f.dg.amp[1],
                       f.dg.mean[1], f.dg.sigma[1]);
    tot->SetNpx(400);
    tot->SetLineColor(kBlack);
    tot->SetLineWidth(3);
    tot->Draw("same");
    fits->AddEntry(tot, "double Gaussian, q + g", "l");
    const int styles[2] = {2, 3};
    const char *names[2] = {"narrow", "wide"};
    for (int k = 0; k < 2; k++) {
      TF1 *g =
          GausCurve(Form("%s_dg%d", name.Data(), k), f.dg.amp[k], f.dg.mean[k],
                    f.dg.sigma[k], xLo, xHi, kGray + 2, styles[k]);
      g->Draw("same");
      fits->AddEntry(g,
                     Form("%s: #mu %.3f, #sigma %.3f, f %.2f", names[k],
                          f.dg.mean[k], f.dg.sigma[k], f.dg.frac[k]),
                     "l");
    }
  }
  const GaussFit *qg[2] = {&f.q, &f.g};
  for (int k = 0; k < 2; k++) {
    const GaussFit &r = *qg[k];
    if (!r.ok) {
      continue;
    }
    TF1 *g = GausCurve(Form("%s_fit%d", name.Data(), k), r.amp, r.mean, r.sigma,
                       xLo, xHi, KindColor(k == 0 ? kQ : kG), 2);
    g->Draw("same");
    fits->AddEntry(g,
                   Form("%s Gaussian: #mu %.3f, #sigma %.3f",
                        kKindNames[k == 0 ? kQ : kG], r.mean, r.sigma),
                   "l");
  }
  leg->Draw();
  fits->Draw();
  DrawHeader(c, right, 0.035, 0.935);
  c->SaveAs(path);
  delete c;
}

// graphs vs pT^gen on one pad
void DrawGraphs(const TString &name, std::vector<TGraphErrors *> g,
                const std::vector<TString> &titles, const TString &yTitle,
                const std::vector<TString> &info, const TString &right,
                const TString &path, double xLo, double xHi) {
  double lo = 1e9, hi = -1e9;
  for (TGraphErrors *gr : g) {
    for (int i = 0; i < gr->GetN(); i++) {
      lo = std::min(lo, gr->GetY()[i]);
      hi = std::max(hi, gr->GetY()[i]);
    }
  }
  if (hi < lo) {
    return;
  }
  TCanvas *c = MakeSquareCanvas(name);
  c->SetLogx();
  TH1D *frame = new TH1D(name + "_frame", "", 1, xLo, xHi);
  frame->SetDirectory(nullptr);
  TuneSingle(frame, "p_{T}^{gen} [GeV]", yTitle);
  frame->GetXaxis()->SetMoreLogLabels();
  frame->GetXaxis()->SetNoExponent();
  const double span = std::max(hi - lo, 0.02);
  frame->GetYaxis()->SetRangeUser(lo - 0.1 * span, hi + 1.3 * span);
  frame->Draw("AXIS");
  for (TGraphErrors *gr : g) {
    gr->Draw("P SAME");
  }
  TLegend *leg = InfoLegend(0.40, 0.89, 0.93, 0.030, 0.026, info, g.size());
  for (size_t i = 0; i < g.size(); i++) {
    leg->AddEntry(g[i], titles[i], "p");
  }
  leg->Draw();
  DrawHeader(c, right, 0.035, 0.935);
  c->SaveAs(path);
  delete c;
}

TGraphErrors *StyledGraph(Color_t col, int marker) {
  TGraphErrors *g = new TGraphErrors();
  g->SetMarkerStyle(marker);
  g->SetMarkerColor(col);
  g->SetLineColor(col);
  g->SetLineWidth(2);
  g->SetMarkerSize(1.2);
  return g;
}

void AddPoint(TGraphErrors *g, double x, double y, double ey) {
  const int n = g->GetN();
  g->SetPoint(n, x, y);
  g->SetPointError(n, 0, ey);
}

} // namespace

void plotResponseFlavor(TString input, TString label, TString sample,
                        TString outDir = "", TString collection = "") {
  SetupPlotStyle();
  TString system;
  RespHists h = ReadResponse(input, collection, system);
  if (outDir.IsNull()) {
    outDir = "plots";
  }
  outDir += "/" + label + "/flavor_" + sample;
  const TString right = HeaderRight(label, system);

  const auto &etas = EtaRegions();
  const auto &cents = CentRegions(system == "pp");
  const std::vector<double> &gEdges = GenPtEdges();
  const int nGen = (int)gEdges.size() - 1;

  for (size_t c = 0; c < cents.size(); c++) {
    const TString &ck = cents[c].key;
    for (const char *d : {"dist", "mean", "width", "fraction"}) {
      gSystem->mkdir(outDir + "/" + d + "/" + ck, true);
    }
    for (size_t e = 0; e < etas.size(); e++) {
      const TString &ek = etas[e].key;
      std::vector<TString> info =
          InfoLines(etas[e], cents[c], true, "", system, collection);
      info.push_back(sample);
      const TString tag = Form("%s_%s_%s_%s", label.Data(), sample.Data(),
                               ek.Data(), ck.Data());

      // distributions
      for (double ptLo : DistGenPt()) {
        const int p =
            (int)(std::lower_bound(gEdges.begin(), gEdges.end(), ptLo) -
                  gEdges.begin());
        if (p >= nGen) {
          continue;
        }
        std::vector<TString> dinfo = info;
        dinfo.push_back(
            Form("%.0f < p_{T}^{gen} < %.0f GeV", gEdges[p], gEdges[p + 1]));
        const TString nm = Form("flavor_dist_%s_ptgen%.0f_%.0f", tag.Data(),
                                gEdges[p], gEdges[p + 1]);
        TH1D *hk[kNKind] = {h[e][c][p][kQG], h[e][c][p][kQ], h[e][c][p][kG]};
        DrawDist(
            nm, hk, dinfo, right,
            Form("%s/dist/%s/%s.png", outDir.Data(), ck.Data(), nm.Data()));
      }

      // components vs pT^gen
      TGraphErrors *mNarrow = StyledGraph(kBlack, 20);
      TGraphErrors *mWide = StyledGraph(kGray + 1, 21);
      TGraphErrors *mQ = StyledGraph(KindColor(kQ), 24);
      TGraphErrors *mG = StyledGraph(KindColor(kG), 25);
      TGraphErrors *wNarrow = StyledGraph(kBlack, 20);
      TGraphErrors *wWide = StyledGraph(kGray + 1, 21);
      TGraphErrors *wQ = StyledGraph(KindColor(kQ), 24);
      TGraphErrors *wG = StyledGraph(KindColor(kG), 25);
      TGraphErrors *fNarrow = StyledGraph(kBlack, 20);
      TGraphErrors *fQ = StyledGraph(KindColor(kQ), 24);
      for (int p = 0; p < nGen; p++) {
        TH1D *hk[kNKind] = {h[e][c][p][kQG], h[e][c][p][kQ], h[e][c][p][kG]};
        TH1D *n[kNKind];
        Normalize(hk, n, "_g");
        const FlavorFits f = FitAll(n);
        const double x = TMath::Sqrt(gEdges[p] * gEdges[p + 1]);
        if (f.dg.ok) {
          AddPoint(mNarrow, x, f.dg.mean[0], f.dg.meanErr[0]);
          AddPoint(mWide, x, f.dg.mean[1], f.dg.meanErr[1]);
          AddPoint(wNarrow, x, f.dg.sigma[0] / f.dg.mean[0],
                   f.dg.sigmaErr[0] / f.dg.mean[0]);
          AddPoint(wWide, x, f.dg.sigma[1] / f.dg.mean[1],
                   f.dg.sigmaErr[1] / f.dg.mean[1]);
          AddPoint(fNarrow, x, f.dg.frac[0], 0);
        }
        if (f.q.ok) {
          AddPoint(mQ, x, f.q.mean, f.q.meanErr);
          AddPoint(wQ, x, f.q.Resolution(), f.q.ResolutionErr());
        }
        if (f.g.ok) {
          AddPoint(mG, x, f.g.mean, f.g.meanErr);
          AddPoint(wG, x, f.g.Resolution(), f.g.ResolutionErr());
        }
        if (SumW(n[kQG]) > 0) {
          AddPoint(fQ, x, f.quarkFrac, 0);
        }
        for (int k = 0; k < kNKind; k++) {
          delete n[k];
        }
      }
      const std::vector<TString> comp = {"double Gaussian, narrow",
                                         "double Gaussian, wide",
                                         "quark Gaussian", "gluon Gaussian"};
      DrawGraphs("flavor_mean_" + tag, {mNarrow, mWide, mQ, mG}, comp,
                 "#mu of p_{T}^{raw} / p_{T}^{gen}", info, right,
                 Form("%s/mean/%s/flavor_mean_%s.png", outDir.Data(), ck.Data(),
                      tag.Data()),
                 gEdges.front(), gEdges.back());
      DrawGraphs("flavor_width_" + tag, {wNarrow, wWide, wQ, wG}, comp,
                 "#sigma / #mu of p_{T}^{raw} / p_{T}^{gen}", info, right,
                 Form("%s/width/%s/flavor_width_%s.png", outDir.Data(),
                      ck.Data(), tag.Data()),
                 gEdges.front(), gEdges.back());
      DrawGraphs("flavor_fraction_" + tag, {fNarrow, fQ},
                 {"double Gaussian narrow fraction", "quark fraction of q + g"},
                 "fraction", info, right,
                 Form("%s/fraction/%s/flavor_fraction_%s.png", outDir.Data(),
                      ck.Data(), tag.Data()),
                 gEdges.front(), gEdges.back());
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
      "Usage: plotResponseFlavor -input MC.root -label 2023PbPb"
      " -sample prompt|rereco [-output dir] [-collection ak4PF]\n";

  std::string input = getFlag(argc, argv, "-input");
  std::string label = getFlag(argc, argv, "-label");
  std::string sample = getFlag(argc, argv, "-sample");
  std::string output = getFlag(argc, argv, "-output");
  std::string collection = getFlag(argc, argv, "-collection");
  if (input.empty() || label.empty() || sample.empty()) {
    std::cerr << kUsage;
    return 1;
  }
  try {
    plotResponseFlavor(input, label, sample, output, collection);
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
  return 0;
}
#endif
